# jaba 的第二個後端：torch（2026-12-07 設計筆記，提案）

問題：jaba 的前端（`jaba_model()` 的向量化語法）和 IR 能不能同時翻成 RTMB 和 torch，讓同一個模式可以用兩個後端算。

結論（提案，還沒實作）：可以，而且成本集中在少數幾個檔案。ELGM 和模組化這兩層幾乎已經和後端無關。torch 的好處不是速度，是記憶體可以分批，以後也可以上 GPU。RTMB 仍是預設與參考後端，torch 只接 louis 型的模式（小稠密區塊、區塊對角、箭頭形）。

證據都在 `lab-log/2026-12-07_structured-laplace-elgm.md`。

## 1. 為什麼要第二個後端

| 問題 | 結果 | 紀錄 |
|---|---|---|
| torch 比 RTMB 快嗎 | 不夠快。N 2000 × J 20：torch 1 執行緒 3.00 秒、RTMB 4.44 秒；4 執行緒對 RTMB 4 個工作者的估計只快 1.27 倍 | E49 |
| RTMB 的記憶體花在哪 | 三條隨列數長大的磁帶：t2 1.91 GB、逐列 Hessian 0.62 GB、加權 Hessian 0.59 GB。錄 t2 要 57 秒，峰值 7.9 GB | E52 |
| torch 能分批嗎 | 能，而且精確。16 批峰值 1.69 GB，fn + gr 2.84 秒，比不分批還快；8 批 4 執行緒 1.83 秒 | E53 |
| 產生的程式能在 torch 上跑嗎 | 能。make_unit_f() 的密度式子原樣 eval，只換它呼叫的函數；和手寫 torch 一樣快 | E50 |
| 心理計量模式需要一般稀疏 Laplace 嗎 | 幾乎不用。心理計量 C3 佔 1.7%，兩個都是箭頭形 | E51 |
| 有沒有前例 | greta（Golding 2019, JOSS, doi:10.21105/joss.01601）：R 介面、TensorFlow 後端。Pyro（Bingham 等 2019, JMLR，未核對）：PyTorch 上的機率程式語言 | D09 |

RTMB 做不到分批的原因：磁帶要把整張計算圖錄好存著，錄一次很貴（t2 要 57 秒），不能每次重錄。torch 邊算邊丟，記憶體只看一批。

## 2. 哪些共用，哪些各一份

| 層 | 現在的檔案 | 碰後端的地方 | torch 要做的 |
|---|---|---|---|
| 前端、IR、程式產生 | dsl.R、ir.R、codegen.R | 不碰 | 共用 |
| 基本函數（密度、轉換、`[<-`） | densities.R（43 處 RTMB）、transform.R | 全部 | 一份 torch 版，S2 估 2 到 3 週（推論） |
| 外層最佳化 | jaba.R（nlminb） | 只用 fn、gr | 共用 |
| SE | inference.R:72（richardson_jacobian 對 gr 數值微分） | 只用 gr | 共用 |
| ELGM、AGHQ、EB | bayes.R（983 行） | obj$fn、obj$gr、obj$par，共 20 處 | 共用，只要 torch 物件長得一樣 |
| 模組化（cut、SMI、SAM） | cut.R、nested.R | 4 處 | 共用 |
| louis（結構化 Laplace） | louis.R（986 行，31 處） | 全部 | 一份 torch 版。原型約 230 行（含分批），比 RTMB 版簡單，因為不用區塊座標、DataEval 換值、逐階磁帶 |
| SR 求積與移中心 | louis.R、recentre.R | 磁帶部分 | torch 多一個節點軸再 logsumexp；移中心的邏輯在 R，共用 |
| case-wise score | casewise.R（1420 行，29 處，11 個 MakeTape） | 大部分 | 重寫。逐人梯度用「每人一份參數」的技巧，一次反傳拿到 N × p（未驗證） |
| 存取層 | engine_tmb.R（eng_* 17 個函數，17 個檔案用到） | 全部 | 改成依後端分派 |
| 留在 RTMB | tmbstan、TMB 一般稀疏 Laplace、逐列迴圈的模式（golden 的 2.8%） | | 不做 |

## 3. 後端契約

上層（外層最佳化、SE、ELGM、模組化）實際用到的，就是 `estimation-engine.md` 第 1 節的四樣（目標函數、外層界限、尺度、是否為後驗），加上：

1. `fn(par)`、`gr(par)`、`par`：外層的 Laplace 近似和它的梯度。
2. 內層狀態：最近一次的內層眾數（`eng_last_par`、`eng_inner_mode`）、內層 Hessian（`eng_inner_hessian`；torch 版回傳區塊對角的稠密塊清單）、狀態存取（`eng_state_save`、`eng_state_restore`）。
3. louis 的移中心：`moment_centre()`、`set_centre()`、`centre()`。
4. 逐單位：每個單位的對數概似與 score（casewise 用）。

做法：`eng_*` 改成依 `obj` 的類別分派。RTMB 版就是現在的函數；torch 版只實作上面這些，沒有的就給清楚的錯誤訊息。

## 4. torch 後端的計算核心

- 列函數：codegen 產生的同一段程式，在 torch 版的環境裡求值（S2 的 `jaba_torch.R`）。
- 節點軸：θ 節點是張量的一個軸，SR 加總是 logsumexp。
- 分批：按人切批，每批建圖、算完就丟。概似、ψ 梯度、Louis Hessian 各批相加。
- log det 的導數：先算整體 H，固定 W = H⁻¹，每批只對 j_c + ½ tr(W H_c) 反傳（E53）。這比不分批多算一次 H，但總時間反而變短。
- 三階項：autograd 的 create_graph，不用另錄 t2 磁帶。
- 精度：一律 float64（E47：float32 的內層梯度停在 8.6e-6）。R 純量乘 0 維張量會變 float32，常數要明確給 dtype。
- ELGM 的外層格點（假設，未量）：格點也可以當一個批次軸，所有格點的內層 Newton 一起解。RTMB 只能逐點算，或開多個行程（E49 顯示會被記憶體頻寬卡住）。

## 5. 使用者介面（要使用者決定）

- torch 放 Suggests，預設仍是 RTMB。
- 選後端的方式要使用者決定，例如 `control = list(backend = "torch")`，或 `jaba_ml(model, backend = "torch")`。這會加一個使用者看得到的選項，動手前要確認。
- 模式不符合條件時（louis_plan() 不接受、有逐列迴圈、有 torch 沒有的密度）：給錯誤訊息並說明原因，或退回 RTMB 並提示。哪一種也要使用者決定。

## 6. 測試

- golden 對兩個後端都跑：同一個模式、同一個點，fn 相對差 1e-10、gr 絕對差 1e-8 以內。
- 逐列對照（oracle）也可以拿來驗 torch 版的列函數。
- torch 沒裝時跳過（skip_if_not_installed）。

## 7. 分階段與 kill 門檻

| 階段 | 內容 | kill |
|---|---|---|
| T1 | torch 版 louis 接到 jaba_ml（內部選項，先不公開）：TPPCM、2PL 隨機題目、GRM 隨機斜率 | 和 RTMB 的 fn 相對差超過 1e-10 或 gr 超過 1e-8；N 2000 × J 20 的 ML 配適比 RTMB 慢；峰值記憶體沒有低於 RTMB 的一半 |
| T2 | ELGM 在 torch 後端上跑（bayes.R 不改），再試外層格點當批次軸 | 後驗動差和 RTMB 版差超過 1e-6；格點批次比逐點快不到 2 倍就不做批次 |
| T3 | casewise 的 torch 版 | score 和 RTMB 版差超過 1e-8 |
| T4 | 基本函數補齊，涵蓋 golden 裡有潛在變數的模式 | 補完仍不到 80% |

## 8. 風險與未決

- 安裝：torch 加 libtorch 約 836 MB，RTMB 181 MB。第一次使用要下載 libtorch。
- 兩套引擎的測試和維護都要做。golden 雙後端可以減輕，但不能免除。
- R torch 沒有 vmap、jacfwd、hessian，也沒有稀疏 Cholesky。逐列導數要靠批次和 HVP。
- R torch 的記憶體回收和 R 的 GC 綁在一起。E53 的 GC 門檻影響很小，但更大的資料沒測。
- 多執行緒只再快約 1.4 倍（E49、E53），兩個後端都受記憶體頻寬限制。
- RTMB 在 N 2000 × J 20 刪掉所有物件後還有 2.89 GB 沒放回（E52），原因未查，可能和 torch 無關。
