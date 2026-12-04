# jaba 前端研究：自製 BUGS 前端、中介表示與 R 內嵌語法

分支：`research/frontend`（從 dev 3636c35，jaba 0.4.2 開出）。
狀態：草稿（2026-12-05）。這個資料夾不進套件（`.Rbuildignore` 排除 `^design$`）。

## 1. 動機

jaba 從 nimble 只拿兩樣東西：BUGS 方言的規格，以及語意分析（迴圈與索引展開、圖、節點類型）。
nimble 的語意分析是為 MCMC 設計的，逐元素建節點，回答「每個節點的 Markov blanket」。
jaba 要回答的是另一個問題：給定外層參數，潛在變數怎麼切成互相獨立的單元。

現況的證據：

- `R/build.R` 的「宣告之間的邊」把 nimble 逐節點的圖收回宣告層，等於繞一圈。
- 每個 nimble 模式約佔 1 GB（`make_nimble_model()` 的註解），主要是節點物件。
- jaba 用到 nimble 未寫進手冊的內部欄位：`m$modelDef$maps`、`m$modelDef$declInfo`、`nodeName2GraphIDs`。nimble 改版可能讓 jaba 壞掉。
- jaba 自訂分配要用 `nimbleFunction()` 向 nimble 登記佔位版本，只為了通過 nimble 的檢查（`R/densities.R`）。

## 2. 架構

```
BUGS 文字／nimbleCode ─┐
                        ├─▶ ② 中介表示 ─▶ ③ 分層 ─▶ ④ RTMB 程式碼 ─▶ ⑤ 估計器
R 內嵌語法（新）────────┘
```

| 步驟 | 內容 | 現在由誰做 |
|---|---|---|
| ① 方言 | 分配與參數化對照（`tau`／`sd =`）、`T()`、`dinterval`、連結函數 | nimble |
| ② 中介表示 | 宣告層的圖、索引對照表、變數維度 | nimble 逐節點展開，jaba 再收回 |
| ③ 分層 | 外層／Laplace／求積／加總；單元切分 | jaba（`auto_layers`） |
| ④ 程式碼 | 向量化 RTMB 函數 → `MakeADFun` | jaba（codegen） |
| ⑤ 估計 | ML、AGHQ、MH、NUTS、VI | jaba |

這次研究換掉 ① 和 ②，③④⑤ 不動。nimble 降為選用的比對後端。

## 3. 中介表示（草稿）

每個宣告一筆，不逐元素展開。

| 欄位 | 說明 |
|---|---|
| `kind` | `prior`（未知數加先驗）、`lik`（觀測資料）、`det`（決定性）、`potential`（任意逐列對數機率項） |
| `target` | 左邊的變數與它的索引式 |
| `dist`、`args` | 標準化後的分配與參數（統一成一種參數化） |
| `dims` | 命名的軸，例如 `c("person", "factor")` |
| `unit_axis` | 哪一軸是獨立單元（積分用） |
| `constraints` | 限制與作用的軸：`ordered`、`sum_to_zero`、`simplex`、正定 |
| `loop` | 迴圈範圍；向量化的宣告為空 |
| `index_map` | 索引式在迴圈範圍上求值一次的結果：每一列對到哪些元素 |
| `recursive` | 是否自我遞迴（AR、狀態空間），是的話產生迴圈碼 |
| `layer` | ③ 填入：`outer`、`laplace`、`quadrature`、`grid`、`sum` |

另外一張變數表：名稱、維度、資料或未知數、部分已知的遮罩（NA、`mi[1] <- 0`）。

## 4. R 內嵌語法（草稿）

採靜態分析：`jaba_model({ ... })` 讀取未執行的程式碼，不靠運算子重載執行（理由見 §6）。

```r
model_mgrm <- jaba_model(
  coords = list(factor = c("F1", "F2"), cut = 1:3),
  {
    lambda <- lognormal(0, 1, dims = c("item", "factor"))
    tau <- normal(0, 2, dims = c("item", "cut")) |> ordered(along = "cut")
    theta <- normal(0, 1, dims = c("person", "factor")) |> integrate("quadrature", by = "person")
    eta <- rowSums(lambda[item, ] * theta[person, ])
    y ~ ordered_logit(eta, cuts = tau[item, ])
  }
)
fit <- jaba(model_mgrm, data = resp_long, method = "bayes")
```

四種敘述：

| 敘述 | 意思 | PyMC 對應 |
|---|---|---|
| `x <- normal(...)` | 未知數加先驗 | `pm.Normal(...)` |
| `y ~ bernoulli(...)` | 觀測資料的概似 | `observed =` |
| `eta <- expr` | 決定性節點 | `pm.Deterministic` |
| `potential(expr)` | 任意逐列對數機率項 | `pm.Potential` |

規則：

- `potential()` 必須回傳逐列向量，不能先 `sum()`，否則單元結構消失。帶 `potential()` 的模式不能自動 `simulate()`。
- 主推長格式加索引向量（`theta[person]`），不主推寬格式廣播。理由是單元結構明確、缺失值自然、少犯錯，不是速度（BUGS 迴圈在 jaba 裡也會被向量化）。
- 長度規則比 R 嚴格：只接受等長或長度 1，其他報錯。外積用明確的 `outer()`。
- 索引先只支援 `x[idx]` 與 `x[idx, ]`（對第一軸取列，其他軸全取）。
- 迴圈允許用於遞迴與結構性迴圈（`for (k in 1:K)`）；對資料列的迴圈也接受，但文件主推向量化。
- `dims` 的大小與標籤從資料的因子欄取；不在資料裡的軸由 `coords` 給。

## 5. 驗證計畫

1. 原型：自製 BUGS 前端，只處理單層迴圈、巢狀索引、連結函數。
2. 例子：Seeds、HPV、2PL。比對自製前端與 nimble 前端的 `code_text` 與 `obj$fn`（相同到機器精度），並記錄建模式的時間與記憶體。
3. 擴充到現有全套測試（488 個），兩個前端逐一相等。
4. 內嵌語法原型：2PL、Seeds，它產生的中介表示要與 BUGS 寫法相同。

## 6. 已討論的決定

- 語法解析用 base R `parse()`；BUGS 語法幾乎就是 R 語法。
- rjags／R2jags 不能當前端：圖存在 JAGS 的 C++ 物件（`ptr`），R 只拿得到原文與變數名稱（2026-12-05 本機實測）。
- greta 只參考設計，不搬程式碼；後端（TensorFlow）對 jaba 無用。
- 內嵌語法用靜態分析，不用執行式建圖：迴圈可以支援，與 BUGS 前端共用大半程式碼。代價是模式區塊內不能呼叫任意 R 函數（例如 `model.matrix()` 要先算好放進 `data`）。
- 與 nella 分工：nella 走公式語法；jaba 的內嵌語法是「BUGS 的 R 原生版」，處理公式表達不了的一般模式。

## 7. 待決定（由作者拍板）

- [ ] 分配名稱：`normal()` 還是沿用 `dnorm()`？參數化預設 `sd` 還是 `tau`？
- [ ] 新匯出的函數名稱：`jaba_model()`、`integrate()`、`potential()`、`ordered()`、`report()`
- [ ] 方陣的軸名稱：同名軸按位置解讀，或規定 `c("factor", "factor_")`
- [ ] 不等長的軸（類別數不同的題目）：補齊加遮罩，或門檻改長格式
- [ ] 是否接受 BUGS 沒有的標記（在 BUGS 碼裡直接寫哪個變數要積掉）
- [ ] 自製前端成熟後，nimble 從 Depends 降為 Suggests 的時機
- [ ] 物件欄位分穩定與內部兩級，以及要提供哪些存取函數
- [ ] 21 個匯出函數的成熟度標記（穩定／實驗中）
- [ ] 設計草稿何時進 dev（repo 公開，進 dev 即公開）

## 8. 分支計畫

原則：不讓研究分支長成「新版 jaba」再一次合併。新前端在 dev 上逐步長出來，與 nimble 前端並存，
用內部開關切換；每次合回 dev 都以 nimble 前端為對照組。對外介面 `jaba(code, data, method = )` 不變。

```
main  ──●───────────●────────────●────────────●──▶   只收發布版
        0.4.2       0.5.x        0.6.0        1.0.0
          ╲         ↑            ↑            ↑
dev  ──────●──●──●──●──●──●──●───●──●──●──●───●──▶   整合
              ↑     ↑     ↑      ↑     ↑
              fe/ir │  fe/reader │     fe/dsl          短命的功能分支，合回 dev
```

| 階段 | 分支 | 內容 | 版本 |
|---|---|---|---|
| 0 | `research/frontend` | 設計草稿與試做原型（spike），驗證可行性；原型程式碼可以丟掉重寫 | 不發版 |
| 1 | `fe/ir`、`fe/bugs-reader`（從 dev 開，合回 dev） | 新前端放新檔（`R/ir.R`、`R/reader_bugs.R`），全部內部函數；`options(jaba.frontend = "nimble")` 為預設；測試同時跑兩個前端並比對目標函數 | 0.5.x |
| 2 | 合進 dev | 預設改成 `"jaba"`，nimble 留作後備，NEWS 寫明如何切回 | 0.6.0 |
| 3 | `fe/dsl` | 新增 `jaba_model()` 內嵌語法（實驗中），增加功能，不取代 BUGS | 0.7.0 |
| 4 | 合進 dev | nimble 從 Depends 降為 Suggests，移除 `model$nimble`，nimble 只用於比對測試 | 1.0.0 |

git 細節：

- 功能分支一個只做一件事，做完就合回 dev。
- 已推上遠端的分支用 merge，不 rebase，不 force push。
- main 只收發布版：dev 測完開 PR 進 main、打 tag。
- 每個分支可以各開一個 worktree。
- 版本號：切換預設前端對外介面不變，用 minor（0.6.0）；移除 `model$nimble` 與 nimble 改 Suggests 會影響直接取用欄位的使用者，留到 1.0.0。

## 9. 階段 0 原型結果（2026-12-05）

程式在 `spike/`：`reader.R`（BUGS 語法樹 → 中介表示，197 行）、`codegen.R`（中介表示 → RTMB，98 行）、
`compare.R`（比對腳本），輸出在 `spike/compare.log`。全程不呼叫 nimble。

比對方式：同一個模式，自製前端與 jaba 0.4.2 的 nimble 前端各建一次，都用 `bayes = TRUE`、潛在變數放 Laplace、
參數在原尺度（`log_par` 為空）。每個模式 5 組隨機參數，比兩件事：聯合密度 `obj$env$f(x_full)`，
以及 Laplace 積分後的外層目標 `obj$fn(outer)`。

| 模式 | 測到的功能 | 最大 \|聯合密度差\| | 最大 \|Laplace 目標差\| |
|---|---|---|---|
| Seeds | 左邊 `logit()`、`sd =`、`dunif` | 5.7e-14 | 5.7e-13 |
| HPV | `dlogis` 位置參數、`ilogit()`、決定性節點串接、兩個概似 | 1.8e-12 | 3.4e-11 |
| 2PL 寬格式（300 人 × 10 題） | 巢狀迴圈、矩陣資料 `y[p, j]`、分配參數內的運算式 | 1.4e-12 | 1.8e-09 |
| 2PL 長格式（同一筆資料） | 巢狀索引 `a[item[k]]`、JAGS 精確度 `dnorm(0, 0.25)`、`dlnorm(0, 1)` | 9.1e-13 | 1.8e-09 |

聯合密度相同到機器精度。Laplace 目標的差在 1e-9 以下：被積函數既然相同，
剩下的差應該來自內層 Newton 停在略為不同的點（收斂容忍度），這點沒有另外驗證。

建模式的時間（2PL 長格式，20 題；nimble 前端的分段取自 `model$timing`）：

| 列數 | 前端 | 總時間（秒） | 剖析 | 產生程式碼 | 錄帶 | R 記憶體峰值（MB） |
|---|---|---|---|---|---|---|
| 10,000 | nimble | 2.98 | 2.20 | 0.29 | 0.06 | 452 |
| 10,000 | 自製 | 0.16 | 0.03 | 0.00 | 0.13 | 304 |
| 40,000 | nimble | 11.04 | 7.99 | 1.21 | 0.26 | 502 |
| 40,000 | 自製 | 0.60 | 0.08 | 0.00 | 0.52 | 381 |
| 100,000 | nimble | 28.32 | 20.34 | 3.27 | 0.67 | 717 |
| 100,000 | 自製 | 1.71 | 0.22 | 0.00 | 1.49 | 542 |

- 剖析快約 90 倍（100,000 列：20.3 秒對 0.22 秒），總時間快約 16 倍。nimble 的時間隨列數線性成長，因為逐節點建圖。
- 自製前端的錄帶比較慢（約 2 倍）：jaba 有融合連結函數（例如 `dbin` 加 logit 直接用 robust 版本）等最佳化，原型沒做。
- 記憶體只量了 R 堆積的峰值（`gc()` 的 max used），不含 TMB 帶子的 C++ 記憶體，只能當粗略參考。

原型沒做、正式版要補的：

- 遞迴宣告（AR、狀態空間）、索引中的範圍（`x[1:3]`）、多變量分配、`T()`、`dinterval`
- 連結函數融合（`dbin` + logit → robust 版本），以及 jaba 現有的其他程式碼最佳化
- 資料部分缺失（NA）、部分決定性的變數（`mi[1] <- 0`）
- 自動分層（`auto_layers`）、預設先驗、起始值、界限與 `log_par` 轉換：原型一律用明確的層與原尺度
- 錯誤訊息
- 範圍依賴外層迴圈變數的迴圈（`loop_grid()` 寫了，但還沒有例子測過）

結論：宣告層的中介表示足以產生與 nimble 前端相同的目標函數，而且不必逐節點展開。階段 1 可以開始。
