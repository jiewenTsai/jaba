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
