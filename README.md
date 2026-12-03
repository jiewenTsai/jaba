# jaba：Just Another Bayesian Approximation

jaba 把 BUGS 模式（JAGS、WinBUGS、nimble 的寫法）改寫成向量化的 RTMB 目標函數，再交給 RTMB 的自動微分與 Laplace 近似。

它是**引擎，不是新估計量**：每一種積分方法都是已有的工具。jaba 只做兩件事：

- 讓使用者用熟悉的 BUGS 寫法描述模式；
- 讓每個未知量各自選一種積分方法。

版本：0.3.0（2026-12-03）。v0.1 只有外層 ML；v0.2 加上貝氏外層（EB、AGHQ／ELGM、tmbstan、MH、Gibbs）；v0.3 把估計函數收攏成 `jaba()` 加三個入口 `jaba_ml()`、`jaba_elgm()`、`jaba_mcmc()`。各版的變更見 [NEWS.md](NEWS.md)。

安裝（私人 repo，需要有權限的 GitHub token，例如 `gh auth login` 之後設 `GITHUB_PAT`）：

```r
remotes::install_github("jiewenTsai/jaba")
```

## 術語

| 術語 | 一句話 |
|---|---|
| 外層參數 | 放在 `fixed` 的參數（題目參數、迴歸係數、變異數）；最佳化或對它做後驗近似 |
| 內層 | 在目標函數裡先積掉的未知量：`random`、`sr`、`marginalize` |
| Laplace | 把被積函數在眾數附近當成常態來積分；資訊多時準，資訊少時有偏 |
| SR | sequential reduction：在固定的中點格點上直接加總，每個單位各自算 |
| ML／MML | 最大概似。`jaba_ml()` 對 `fixed` 求最大值，內層（`random`、`sr`、`marginalize`）先積掉，所以有內層時就是邊際最大概似（MML；Laplace 與格點是近似積分）。放進 `fixed` 的量是被最大化而不是被積掉（profile），例如把 θ 放進 `fixed` 就是 JML |
| MAP | 後驗眾數；`bayes = TRUE` 時 `jaba_ml()` 給的是它，不是 ML |
| EB | INLA 與 ELGM 對「外層只用眾數一個點」的稱呼，在本套件就是 `jaba_elgm(k = 1)`，輸出標籤寫「Gaussian at the mode」。它不是古典的經驗貝氏：古典 EB 把超參數當已知、不給 SD；k = 1 給外層一個高斯近似，有 SD，但常偏小 |
| AGHQ | 自適應 Gauss–Hermite 求積：以眾數和曲率擺放 k 個點／維 |
| ELGM | 內層 Laplace、外層 AGHQ 的組合（Stringer 等，2023） |
| log p(y) | 證據（evidence）：對所有參數積分、**含先驗**的邊際概似；只在 `bayes = TRUE` 下有。和 ML 的 `-logLik` 不是同一個量 |
| SIR | sampling importance resampling：從高斯提議抽樣，再依真正的後驗權重重抽 |
| u 尺度 | 外層參數轉成無限制尺度後的值（log、logit），求積在這裡做 |

## 流程

```
BUGS 程式碼 ──nimble 剖析（不編譯）──> 宣告（declInfo）
           ──jaba 產生程式──> 向量化 RTMB 目標函數（−log L）
           ──RTMB::MakeADFun──> 錄帶
           ──外層──> jaba_ml()    最大化（ML；bayes = TRUE 時是 MAP）
                      jaba_elgm()  求積（k = 1 是眾數的高斯近似，k > 1 是 AGHQ，grid = "sparse" 是稀疏格點）
                      jaba_mcmc()  抽樣（method = "mh"、"stan"、"gibbs"）
```

使用者只需要四個函數：`jaba()` 建模，`jaba_ml()`、`jaba_elgm()`、`jaba_mcmc()` 三選一處理外層。`jaba_elgm()` 和 `jaba_mcmc()` 需要先驗；模式若是用 `bayes = FALSE` 建的，它們會自動用同樣的設定重建（並印出訊息）。結果的後處理：`summary()`、`coef()`、`jaba_values()`、`jaba_draws()`、`jaba_moment()`、`post_class()`。

`jaba(..., bayes = TRUE)` 會把 `fixed` 變數的先驗，以及 `log_par`、`pd_par` 轉換的 Jacobian 加進目標函數。這時 −`obj$fn` 是外層參數的對數後驗（差一個常數）；`random`、`sr`、`marginalize` 在裡面已經積掉。

### 貝氏外層怎麼做

- **無限制尺度。** 有界的外層參數（例如 `dgamma` 先驗的精確度、`dbeta` 先驗的 ρ）先用 log 或 logit 轉到無限制尺度 u，再加上轉換的 log Jacobian。EB 與 AGHQ 都在 u 尺度上做；摘要再逐元素轉回原尺度。
- **k = 1**（`jaba_elgm(k = 1)`）：在 u 尺度找後驗眾數，用 Hessian 給高斯近似，等於 AGHQ 取 k = 1。它也給 Laplace 近似的對數邊際概似 log p(y)。
  - **和 INLA 的 EB 等價在哪裡。** INLA 的 `int.strategy = "eb"`（Stringer 等人 2023 的 ELGM 也沿用 EB 這個名稱）對超參數只用眾數 θ* 一個點積分。所以潛在變數的後驗是 p(x | θ*, y)，log p(y) 是 Laplace 近似。k = 1 的 AGHQ 也只有這一個點，兩者在這一步相同。
  - **和 INLA 的 EB 不同在哪裡。** 外層參數本身的摘要不同：k = 1 直接報 Hessian 給的高斯（在 u 尺度，再轉回原尺度）；INLA 的超參數邊際另外計算，不一定是這個高斯。
  - **和古典經驗貝氏的差別。** 古典 EB 把超參數的估計值當已知代入，不給它後驗 SD。k = 1 有給 SD，但常偏小 10–30%，報區間前請用 k > 1 或 `jaba_draws(method = "sir")` 檢查。
- **AGHQ**（`jaba_elgm(k)`，預設 k = 3）：用 aghq 套件在眾數附近放 kᵈ 個 Gauss–Hermite 點。平均數和 SD 用求積的動差，分位數用邊際後驗的分位數轉回原尺度。kᵈ 超過 `max_points` 時拒絕執行。
- **稀疏格點**（`jaba_elgm(k, grid = "sparse")`）：外層參數多時，改用 mvQuad 建的 Smolyak 稀疏格點（level k），交給 aghq 當 `basegrid`。其他參數函數的後驗期望用 `jaba_moment(fit, f)`。d = 30、level 3 只有 1,891 點（乘積格點是 3³⁰）。稀疏格點只做正規化與動差，所以摘要只有平均與 SD，分位數是 NA；要區間請用 `jaba_draws()`。
- **抽樣**（`jaba_draws()`）：
  - EB 預設從高斯近似抽樣；
  - AGHQ 預設用 sampling importance resampling（SIR）。提議分配是變異數放大 1.5 倍的高斯，權重用真正的對數後驗（內層已積掉）。
  - 實測（Seeds）：log τ 的尾巴很長，AGHQ k = 5 的 SD 少了 13%，SIR 把它拉回到和 tmbstan 一致。
- **tmbstan**（`jaba_mcmc(method = "stan")`）：
  - `laplace = FALSE`（預設）時 `random` 也抽樣，是黃金標準；
  - `laplace = TRUE` 時 `random` 維持 Laplace，抽的是和 EB／AGHQ 同一個後驗，用來分開「內層 Laplace 的誤差」和「外層求積的誤差」。
  - 不論哪一種，`sr` 和 `marginalize` 都在目標函數裡積掉：`marginalize` 對類別精確加總，`sr` 在給定的格點上加總（格點夠寬夠細才準）。

- **MH**（`jaba_mcmc()`，預設方法）：
  - 外層的隨機漫步 Metropolis–Hastings，內層照樣在目標函數裡積掉。這是 MCMC-INLA 的結構：外層抽樣，內層近似積分。
  - 提議分配是 u 尺度上的高斯，共變異取眾數處 Hessian 的反矩陣。warmup 期間調整步長（`iter` 含 warmup，和 Stan 相同），目標接受率 0.234，之後固定。
  - 每一步做一次目標函數評估；有 `random` 層時，就是一次內層最佳化。
  - 抽的是和 AGHQ 同一個近似後驗。用途是檢查 AGHQ 的 k 夠不夠，並當作 Gibbs 的連續步驟。
  - 實測（Seeds，20,000 次，8 秒）：log τ 的 SD，MH 是 1.23。AGHQ k = 3、5、7 依序是 0.97、1.13、1.22，SIR 是 1.25。k 太小會低估長尾。
- **Gibbs**（`jaba_mcmc(model, gibbs = list(cp = 1:K))`）：
  - 適用於離散外層參數，例如變點、模式指標。這類參數沒有梯度，不能放 `fixed`。
  - BUGS 裡照常寫先驗（`cp ~ dcat(pi[1:K])`），`jaba()` 時在 `data` 給 cp 一個起始值。jaba 對每個值各建一個模式，把該值當資料傳入，所以先驗會自動算進去。
  - 每次迭代：先對每個離散參數列舉候選值，從精確的條件分配抽；再對連續參數做 MH。
  - 模式數是各離散參數值數的乘積，所以只適合少數幾個、各有幾十個值的離散參數。
  - 離散變數若是每人一個（潛在類別），請用 `marginalize`：一次評估就精確加總，比 Gibbs 便宜。
  - 實測（Poisson 變點，T = 30，29 個模式）：建模式 9.7 秒，抽樣 16 秒。cp 的後驗和封閉解的全變異距離是 0.005，E[λ₁]、E[λ₂] 的誤差在 2 個 MCSE 以內（`bench/mcmc/changepoint.R`）。
- **為什麼不做 MALA**：外層全是連續參數時，`jaba_mcmc(method = "stan")` 的 NUTS 已經比 MALA 好；需要 MH 的場合主要是離散參數，而離散參數沒有梯度。

`blavaan2bugs()` 接在最前面。它用 blavaan 自己的 JAGS 匯出（`target = "jags"`），把 lavaan 語法的模式變成 BUGS 程式碼。

## 分層

每個未知量放進一層：

| 層 | 意思 | 積分或估計 |
|---|---|---|
| `fixed` | 外層參數 | `jaba_ml()` 最佳化；ML 下不使用它們的先驗 |
| `random` | 資訊多的隨機效果 | Laplace 近似（RTMB） |
| `sr` | 每人一個潛在變數（例如 θ） | 中點格點直接加總（sequential reduction），寫在目標函數裡 |
| `marginalize` | 一個離散的 `dcat()` 索引節點（潛在類別） | 對類別精確加總；`post_class()` 給後驗類別機率 |
| `pd_par` | `fixed` 裡的正定矩陣 | log-Cholesky 尺度 |
| `log_par` | `fixed` 裡的正值參數 | log 尺度 |

分層的原則：

- θ 交給 SR：每個 θ 只有 J 題的資訊，Laplace 把它的後驗當成常態，J 小時近似差，誤差會跑到 θ 的變異數等外層參數上。
- 資訊多的效果（每單位很多觀察值）交給 Laplace。反過來，這種效果**不要**放 `sr`：後驗很窄時固定格點只落到一兩個點，格點加總會失準（Bilodeau, Stringer & Tang, 2026 的定理 1 說的就是非自適應格點的這個問題）。
- 離散類別精確加總。

ML 下哪些 BUGS 行會用到：只有 `fixed` 變數的先驗被丟掉。`theta[p] ~ dnorm(0, 1)`、`b[i] ~ dnorm(0, tau)` 這種內層變數的分配是模式的一部分，一律保留。以上面 2PL 為例：`a[j] ~ dlnorm(...)`、`b[j] ~ dnorm(...)` 在 ML 下不用，`theta[p] ~ dnorm(0, 1)` 和 `y[p, j] ~ dbern(...)` 會用到。

`sr` 的格點：
- 預設 `seq(-7, 7, 0.2)`，也就是 70 個中點，假設 θ 的先驗是標準常態。
- θ 的尺度要估時，寫成非中心化：`z[p] ~ dnorm(0, 1)`，在 likelihood 裡用 `sigma * z[p]`，格點才不會隨 σ 變粗。
  - 中心化寫法（`u[g] ~ dnorm(0, sd = sigma)` 直接放 `sr`）在 σ 小於格點步長時會失準，可能造出假的極值。實測：群間沒有變異的 GLMM（σ 的 MLE 為 0），步長 0.2 時 `jaba_ml()` 停在 σ = 0.113，收斂碼 0、梯度 1e−5，−logLik 比真正的解（σ = 0）大 1.09。
  - `jaba_ml()` 會檢查：`sr` 變數的先驗是 `dnorm` 時，把估計值代入算出先驗 SD，小於格點步長就警告。非中心化寫法在同一份資料上正確停在 σ = 0。σ = 0.77 時兩種寫法的結果相同到 1e−7。
- 格點範圍太窄時，SR 會把範圍外的機率直接丟掉，概似有偏誤，σ 也會被拉小。實測（Rasch，1000 人、20 題，預設 ±7 的格點，θ 用中心化寫法）：

  | σ 真值 | 中心化 σ̂ | 非中心化 σ̂ | −logLik 差 | 範圍外先驗機率 |
  |---|---|---|---|---|
  | 1.5 | 1.457 | 1.457 | 0.001 | 1.5e−6 |
  | 2.5 | 2.372 | 2.419 | 3.4 | 0.0032 |
  | 4.0 | 3.302 | 3.951 | 63.1 | 0.034 |

  非中心化寫法的格點放在 z 上，範圍是 ±7 個 σ，不受 σ 大小影響。

  `jaba_ml(check_grid = )` 檢查格點範圍：
  - 把每個 `sr` 格點兩端各加寬原範圍的一半（步長不變）重新建模，在估計值算 −logLik；和原格點差超過 0.01 就警告。先驗或後驗被截掉都抓得到：題目很簡單、格點 ±4 時，標準常態先驗只有 6e−5 落在格點外，但全對的人後驗被截掉，−logLik 差 0.049，會警告；±7 不警告。
  - 預設（`check_grid = NULL`）只在需要時重算：估計值下的 `dnorm` 先驗有超過 1e−10 落在格點外（或先驗不是 `dnorm`），而且建模花不到 10 秒。理由：後驗落在格點外的機率不超過「先驗落在格點外的機率 ÷ p(yᵢ)」。預設 ±7 配標準常態先驗時是 2.6e−12，可以略過，不多花時間。
  - 不重算時（`check_grid = FALSE`，或建模超過 10 秒）退回只看先驗：範圍外的先驗機率大於 1e−4 就警告。
- 題數很多時，θ 的後驗很窄，固定格點會失準。實測預設步長 0.2，對照步長 0.01：

  | 設定 | −logLik 差 |
  |---|---|
  | J = 20 | < 1e−4 |
  | J = 60 | 0.004 |
  | J = 200（a 約 3） | 2.2，b 差到 0.1 |

  題數多時，請把步長減半確認結果不變，或改放 `random`。
- 先驗有界的 `sr` 變數（`dunif`、`dbeta`、正值分配），格點必須落在支撐內，否則 jaba() 會報錯。
- 每人超過一維時（例如 `theta[p, 1:2] ~ dmnorm(...)`），格點是各維格點的乘積。成本是格點數的維數次方。目前只有一個二維 2PL 對照過 mirt。
- **記憶體。** 只有 `sr` 時，記憶體隨資料筆數成長，和格點數無關（2PL 實測每筆約 90 bytes，P = 2000、J = 10 只多 110 MB）。`sr` 和 `random` 混用時，內層 Laplace 要在每個 `sr` 單位的每個格點上算，記憶體約為

  `sr` 單位數 × 格點數 × (每單位資料筆數 + r²) × 280 bytes，

  r 是一個 `sr` 單位碰到的 `random` 元素數。交叉設計（θ 放 `sr`、題目效果放 `random`）的 r 是題數，所以成長很快；巢狀設計（θ 在學校效果下）的 r 是 1。jaba() 建模時會算這個預估，超過可用記憶體的一半就警告。實測的預估誤差在 ±20% 以內（P 100–2000、J 10–20、格點 30–120，最大 2.2 GB）。

jaba() 建模時會檢查：
- 各層的名稱是否存在；
- 各層是否互斥；
- `log_par`、`pd_par` 是否屬於 `fixed`；
- `fixed` 變數的起始值是否齊全，`log_par` 的起始值是否為正；
- 影響資料的隨機節點是否都放進了某一層。

沒放進任何一層的未知量會被當成常數。所以 jaba() 遇到這種情況會報錯，請你決定它的歸屬，或改放 `constants`。只用來預測、不影響資料的節點（例如 `y_new`）不需要分層。

`summary()` 的 SE 來自外層參數的 Hessian：
- 沒有 `random`／`sr` 時用 AD 的精確 Hessian。
- 有的話，對 AD 梯度做中心差分，每個參數的步長從 1e−3·max(|x|, 1) 開始每次除以 10，直到相鄰兩次的曲率差不到 1%。算好的 Hessian 再交給 `sdreport()`。
- 為什麼不用 `sdreport()` 預設的 `optimHess`：它的步長固定是 1e−3，參數的 SE 遠小於 1e−3 時會算錯。實測（GLMM，x 乘 1e5，β1 約 1e−5）：`optimHess` 的 SE 多 6 倍，numDeriv 少 6%；新做法和 x 標準化的結果一致到 1e−5。一般尺度下新舊 SE 差不到 6e−6，`summary()` 的時間約變成 2.5 倍（交叉三層 0.5 → 1.3 秒）。
- `jaba_elgm()` 的 AGHQ Hessian 也用同一個做法。

SE 遇到三種情況會給 NA 並警告，其他參數的 SE 照常算（把這些參數當作固定）：

| 情況 | 例子 | 判準 |
|---|---|---|
| 停在 `lower`／`upper` 上 | 變異成分的 MLE 為 0 | 估計值和界限的差 ≤ 1e−6。一般的 SE 在邊界上不適用，檢定要用 chi-bar-square 混合分配 |
| 跑向無限遠 | LCA 某類別某題的機率是 0 或 1；完全分離 | Hessian 最小特徵值 < 1e−7 × 最大特徵值，而且沿這個方向往兩邊走、二次近似預期上升 2 的距離時，有一邊的概似上升不到預期的 1/4（一邊是平的）。第二步讓判準不受參數尺度影響：x 的 SD 是 1e4、1e5 時，特徵值比也會小於 1e−7，但兩邊都照二次式上升，所以不算邊界 |
| 概似沿山脊是平的 | 只有 1 題時的 b 與 σ | Hessian 縮放成對角線為 1 後，最小特徵值 < 1e−4（估計值的相關幾乎是 ±1）。實測：不可識別 1.5e−5，共線但可識別的迴歸（r = 0.9988）1.3e−3 |

資料裡的 `NA` 會被略過（隨機缺失下的 ML），結果和先刪掉 NA 再用長格式寫完全相同。

`dbern(ilogit(eta))` 與 `dbin(ilogit(eta), n)` 會自動改在 logit 尺度上算（`RTMB::dbinom_robust`）。原因：eta 大於約 37 時，ilogit 在雙精度下等於 1，y = 0 的 log(1 − p) 變成 −Inf，`sr` 的格點加總再把它變成 NaN。交叉 2PL 的壓力測試裡，a 估到約 7 時就遇到一次。這個改寫也涵蓋 nimble 自動拆出的 `lifted_ilogit_...` 節點，以及使用者寫的 `p[i] <- ilogit(eta[i])`（只要 `p` 沒有其他寫法的宣告）。用其他式子寫機率（例如 `1 / (1 + exp(-eta))`）不會被改寫。

同樣的道理，`exp` 也改在 log 尺度上算（|eta| > 709 時 exp 溢位或變成 0）：
- `dpois(exp(eta))` 與 `log(lambda[i]) <- eta[i]` 改用 `dpois_log`，直接吃 log λ。
- softmax 寫法 `p[k] <- e[k] / sum(e[1:K])`（`e[k] <- exp(...)`）改存 log p，用 logsumexp 正規化；`dcat(p[1:K])` 與 `marginalize` 的類別機率都適用。
- `log(exp(E))` 化簡成 E。
- 實測：在中等的 eta 下和沒改寫的寫法一致到 1e−10；未改寫的寫法在 log a = 5（Poisson）、7（softmax）時變成 NaN，改寫後有限。

`jaba_ml()` 會吞掉 `nlminb` 的「NA/NaN function evaluation」警告，次數記在 `fit$n_nan_eval`。這個警告來自最佳化中途試到參數空間外的點（例如共變矩陣不正定），`nlminb` 會自己縮步退回，不影響結果（PoliticalDemocracy SEM 仍和 lavaan 的 −logLik 1548.818 一致）。最後的收斂碼與梯度照常檢查。

### 尺度：`log_par` 影響哪些輸出

| 輸出 | 尺度 |
|---|---|
| `jaba_values(fit)` | 原尺度（a，不是 log a） |
| `coef(fit)`、`summary(fit)` 的 `est`／`se`、`fit$par` | `model$obj$par` 的尺度，名稱標成 `log(a)`；`summary()` 另給原尺度的 `par_orig`／`est_orig`／`se_orig`（標籤是 `a`，SE 用 delta 法） |
| `jaba_elgm()`／`jaba_mcmc()` 的摘要、`jaba_draws()`、`jaba_moment()` 的 `f` 收到的值 | `model$obj$par` 的尺度：`log_par` 變數是 log 值。`jaba_moment()` 的 `f` 裡名字仍是 `a`，值是 log a |
| `lower`、`upper` | `model$obj$par` 的尺度 |

正值先驗（`dgamma` 等）在沒有 `log_par` 時，外層下界是 1e−8；`dunif(min, max)` 的界限取自 min、max。像 `dgamma(0.001, 0.001)` 這種先驗，有 97.6% 的質量在 1e−8 以下，所以這時的後驗與 log p(y) 等於用了截斷的先驗。那一段的概似通常可以忽略，但要知道有這件事。改用 `log_par` 就沒有截斷。`dflat`、`dhalfflat` 這類不正常先驗下，log p(y) 沒有意義。

`bayes = TRUE` 時，加不加 `log_par` 會改變後驗眾數。Jacobian 會讓目標函數變成 log a 的後驗，所以 `jaba_ml()` 的 MAP 是 log a 的眾數，不是 a 的眾數。後驗平均和分位數則不受影響，只差在轉換。

### `dcat_sum_one`：省掉 dcat 的正規化

資料節點 `y[i] ~ dcat(p[i, 1:K])` 的對數密度預設是 `log p[i, y_i] − log Σ_k p[i, k]`。如果 BUGS 程式碼已經讓機率加總為 1（例如有序模式寫成累積機率的差），可以設 `jaba(..., dcat_sum_one = TRUE)`，省掉後面那一項。機率沒有加總為 1 時開這個選項，目標函數就是錯的，jaba 不會檢查。`marginalize` 的索引節點一律正規化。

k23（Kruschke 電影評分，有序 probit，7 類）：

| 模式 | −logLik（兩種相同） | 每次 fn＋gr（預設 → sum_one） | 估計時間 |
|---|---|---|---|
| 只有外層 | 158.86887 | 0.03 → 0.03 ms | 0.002 → 0.001 秒 |
| 年代 Laplace | 166.07041 | 0.83 → 0.57 ms | 0.048 → 0.015 秒 |
| 年代 SR | 166.07040 | 0.40 → 0.17 ms | 0.028 → 0.012 秒 |
| 年代 Laplace ＋ 年份 | 158.86887 | 0.90 → 0.57 ms | 0.037 → 0.022 秒 |

時間都很短，只能看相對大小。

## 理論基礎

- **ELGM**：Stringer, Brown & Stafford (2023, *JCGS* 32(1), 84–98)。內層用 Laplace，外層用 AGHQ 對低維超參數積分。jaba 的「近似貝氏」指這個外層。
- **SR 放進 RTMB**：Cahill, Thorson & Kristensen (2026, arXiv:2609.13333，預印本，未經同儕審查)。摘要所述：自動化簡並邊際化離散潛在變數，再和 AD、Laplace 一起估計。jaba 的 `sr` 與 `marginalize` 屬於這一支。
- **SR 的統計來源**：Ogden (2015)。
- **按塊替換積分規則**：Hamasha (2026, *MethodsX*) 是同期的平行做法。

各部件的出處（2026-12-03 以 Crossref／arXiv 核對卷期）：

- **RTMB／TMB**：Kristensen, Nielsen, Berg, Skaug & Bell (2016, *JSS* 70(5))，doi:10.18637/jss.v070.i05。自動微分與內層 Laplace。
- **nimble**（只用來剖析 BUGS）：de Valpine, Turek, Paciorek, Anderson-Bergman, Temple Lang & Bodik (2017, *JCGS* 26(2), 403–413)，doi:10.1080/10618600.2016.1172487。
- **blavaan**（`blavaan2bugs()` 的來源）：Merkle & Rosseel (2018, *JSS* 85(4))，doi:10.18637/jss.v085.i04。
- **aghq 套件**（`jaba_elgm()` 的外層求積）：Stringer (2021, arXiv:2101.04468，預印本)。
- **稀疏格點**（`grid = "sparse"`）：Heiss & Winschel (2008, *Journal of Econometrics* 144(1), 62–80)，doi:10.1016/j.jeconom.2007.12.004。Smolyak 型稀疏格點用在概似積分；格點由 mvQuad 套件建立。
- **tmbstan**（`jaba_mcmc(method = "stan")`，含 `laplace = TRUE`）：Monnahan & Kristensen (2018, *PLOS ONE* 13(5), e0197954)，doi:10.1371/journal.pone.0197954。
- **MCMC 外層加近似內層**（`jaba_mcmc()` 的 MH 與 Gibbs）：Gómez-Rubio & Rue (2018, *Statistics and Computing*)，MCMC-INLA。卷期尚未核對。
- **SIR**（`jaba_draws()`）：Rubin (1988) 的 sampling–importance resampling，收於 *Bayesian Statistics 3*；書章沒有 DOI，頁碼尚未核對。

誠實說明：

- `jaba_ml()` 是 ML，不是貝氏。`bayes = TRUE` 時 `jaba_ml()` 給的是後驗眾數（MAP），在 `model$obj$par` 的尺度上找（見上方「尺度」）。標準誤用 `summary(fit)`（`RTMB::sdreport()`）。
- jaba 的 AGHQ 是用 aghq 套件對外層做求積，內層由 RTMB 處理，這和 ELGM 的分工相同。jaba 沒有呼叫 `aghq::marginal_laplace_tmb()`，所以不會產生隨機效果的後驗抽樣。要隨機效果的後驗，請用 `jaba_mcmc(method = "stan", laplace = FALSE)`。
- AGHQ 的乘積格點數是 kᵈ，只適合外層參數少的模式。外層參數多時（例如 blavaan 的 CFA，d = 30）用稀疏格點、EB，或 EB 加 SIR。

## 範例

```r
library(jaba)   # 同時附加 nimble，nimbleCode() 直接可用

y <- as.matrix(mirt::expand.table(mirt::LSAT7))   # 1000 人 × 5 題
code <- nimbleCode({
  for (j in 1:J) {
    a[j] ~ dlnorm(0, sdlog = 1)
    b[j] ~ dnorm(0, sd = 2)
  }
  for (p in 1:P) {
    theta[p] ~ dnorm(0, sd = 1)
    for (j in 1:J) {
      y[p, j] ~ dbern(ilogit(a[j] * (theta[p] - b[j])))
    }
  }
})
mod <- jaba(code, data = list(y = y), constants = list(P = nrow(y), J = ncol(y)),
  inits = list(a = rep(1, ncol(y)), b = rep(0, ncol(y))),   # theta 沒給起始值時從 0 開始
  fixed = c("a", "b"), sr = "theta", log_par = "a", sr_grid = seq(-7, 7, 0.1))   # 0.1：和 mirt 的點數對齊
fit <- jaba_ml(mod)   # -logLik 2658.805
jaba_values(fit)      # 原尺度的 a、b
summary(fit)          # 標準誤
```

blavaan：

```r
spec <- blavaan2bugs("visual =~ x1 + x2 + x3
                      textual =~ x4 + x5 + x6
                      speed =~ x7 + x8 + x9",
  data = lavaan::HolzingerSwineford1939, fun = "bcfa")
fit <- jaba_ml(jaba(spec))
coef(fit)   # lavaan 的參數名稱：變異數（不是精確度）、殘差共變
```

完整腳本在 `inst/examples/`：

| 檔案 | 內容 |
|---|---|
| `01_2pl_lsat7.R` | 2PL；θ 用 SR |
| `02_lca_marginalize.R` | 潛在類別；`cls[i] ~ dcat()` 精確加總 |
| `03_blavaan_cfa.R` | blavaan CFA，對照 lavaan |
| `04_blavaan_sem.R` | blavaan SEM，含等同限制與殘差共變，對照 lavaan |
| `05_seeds_bayes.R` | Seeds（BUGS Vol. I）：EB、AGHQ k = 3、tmbstan（下方驗證表的 k = 5 來自 L5 測試） |
| `06_blavaan_cfa_bayes.R` | blavaan CFA 的貝氏版：EB、EB＋SIR、稀疏格點 AGHQ，對照 blavaan 的 JAGS MCMC（同一份程式碼與先驗） |

## 驗證（2026-12-03）

| 例子 | 參考 | −logLik 差 | 參數差 |
|---|---|---|---|
| LSAT7 2PL（SR，140 中點） | mirt 1.47（141 點，±7） | 約 4e−7 | a、b < 1e−4 |
| HS CFA（`blavaan2bugs`） | lavaan 0.7.2 | < 1e−8 | 30 個自由參數 ≤ 2.1e−6 |
| PoliticalDemocracy SEM（兩階段起點） | lavaan | 印到 3 位小數相同（1548.818）；L5 測試相對容差 1e−8 | 最大 1.2e−4（殘差共變 y2~~y4）；擬合約 140 秒 |

貝氏外層（Seeds，外層 d = 5：α0、α1、α2、α12、log τ；後驗 SD）：

| 方法 | α0 | α1 | α2 | α12 | log τ | 時間 |
|---|---|---|---|---|---|---|
| EB（k = 1） | 0.167 | 0.278 | 0.237 | 0.385 | 0.92 | 0.03 秒 |
| AGHQ k = 5 | 0.188 | 0.308 | 0.267 | 0.427 | 1.13 | 5.7 秒 |
| AGHQ k = 5＋SIR 抽樣 | 0.189 | 0.306 | 0.267 | 0.428 | 1.29 | |
| tmbstan，`laplace = TRUE`（和 EB／AGHQ 同一個後驗） | 0.193 | 0.314 | 0.276 | 0.441 | 1.30 | 97 秒 |
| tmbstan，`laplace = FALSE`（b 也抽樣） | 0.194 | 0.312 | 0.276 | 0.435 | 1.25 | 5.3 秒 |

讀法：

- **內層 Laplace 在這裡是準的。** 兩種 tmbstan 的結果很接近。
- **差距主要來自外層求積的點數。** log τ 在 gamma(0.001, 0.001) 先驗下尾巴很長，k = 5 抓不到，SIR 可以補回來。
- **EB 的 SD 少 10–30%**，和作者其他 RTMB 模式的經驗方向相同。

blavaan CFA 的貝氏版（HS，外層 d = 30，blavaan 的預設先驗；`06_blavaan_cfa_bayes.R`）。參考是 blavaan 用同一份程式碼跑的 JAGS MCMC（3 條鏈 × 5000，約 70 秒）：

| 方法 | 時間 | 平均差／JAGS 後驗 SD（最大） | SD 比（範圍） |
|---|---|---|---|
| EB（高斯近似） | 1 秒 | 0.67（speed ~~ speed） | 0.81–1.11 |
| EB＋SIR（10000 個提議，ESS 約 800） | 約 1 分（含換算成 lavaan 參數） | 0.17 | 0.90–1.06 |
| 稀疏格點 AGHQ，level 3（1,891 點） | 2.3 秒；換算成 lavaan 參數的動差約 20 秒 | 0.09 | 0.65–1.03 |

（`06_blavaan_cfa_bayes.R`，2026-12-03。）

- EB 偏差最大的是 speed 因子：x9 的負荷量、因子變異數，因為這些參數的後驗偏斜。SIR 修正後，剩下的差距在 Monte Carlo 誤差的量級。
- 稀疏格點的平均最準，而且沒有抽樣誤差；但 SD 在偏斜的參數上低估（最低是 JAGS 的 0.65，在 speed 因子的負荷量）。level 3 的稀疏格點只對 u 的低次多項式精確，偏斜參數的二階動差抓不準。建議：稀疏格點拿平均與 log p(y)，區間用 SIR。
- log p(y)：EB −3858.105，稀疏格點 −3858.112。

開發時的另一份驗證在作者的開發目錄（`nella/comparison/bugs_rtmb/`，不隨套件發佈）：

- 6 本書 28 個 BUGS 例子，對照各書的移植版；
- 邊際化：LCA、DINA（對照 CDM）、LGMM；
- 公平計時。

## 測試

`tests/testthat` 按 rtmb-testing 分層：

| 層 | 內容 |
|---|---|
| L1 結構 | 目標函數有限、參數個數、`post_class` 列和為 1 |
| L2 導數 | AD 梯度對 numDeriv（SR 層、邊際化層）；`pd_par` 的 Jacobian 對數值 Jacobian（2 × 2 Wishart，1e−8）；界限轉換的反函數、導數、Jacobian；`bayes = TRUE` 加進先驗 |
| L3 積分 | SR 對中點格點直接加總（1e−10）、邊際化對逐類加總（1e−10）、θ 用 Laplace 與 SR 的差異；共軛常態平均數：AGHQ 與 EB 的後驗平均、SD、log p(y) 對封閉解（1e−6）；三維常態迴歸：稀疏格點 AGHQ 的平均、SD、二階動差、log p(y) 對封閉解（1e−6）；稀疏格點點數上界對 mvQuad |
| L4 參考值 | mirt 2PL、lavaan CFA；參考值凍結在 `testdata/reference.rds`，由 `testdata/make_reference.R` 產生 |
| L5 | PoliticalDemocracy SEM（約 2–3 分）；Seeds 的 AGHQ k = 5 與 SIR 對 tmbstan（約 20 秒）；只在 `JABA_TEST_LEVEL=5` 時跑 |

```sh
Rscript -e 'testthat::test_local(".")'
JABA_TEST_LEVEL=5 Rscript -e 'testthat::test_local(".")'
```

## 已知限制

- **nimble 必須附加。** 它在 `Depends`，因為 nimble 建模時會呼叫未加前綴的內部函數。
- **ordinal 指標不支援。** blavaan 只有 Stan 目標支援 ordinal，JAGS 匯出不支援，所以 `blavaan2bugs()` 只處理連續指標。
- **殘差共變有不可微點。** blavaan 用幻影變數寫殘差共變：ρ = −1 + 2·parvec，負荷量 sign(ρ)·sqrt(|ρ|θ)，在 ρ = 0 不可微，而預設起點正好在 ρ = 0。`jaba_ml()` 遇到這種模式會自動走兩階段起點：
  1. ρ 固定在 1e−4，估其他參數；
  2. 以 Laplace 眾數的殘差相關乘 0.8 作為 ρ 的起點，再估全部參數。
- **`marginalize` 一次只能一個索引節點**，而且它的先驗必須是 `dcat()`。
- **貝氏外層的起點。** `jaba_elgm()`／`jaba_mcmc()` 預設先跑 `jaba_ml()`（blavaan 有殘差共變時走兩階段），再在 u 尺度重新找眾數。
- **外層 Hessian 是對 AD 梯度做數值差分**（`summary()` 與 AGHQ 都是），每個參數要先找步長，約 4d 到 2(max_shrink + 1)d 次梯度計算，外層 d 大時慢。
- **只有 `ilogit`、`exp` 與 softmax 會改寫到穩定尺度**，其他連結（`phi()`、`icloglog()`、手寫的 logistic）照字面算，極端值可能溢位。
- **大型模式的 nimble 建模成本沒有系統量過。** 建模超過 10 秒時，`jaba_ml()` 的格點範圍檢查只看先驗，要完整檢查請設 `check_grid = TRUE`。
- **錄帶時間隨節點數增加。** 每列一個迴圈的寫法（例如列的參數不同的 `dmnorm`）沒辦法完全向量化。

## 之後可以做

- 隨機效果的後驗（暫不做，2026-12-03 決定）：在 AGHQ 每個外層格點存下內層眾數與 Hessian（SR 存格點權重），對外層權重加總成高斯混合，做法同 INLA／ELGM。目前要隨機效果的後驗請用 `jaba_mcmc(method = "stan", laplace = FALSE)`。
- `sr` 層的個人後驗（θ 的 EAP 與後驗 SD），對應 `marginalize` 層的 `post_class()`。
- 其他連結的穩定寫法：`phi()`（probit）、`icloglog()`、手寫的 `1 / (1 + exp(-eta))` 目前照字面算。
