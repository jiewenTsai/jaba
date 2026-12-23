# jaba

jaba 讀 `jaba_model()` 寫的模型，替每個參數區塊決定怎麼更新，再用同一份計畫跑 Gibbs 抽樣和 ECM。使用者只寫模型，不用手推全條件分配。

目前版本 0.10.0。

## 這個套件做什麼

| 工作 | 函數 | 說明 |
|---|---|---|
| 建模型 | `cond_model()` | 讀 jaba.ir 的模型與資料，檢查觀測值，建好宣告層級的圖 |
| 規劃 | `cond_plan()` | 每個參數區塊一列：支撐、讀到它的宣告、更新方式（常態、Gamma、離散、多變量常態、MH 等） |
| Gibbs 抽樣 | `cond_gibbs()` | logit 用 Pólya–Gamma 擴充，probit 用 Albert–Chib，共軛區塊精確抽，其餘用 MH。`collapse = TRUE` 把能力積掉再抽 |
| ECM | `cond_ecm()` | Gauss–Hermite 求積的邊際最大概似或事後眾數，含 SQUAREM 加速與離開鞍點 |
| 標準誤與分數 | `cond_se()`、`cond_scores()` | 觀察資訊加 delta 法。個人分數 |
| 條件最大概似 | `cond_model(..., cml = "theta")` | Rasch 家族的 CML 與貝氏 CML |
| 看步驟、換步驟 | `cond_setup()`、`set_step()`、`add_step()`、`cond_fit()`、`cond_callback()` | 仿 luz：演算法是一串有名字的步驟，可以換掉一步或掛回呼 |
| 檢查 | `cond_check_conditionals()`、`cond_geweke()`、`cond_check_ecm()`、`cond_check_mixing()`、`cond_check_grid()` | 任何規劃得出來的模型都能跑的通用檢查 |
| 畫圖 | `cond_mermaid()`、`cond_dot()`、`plot()` | 模型的 DAG、道德圖或更新計畫，輸出 Mermaid、Graphviz DOT 或 base R 圖 |
| 自訂分配 | `cond_distribution()` | 登記自己的對數密度 |

把抽樣器或 ECM 寫成可以讀、可以改的純 R 程式（`cond_code()`），以及訊息圖與規則（`cond_messages()`、`cond_rules()`），放在另一個套件 jaba.code。

支援的模型見下面各節：IRT（2PL、probit、PCM、GPCM、GRM、NRM、TPPCM）、多群組、bifactor、潛在類別與混合模型、認知診斷模型、CFA、成長曲線與 SEM、反應時間模型、貝氏 lasso 與尖峰厚板。

## 安裝

需要 R 4.4 以上，以及 C++ 編譯器（Windows 用 Rtools）。先裝 jaba.ir（模型語言）和 libjaba（C++ 標頭），再裝 jaba。

```r
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba.ir")
remotes::install_github("jiewenTsai/libjaba")
remotes::install_local("jaba")          # 這個套件的資料夾
```

測試要用到 pgladder 與 birtRcpp 時，也一起裝。沒有裝的話，那幾個測試會自動略過。

## 相關套件

| 套件 | 做什麼 |
|---|---|
| jaba.ir | 模型語言 `jaba_model()`、圖的中間表示、參數轉換、宣告層級的圖計畫。其他套件都讀它 |
| jaba | 這個套件。從圖規劃條件更新，跑 Gibbs 與 ECM（C++ 核心） |
| jaba.code | 把 jaba 的模型寫成可以單獨執行的 R 程式。訊息圖與規則可以逐條改 |
| jaba.rtmb | RTMB 引擎。每個未知數各用自己的積分方法（求積、格點、加總、Laplace），外層 ML、ELGM 或 MCMC |
| jaba.torch | R torch 引擎。把模型寫成 lumos 的函數模型，做 MML、MAP、Laplace、變分與抽樣 |
| lumos | float64 的 torch 原語、雙射、求積與批次引擎，jaba.torch 的底層 |
| libjaba | header-only 的 C++ 核心（Pólya–Gamma、截斷常態、次序反應、初等對稱函數），jaba 連結它 |

## 用法

```r
library(jaba.ir)
library(jaba)

model <- jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})

cm <- cond_model(model, data)       # data：y、person、item、N、J
plan <- cond_plan(cm)
plan
#>  block   n     support  children update
#>      a   8    (0, Inf) y (logit) normal
#>      b   8 (-Inf, Inf) y (logit) normal
#>  theta 200 (-Inf, Inf) y (logit) normal

fit_gibbs <- cond_gibbs(cm, plan, n_iter = 2000, n_burn = 1000)
fit_ecm <- cond_ecm(cm, plan, prior = "ml")
```

## 看步驟、換步驟、掛回呼（仿 luz）

luz 把訓練迴圈固定下來，使用者只換其中一步，或在固定的時間點掛回呼。這裡照同樣的分工，給教學和自訂用。

```r
s <- cond_setup(cm, "gibbs")        # 或 "ecm"；方法的設定也放這裡，例如 prior = "ml"
s                                   # 一次掃描的每一步：名稱、種類、它抽的條件分配
fit <- cond_fit(s, n_iter = 2000, n_burn = 1000)
```

沒有換步驟、沒有回呼時，`cond_fit()` 和 `cond_gibbs()`、`cond_ecm()` 用同一個種子的結果完全相同，因為跑的是同一串步驟。

**換掉一步**。步驟是 `ctx` 的函數：從 `ctx$values` 讀目前的值，把新的值寫回去。`ctx$data` 是資料與常數。

```r
# 自己寫 Rasch 難度的 Polya-Gamma 抽樣
my_b <- function(ctx) {
  v <- ctx$values; person <- ctx$data$person; item <- ctx$data$item
  omega <- cond_draw_pg(1, v$theta[person] - v$b[item])
  prec <- 1 / 1.5^2 + rowsum(omega, item)[, 1]
  num <- rowsum(omega * v$theta[person] - (v$y - 0.5), item)[, 1]
  ctx$values$b <- rnorm(length(prec), num / prec, 1 / sqrt(prec))
}
s2 <- set_step(s, "b", my_b)
cond_geweke(s2)                     # 檢查整個掃描還對不對
```

- Gibbs：自己的步驟要讓那個區塊的全條件分配不變（精確抽樣或 MH）。它排在擴充變數之前，看不到擴充變數，和內建的 MH 區塊一樣。寫錯時 `cond_geweke()` 的 z 值會很大。
- `cond_log_conditional(ctx, "b", values)` 給每個元素的對數全條件密度（差一個常數），寫 MH 只要幾行。
- ECM：步驟從 `ctx$weights`（單位 × 節點的事後權重）和 `ctx$nodes` 算新的參數，用 `cond_check_ecm()` 檢查。有自己的 CM 步時不合併相同的人，也不用適應式格點。
- `add_step()` 多加一步，不取代內建的。
- 步驟改了資料、改了長度、或給出無限大的值，會馬上報錯並說是哪一步。

**回呼**。`cond_callback()` 在六個時間點呼叫：`on_fit_begin`、`on_iter_begin`、`on_step_begin`、`on_step_end`、`on_iter_end`、`on_fit_end`。

```r
# 看 EM 怎麼收斂：每一輪記下難度與目標函數
e <- cond_setup(cm, "ecm", prior = "ml", accelerate = FALSE)
fit <- cond_fit(e, callbacks = cond_callback_history())
matplot(fit$records$b, type = "l")

# 自己寫：提早停
stop_early <- cond_callback(on_iter_end = function(ctx) if (ctx$iter >= 50) ctx$stop <- TRUE)
```

`ctx$log(name, value)` 存的值會在 `fit$records`。內建的回呼有 `cond_callback_progress()` 與 `cond_callback_history()`。`accelerate = TRUE` 時 SQUAREM 會從外插的值多跑幾輪，回呼看到的目標函數可能暫時下降，教學時用 `accelerate = FALSE`。

### 可以自訂到哪裡

- **式子與連結函數**：模型裡可以寫任何 R 式子，或自己的函數（`options(jaba.ir.custom_funs = list(f = ...))`，或直接用呼叫環境裡的函數）。規劃器認不出的形式用 MH（Gibbs）與數值牛頓（ECM）。
- **更新方式**：`set_step()`、`add_step()`。
- **過程中的觀察與控制**：`cond_callback()`。
- **新的分配**：還不行。分配表在 jaba.ir（`dsl_dists`）與 jaba（`dist_table`）裡，要改套件才能加。

## 規劃器怎麼決定

每個要估的變數是一個區塊。區塊要同時符合下面三個條件，才用精確的常態抽樣（`normal`）。

1. 先驗是常態，可以截斷。
2. 每個讀到它的宣告都是 logit、probit 或常態概似。
3. 它在線性預測式裡是一次式，而且不出現在尺度參數裡。

第 3 點用數值檢查。規劃器把區塊設成 0、1 和亂數，在其他變數的兩組亂數狀態下各算一次線性預測式。只有在每次都等於 `c0 + c1 * x`（誤差小於 1e-8）時，才算通過。所以 2PL 的 a、b、theta 都會被判成常態，`theta / s` 裡的 s 則不會。

精確度區塊用精確的 Gamma 抽樣（`gamma`）。條件是先驗是沒有截斷的 `gamma(alpha, beta)`，而且每個讀到它的宣告都是常態（或對數常態）概似，平均不含這個區塊，精確度 `1 / sd^2` 等於 `c * x`（c 不含這個區塊）。例如 `y ~ normal(mu, 1 / sqrt(tau))`，或階層的 `beta ~ normal(0, 1 / sqrt(phi))`。這一點也用數值檢查。條件分配是 Gamma(alpha + n / 2, beta + Σ c r² / 2)，r 是反應減平均。變異數區塊用精確的逆 Gamma 抽樣（`invgamma`）。條件相同，只是先驗是 `inv_gamma(alpha, beta)`（Stan 的參數化，beta 是尺度），而且 `sd^2 = c * x`，例如 `y ~ normal(mu, sqrt(s2))`。條件分配是 InvGamma(alpha + n / 2, beta + Σ r² / (2 c))。`inv_gamma()` 要 jaba.ir 0.4.1 以上（feat/inv-gamma 分支），舊版跑不到這部分的測試。直接把 sd 當參數（`sigma ~ half_normal(1)`、`normal(mu, sigma)`）不是共軛，仍走 MH。

不符合的區塊用隨機漫步 MH（`mh`）。每個元素各自提議，在先驗支撐的 log 或 logit 尺度上走，並加上 Jacobian。burn-in 期間每 50 次掃描調一次步長，目標接受率是 0.44。

三種擴充方式對應到同一個公式。對每個區塊元素，它的精確度和線性項由子宣告逐列加總：

| 子宣告 | 擴充變數 | 精確度加上 | 線性項加上 |
|---|---|---|---|
| logit（Pólya–Gamma） | ω ~ PG(n, η) | ω c1² | c1 (y − n/2 − ω c0) |
| probit（Albert–Chib） | z ~ N(η, 1) 截斷 | c1² | c1 (z − c0) |
| 常態或對數常態 | 不用 | c1² / s² | c1 (y − c0) / s² |

這裡 η = c0 + c1 x，x 是這一列讀到的區塊元素。

### 離散類別區塊（LCA、GMM、二元屬性）

類別變數（`categorical(w)` 或 `bernoulli(p)` 先驗）規劃成 `discrete`。抽法是列舉：把每個元素設成每一個可能值，算先驗加上所有子宣告的對數概似，照比例抽。這是精確的條件分配，子宣告是什麼分配都可以。

類別變數常出現在別的參數的索引裡，例如 `p[item, cls[person]]`、`mu[z]`。這時一列讀到 p 的哪個元素要看目前的類別，規劃器會把這種子宣告標成動態，每次更新前用目前的類別重算對應。所以 `mu` 仍然判成常態區塊，`s2` 仍然判成逆 Gamma 區塊。

另外兩種共軛區塊：

- `dirichlet`：`w ~ dirichlet(alpha)`，而且每個讀到 w 的宣告都是 `categorical(w)`。條件分配是 Dirichlet(alpha + 各類人數)。
- `beta`：`p ~ beta(a, b)` 沒有截斷，而且每個讀到它的宣告都是 `bernoulli(p = p[...])` 或 `binomial`，機率就是這個元素本身（用數值檢查）。條件分配是 Beta(a + 答對數, b + 答錯數)。像 `0.2 + 0.6 * g` 這種不是元素本身的寫法走 MH。

測過的模型：

```r
# LCA
w ~ dirichlet(rep(1, K))
p ~ beta(1, 1, dim = c(J, K))
cls ~ categorical(w, dim = N) |> enumerate()
y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)

# 高斯混合
w ~ dirichlet(rep(2, K))
mu ~ normal(0, 5, dim = K)
s2 ~ inv_gamma(3, 2)
z ~ categorical(w, dim = N) |> enumerate()
x ~ normal(mu[z], sqrt(s2), observed = TRUE)

# 二元屬性（DINA 的骨架，猜測與失誤固定）
pa ~ beta(2, 2, dim = J)
al ~ bernoulli(pa, dim = c(N, J)) |> enumerate()
y ~ bernoulli(p = 0.2 + 0.6 * al[person, item], observed = TRUE)
```

### 多變量常態區塊（CFA、多維 theta）

`multi_normal()` 的變數規劃成 `mvnormal`，每一列（每個人）是一個 D 維向量。讀到它的宣告可以是 logit、probit 或常態，每一列只能讀同一個人的元素，而且線性預測式在這個人的向量上是仿射：η = c0 + c′x_i。c 可以有好幾個非零元素，所以交叉負荷和多維 IRT（a1 θ1 + a2 θ2）都可以。c0 和 c 用數值求（把向量設成 0，再逐維設成 1），再用亂數檢查。每個人的條件分配是多變量常態，Q_i = P0 + Σ h c c′，b_i = P0 m + Σ c t，h、t 和常態區塊的表一樣。

共變數矩陣有兩種共軛區塊：

- `invwishart`：`Phi ~ inv_wishart(nu, Sigma)`，而且每個讀到它的宣告都是 `multi_normal(..., cov = Phi)`，平均不含 Phi。條件分配是 IW(nu + n, Sigma + Σ (x − m)(x − m)′)。
- `wishart`：`P ~ wishart(nu, Sigma)` 加上 `multi_normal(..., prec = P)`。條件分配是 W(nu + n, (Sigma⁻¹ + Σ (x − m)(x − m)′)⁻¹)。

測過的 CFA：

```r
lam ~ normal(1, 1, dim = J)
nu ~ normal(0, 5, dim = J)
psi ~ inv_gamma(2, 1, dim = J)
Phi ~ inv_wishart(nu = 4, Sigma = I2)
eta ~ multi_normal(zero, cov = Phi, dim = N)
y ~ normal(nu[item] + lam[item] * eta[person, fac[item]], sqrt(psi[item]), observed = TRUE)
```

規劃結果：lam、nu 是 normal，psi 是 invgamma，Phi 是 invwishart，eta 是 mvnormal。

### 成長曲線與 SEM

成長曲線的個人截距與斜率寫成 `b ~ multi_normal(mu, cov = Phi, dim = N)`，`mu` 要估。`mu` 是常態先驗，子宣告是這個 `multi_normal()`，平均在 `mu` 上是仿射（數值檢查），所以 `mu` 的條件分配是聯合常態：Q = 先驗精確度 + Σ C_i′ P_i C_i，b = Σ C_i′ P_i (b_i − c0_i)。區塊的元素彼此相關，所以整塊一起抽（Cholesky）。`mu` 出現在共變數裡或先驗有截斷時，規劃器會停下來說明。

```r
mu ~ normal(0, 10, dim = 2)
Phi ~ inv_wishart(nu = 4, Sigma = I2)
psi ~ inv_gamma(2, 1)
b ~ multi_normal(mu, cov = Phi, dim = N)
y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi), observed = TRUE)
```

潛在迴歸（SEM 的結構部分）用一維常態寫，不需要新區塊：`eta1 ~ normal(0, sqrt(v1), dim = N)`、`eta2 ~ normal(beta * eta1, sqrt(v2), dim = N)`。beta 是常態區塊（子宣告是 eta2），eta1 是常態區塊（子宣告是 eta2 與測量模型），v1、v2 是逆 Gamma。

ECM：成長曲線標 `|> quadrature()` 後，`mu` 的 CM 步用每個人的事後平均 E[b_i]（平均在 b 上是線性的，所以這是精確的），Phi 用節點權重下的二階動差，加上適應式積分。

SEM 的 eta1、eta2 都標 `|> quadrature()` 時，ECM 把它們一起積：每個人一個二維格點，節點的先驗權重是 eta1 與 eta2 | eta1 兩個先驗宣告的對數密度總和（隨 beta、v1、v2 變動）。每一列讀到的積分變數要是同一個人。適應式格點用通用的數值牛頓法找每個人的條件眾數與 Hessian（所有人一起向量化求值），不需要共軛式。一維 `quadrature()` 的先驗平均或標準差要估時（例如 `theta ~ normal(0, sigma)`）也走這條路。

## 一次掃描的順序

先抽所有離散區塊，再抽 Dirichlet 與 Beta 區塊。接著跑所有 MH 區塊（目標是把擴充變數積分掉的精確條件分配），再抽所有擴充變數，接著抽所有常態與多變量常態區塊，最後抽所有 Gamma、逆 Gamma、Wishart 與逆 Wishart 區塊。這兩種區塊的子宣告都是常態概似，不用擴充變數。擴充變數是在 MH 之後才抽，而且沒有進入 MH 的接受率。所以 MH 加上擴充變數這兩步，合起來是對（區塊，擴充變數）的一個合法核，整個掃描保持事後分配不變。

## ECM

模型裡用 `|> quadrature()` 標一個變數時，ECM 用 Gauss–Hermite 積分把它積掉（Bock 與 Aitkin，1981）。`multi_normal()` 的變數標 `|> quadrature()` 時用乘積格點（每維預設 9 點，三維以上 5 點），節點是 m + A z，A A′ 是先驗共變數。因素共變數 Phi 要估時，節點的先驗權重改成目前 Phi 下的多變量常態密度，Phi 的 CM 步就是節點權重下的二階動差（McLachlan 與 Krishnan 2008 第 5.11 節的 E(a a′ | w)），ECM 仍然單調。這時預設用適應式積分（`adaptive`）：每個人的格點放在條件眾數上，寬度取那裡的曲率，參數不再變動就停。用 `|> enumerate()` 標一個類別變數時，節點就是它的每個可能值，節點的先驗權重是它的先驗（例如 w），每次 E 步重算。兩種情況下，其他區塊求邊際最大概似（`prior = "ml"`）或邊際事後眾數（`prior = "map"`）。沒有標積分變數時，所有區塊一起求事後眾數。

每一輪先算一次節點權重，再依計畫順序更新各區塊。

- 常態區塊：logit 子宣告用目前值的 PG 平均 E[ω] = n tanh(η/2)/(2η) 做二次下界，這個下界在目前值和 logistic 對數概似相切，所以這一步是 MM。probit 用 Albert–Chib 的潛在平均，這一步是 EM。常態子宣告是精確的二次式。解出來後夾在截斷界內。
- Gamma 區塊：期望目標在 x 上是 (shape − 1) log x − rate x，直接取眾數 (shape − 1) / rate（`ml` 是 shape / rate）。逆 Gamma 區塊取 rate / (shape + 1)（`ml` 是 rate / shape）。積分變數的子宣告，殘差平方用節點權重取期望，所以這一步是精確的 EM。
- Dirichlet 區塊：期望人數加上 alpha − 1（`ml` 不加）後正規化，是精確的 M 步。
- Beta 區塊：取 (a − 1 + 期望答對數) / (a + b − 2 + 期望總數)（`ml` 是期望答對率）。
- 多變量常態區塊（沒有積分時）：同常態區塊的二次下界，每個人解 Q x = b。
- 逆 Wishart 區塊取 (Sigma + S) / (nu + n + p + 1)（`ml` 是 S / n）。Wishart 區塊取 (nu + n − p − 1) 乘上後驗尺度。
- MH 區塊：逐元素做幾步牛頓法，只接受讓期望目標上升的步。

每一步都讓期望目標上升，所以邊際目標不會下降。`cond_check_ecm()` 會檢查這件事。

預設用 SQUAREM 加速（Varadhan 與 Roland，2008，`accelerate = TRUE`）。把一輪 ECM 看成映射 F，從 x 先走兩步 F(x)、F(F(x))，再沿著兩步的差外插。外插在每個區塊先驗支撐的無界尺度（log 或 logit，Dirichlet 用 log(w_k / w_K)，共變數矩陣用 Cholesky 的對數對角）上做，所以不會跑出支撐。外插後再走一步的目標函數不低於兩步普通 ECM 才採用，否則保留普通的兩步，所以目標函數的軌跡仍然不會下降。SQUAREM 只用迭代的差，不需要微分。`accelerate = FALSE` 回到普通的 ECM。

預設也會把後驗相同的人合併（`collapse = TRUE`，R/collapse.R）。條件是只有一個一維的積分變數、一人一個單位。先驗可以隨人而變（多群組、潛在迴歸）。

- 斜率已知，或所有題目共用一個斜率（Rasch、PCM）：總分是充分統計量。題目、先驗、總分都相同的人是一類，不管答對哪幾題。題目層的列也合併成「類 × 題 × 反應」加上次數。
- 其他模型（2PL、GPCM、GRM、NRM）：只合併資料完全相同的人（mirt、TAM 的作法）。

E 步與目標函數每一類算一次，乘上人數。結果和不合併相同（到捨入誤差）。`eap`、`psd` 與節點權重展開回每個人，`fit$n_patterns` 是類的個數。不在範圍內的模型（多維積分、列舉、bifactor、沒有可以合併的人）照原本的路徑跑。2PL（N = 5000，J = 5）只有 32 個組型，一次擬合從 0.55 秒降到 0.05 秒。11 波的多群組 PCM（117 萬列、72,615 次訪視）合併成 607 類，從 163 秒降到 6 秒。

## 通用檢查

這些檢查只讀 IR，任何規劃得出來的模型都能直接跑。

| 函數 | 檢查什麼 |
|---|---|
| `cond_check_conditionals()` | 常態、多變量常態、Gamma、逆 Gamma、Beta、Dirichlet、Wishart 與逆 Wishart 區塊的 log q(x) 減掉從宣告直接算的（擴充）全條件，在亂數點上是不是常數 |
| `cond_geweke()` | 前向模擬（從 IR 自動產生）和逐次條件鏈的動差是否一致 |
| `cond_check_ecm()` | 目標函數單調、梯度接近 0、optim 從解出發爬不上去 |

## 已經驗證的結果

以下數字都是在雲端 R 4.6.2 上跑出來的。

- 2PL（N = 200，J = 8）：三個區塊都規劃成常態，1500 次掃描 3.1 秒。
- probit 加對數常態先驗：a 自動改用 MH，接受率 0.43。
- 2PL 邊際 ML，加 SQUAREM（本機 R 4.5.3，`sim_2pl(N = 500, J = 10, seed = 1)`，41 個節點，tol = 1e-8）：普通 ECM 181 輪、9.9 秒。SQUAREM 25 輪、49 步 ECM、3.0 秒，18 次外插被採用。兩者的目標函數差 9e-8，SQUAREM 的梯度最大 1.6e-4（普通 ECM 1.3e-3）。
- 2PL 邊際 ML（雲端，N = 500，J = 10，41 個節點，沒有 SQUAREM）：250 輪收斂，42 秒。目標函數每輪變化的最小值是 9.8e-10（沒有下降），梯度最大 7.0e-4。optim 從 ECM 解出發只多爬了 1.2e-8，參數最多差 4.8e-5。

- LCA（`sim_lca()`，N = 200，J = 6，K = 2，ML）：SQUAREM 9 輪、17 步收斂，和手寫 EM 一致。梯度最大 9.7e-8，optim 多爬 1.1e-13。高斯混合（N = 300）的 ML 和手寫 EM 到小數第 7 位都一樣。Geweke 最大 |z|：LCA 2.11、高斯混合 2.28、二元屬性 1.60。

- 兩因素 CFA（`sim_cfa()`，N = 300，J = 6，因素相關 0.5）：Gibbs 600 次掃描 3.4 秒，標準化負荷 0.75 到 1.30（真值 0.8 到 1.2），因素相關 0.44。二維 2PL 的乘積格點 ECM（81 個節點）8.3 秒收斂，optim 多爬 9.4e-9。標記題固定的 CFA 加適應式積分（每維 5 點）4.4 秒收斂，邊際 log-likelihood −2398.621，和 lavaan 一致，負荷、殘差變異與 Phi 對到小數第三位。成長曲線 ECM 與 lavaan `growth()` 一致（−1013.090）。SEM 聯合積分 3.7 秒，與 lavaan `sem()` 一致（−2270.720，beta 0.549）。Rasch 加上要估的 sigma 與 `lme4::glmer(nAGQ = 21)` 一致（−1381.351）。Geweke 最大 |z|：CFA 2.99、Wishart 加 logit 2.10。

測試結果見 HANDOFF.md。

## v0.1 的限制

- 讀到區塊的列，每一列最多只能讀這個區塊的一個元素（類別變數造成的動態索引可以，只要給定類別後是一個元素）。多維 theta 同一列讀兩個維度時會停下來並說明原因。
- 不支援中間有決定性宣告（`eta <- ...`）。
- 一個變數只能由一個宣告定義。
- ECM 可以一起積同一組人的好幾個常態或多變量常態變數，但不能混用 `enumerate()` 與 `quadrature()`，也只能列舉一個離散變數。格點是乘積格點，維度高時節點數是每維點數的 D 次方。不積分時 ECM 找的是聯合事後眾數，CFA 的 Phi 會縮向 0（N = 100 時對角約 0.03），這是階層模型聯合眾數的退化，不是邊際 ML，所以估 Phi 要標 `quadrature()`。
- 適應式積分在階段之間換格點，目標函數換成另一個數值近似，所以只有每個階段之內保證單調。`enumerate()` 的變數要是類別或 Bernoulli。不積分的類別變數 ECM 會停下來。
- 混合模型的 ECM 要自己給不對稱的起始值（例如兩類的 p 一高一低），對稱的起始值會停在鞍點。Gibbs 有標籤交換的問題，目前沒有處理。
- 兩個類別變數同時列舉（例如 DINA 的屬性組合 2^A 類，或 LCA 加連續潛在變數）還沒有。
- 有序反應（`ordered_logistic`）、`lkj_corr()`（中間有決定性宣告）、`categorical(logit = ...)` 的潛在類別迴歸都還沒有。
- 多變量常態區塊每個人在 R 裡各做一次 Cholesky，N 大時慢（N = 300、D = 2 每次掃描約 6 毫秒）。之後可以搬到 C++。
- 成長曲線與 SEM 用的是集中參數化。先驗很模糊（例如 `mu ~ normal(0, 10)`）而人數很少時，平均與潛在變數一起移動，混合很慢。

- ML 不存在的資料（例如參數往邊界跑）SQUAREM 幫不上忙：外插大多被拒絕，每輪多花一步 ECM。

## 來源

抽樣器（Pólya–Gamma、截尾常態、反高斯等）原本從 birtRcpp 的 `src/rng.cpp` 搬來，演算法沒有改，現在放在 libjaba 的 `rng.hpp`。其中 Pólya–Gamma 抽樣器譯自 Julia 套件 PolyaGammaSamplers.jl（MIT），那個套件的寫法又跟著 BayesLogit，純 C++ 的 pnorm、qnorm 移植自 R 的 nmath，聲明在 libjaba 的 `inst/COPYRIGHTS`。`src/blocks.cpp` 照 birtRcpp 的 `blocks_r.cpp` 設計，改成逐元素的通用版本。

## 認知診斷模型（DINA、G-DINA、高階 DINA）

一個人的 K 個屬性 `alpha[person, 1:K]` 被同一列讀到時，規劃器把整列當成一個聯合離散區塊（`discrete_joint`）：

- Gibbs：每個人在 2^K 個剖面中一起抽。
- ECM：2^K 個剖面就是節點。和 `quadrature()` 的連續變數（高階 DINA 的 theta）混用時，兩者組成乘積格點。

另外有三件事讓 DINA 的寫法（jaba.ir golden g347）可以直接用：

- 確定性宣告（`mastery <- prod(alpha[person, ]^Q[item, ])`）會代入讀它的式子。
- 切片索引 `alpha[person, ]` 每一列取一整段，`prod()`、`sum()` 逐列計算。
- `prob = m * plogis(a) + (1 - m) * plogis(b)` 裡的 m 只由離散變數與資料構成時，改寫成 `plogis(m * a + (1 - m) * b)`。m 是 0 或 1 時兩者相等。編譯後會用數值檢查 m 真的只取 0 或 1，不是就停下。改寫後 a、b 是 Pólya–Gamma 共軛的常態區塊。

已驗證：DINA 與 G-DINA（logit）的 ML 與 GDINA 套件一致（屬性獨立），高階 DINA 與 GDINA 的 higher-order 2PL 一致（GDINA 需要嚴格收斂）。

## 效能與宣告層級的圖

- `cond_graph(cm)` 印出模型的宣告圖：每條宣告讀哪些變數（父）、哪些宣告讀它（子）。確定性宣告代入式子後仍留在圖上，標成 `determ (inlined)`。
- ECM 的 E 步與常態區塊的 CM 步一次算完所有積分節點：積分變數多一維節點，`v[a, b]` 改寫成 `v[a, b, .q]`。和逐節點迴圈的結果相同（測試比對到 1e-12），不支援的式子自動退回迴圈。
- 逐列化簡（`prod(alpha[person, ]^Q[item, ])`）以讀到的變數值為鍵快取，只在輸入相同時重用，不會給錯的值。
- ML 沒收斂時，`fit$drifting` 列出最後 20 次迭代裡步伐沒有等比縮小的元素。這通常是 ML 解落在邊界（例如某題的猜測機率趨近 0），改用 `prior = "map"` 加弱先驗就會正常收斂。

### C++ 核心與邊界 ML

- 一次求值所有節點後，固定形狀的算術用 C++（src/nodes.cpp）：logit 子宣告對常態區塊的 PG 期望貢獻（融合成一個迴圈，事後權重小於 1e-14 的節點跳過），以及 logit 概似。式子本身的求值仍在 R。
- 邊界 ML：某題的機率趨近 0 時，ML 在 logit 尺度上沒有有限的最大值，EM 只會以 1/k 的速度接近上確界。三種處理方式：
  - `prior = "map"`（預設）：弱先驗讓解回到內部，正常收斂。
  - `bounds = list(guess = c(-9.21, 9.21))`：ML 加範圍（GDINA 把機率夾在 [1e-4, 1 − 1e-4]）。每 25 次迭代偵測漂移，漂移的元素直接跳到範圍上，目標函數沒有下降才接受。`fit$at_bounds` 列出停在範圍上的元素。適用於單一座標走向邊界的情況（DINA 的 guess、slip）。G-DINA 的 logit 參數化裡，邊界是幾個係數一起走（b0 → −∞、b1 → +∞），單座標範圍幫不上，用 MAP。
  - `newton = TRUE`（預設）：ECME 式線搜尋。每 25 次迭代檢查漂移，在漂移元素的子空間對觀察資料目標函數取牛頓方向（數值梯度與 Hessian），再沿這個方向把步長一路加倍，直到目標函數不再上升。G-DINA 那種幾個係數一起走向邊界的情況也適用。`fit$toward_boundary` 列出被推向邊界的元素，它們的估計值是「很大」，不是有意義的數字。
  - `newton = FALSE` 時只回報：`fit$drifting` 列出還在穩定移動的元素。

### 多類別題目（PCM、GPCM、TPPCM、GRM、NRM）

jaba.ir 的 `partial_credit()`（給 `disc` 是 GPCM，`disc = a[item, ]` 是 TPPCM）、`ordered_logistic()`／`ordered_probit()`（GRM）、`categorical(logit = ...)`（NRM）都可以用。

- 一列讀到同一題的好幾個步驟（`d[item, ]`）時，區塊以「單位」更新：同一列讀到的元素合成一個單位（一題），Gibbs 每次只提議每個單位的第 h 個元素（MH），ECM 逐座標做一維牛頓。
- `|> fix(values)`：固定的元素不提議、不移動（NRM 第一類固定為 0）。`|> ordered(axis = )`：切點起始值不遞增時改成等差，違反遞增時目標為 −Inf，前向模擬時沿 axis 排序。`tie()` 還不支援。
- 被選到那一類的對數機率用 C++（.ordinal_loglik_nodes）。NRM 的 logit 對 θ 是仿射時，所有節點一次算。
- NRM 的斜率全為 0 是鞍點（θ 不影響任何反應），起始值要打破對稱。
- TPPCM 的步驟斜率請加 `lower = 0`。不加時斜率經過 0 會讓步驟發散。

### 個人分數（cond_scores）

ECM 估完題目參數後，`cond_scores(fit, method)` 給每個人的分數：`"wle"`（Warm 加權概似）、`"jeffreys"`（Jeffreys 先驗的 MAP，kits 稱為 WLE）、`"map"`（模型先驗的後驗眾數）、`"eap"`。目前限一個一維的 `quadrature()` 變數。兩者差 Σ p l′ l″ /(2I)：Rasch、PCM、GPCM、2PL logit、NRM 與 logit 的 GRM 這一項是 0，probit 不是。

### 條件最大概似與貝氏 CML（cond_model(..., cml = "theta")）

Rasch 家族（`partial_credit()` 不給 `disc`，或 `bernoulli(logit = theta[person] - ...)`）可以把能力以總分為條件消去。`cond_ecm(prior = "ml")` 是 CML（附資訊矩陣的標準誤），`"map"` 是條件概似乘上先驗的眾數，`cond_gibbs()` 從同一個後驗抽題目參數（逐元素 MH）。步驟參數由模型算出，所以 RSM、LLTM 也可以。用 `fix()` 固定一個題目參數。梯度與資訊矩陣由條件機率的公式算（`src/cml.cpp`），用牛頓法，有缺答時依作答型態分組。難度範圍極大時改用對數尺度與數值差分。

### C++ 核心（libjaba）與基準

抽樣器與分配核心放在 header-only 的 libjaba（`LinkingTo: libjaba`），jaba 的 src 只剩逐元素的迴圈與節點堆疊的核心。改用 libjaba 前後，同一個種子的抽樣與概似值逐位相同。

時間與記憶體基準：`bench/run.sh <library 路徑> <輸出 tsv>`，每個案例一個 Rscript，記錄秒數、R 堆積最大用量（gc 的 max used）與行程最大常駐記憶體（/usr/bin/time -l）。基準要用乾淨的編譯版：先刪掉 `src/*.o`，`devtools::load_all()` 留下的 -O0 物件檔會讓 `R CMD INSTALL` 慢一倍。

## 0.3.0 新增

下面的 `cond_code()`、`cond_messages()`、`cond_rules()` 現在放在 jaba.code 套件，用法相同。

- **寫出可以跑的程式**：`cond_code(cm, "gibbs")` 或 `cond_code(cm, "ecm")` 把一個模型的 Gibbs 抽樣器或 ECM 寫成純 R 的程式（含 Metropolis 區塊），可以讀、可以改、可以直接跑。`file =` 存成檔案。
- **訊息圖**：`cond_messages(cm)` 給出模型的訊息圖，Gibbs 與 ECM 的程式都從同一組訊息寫出來。圖可以改：`set_message()`、`add_message()`、`drop_message()` 改訊息，`change_node()`、`add_node()` 改節點。改過的圖交給 `cond_code(g)`、`cond_gibbs(g)`、`cond_ecm(g)`。
- **用規則定義演算法**：`cond_rules(g, "gibbs" | "em" | "ecm" | "marginal")` 把演算法寫成圖上每個節點一條規則（抽、取眾數、加總掉）。`set_rule()` 改一個節點的規則，`set_order()` 改順序，`cond_fit(r)` 執行。沒改過的圖配內建規則就交給引擎跑。
- **邊際抽樣的 Gibbs 重寫**：`cond_gibbs(collapse = TRUE)` 每輪從三種動作挑一種：整組的獨立提議（常態近似混 t 分配）、隨機漫步、格點上的資料擴充掃描。掃描讓鏈走得進漏斗形的尾巴（斜率接近 0 的題目的難度）。結果多了 `moves`、`accept_rw`、`accept_da`、`proposal`，可以給 `init`。`cond_check_grid()` 檢查格點夠不夠細。
  - 格點跟著參數走的模型（能力的標準差或共變異數要估、多個積分變數）：每算一次邊際概似就依那組參數重放格點。這類模型不做掃描，改用沿單一參數的切片抽樣補尾巴。每輪比不用 `collapse` 慢 10 到 30 倍。
  - 起點不在眾數時會自己處理：鞍點（NRM）沿往上彎的方向離開，鏡像的眾數取斜率為正的那邊；ECM 把參數放在界上時照樣抽。
  - 階層先驗套在參數區塊上（`b ~ normal(0, sg)`）、尺度被 ECM 送到 0 時會報錯，請改用 `collapse = FALSE`。
- **ECM 離開鞍點**：`cond_ecm(saddle = TRUE)`（預設）。對稱的起點（NRM 的斜率、高階 DINA 的高階斜率從 0 出發）會讓 ECM 停在鞍點卻回報收斂。現在停下來後檢查曲率，是鞍點就走出去再跑，`left_saddle` 記離開幾次。適應式格點、bifactor、參數在界上時不檢查。

## 0.2.0 新增

- **自訂分配**：`cond_distribution("gumbel", c("mu", "beta"), logd = function(x, mu, beta) ...)` 登記之後，模型裡可以寫 `y ~ gumbel(m[g], s, observed = TRUE)` 或 `b ~ gumbel(0, 1, dim = J)`。只收每列一個數、引數都是純量的分配。套件不知道它的形式，所以相關的參數在 Gibbs 用 MH，在 ECM 用數值牛頓法。需要 jaba.ir 的 feat/inv-gamma 分支。
- **邊際抽樣的 Gibbs**：`cond_gibbs(collapse = TRUE)`。能力用和 ECM 相同的格點消去，後驗相同的人合併成一類，參數直接從邊際後驗抽（collapsed Gibbs）。抽的是 `cond_ecm(prior = "map")` 求眾數的那個後驗。先跑 ECM，再算眾數的曲率，之後每次從常態近似一次提議全部參數（MH），只算一次邊際概似，成本看類數，不看人數。每個人的能力回傳事後平均與標準差（`eap`、`psd`）。需要一個 `quadrature()` 變數，參數區塊的元素要彼此獨立。預設關閉。
- **步驟、ctx 與回呼**：`cond_setup()`、`set_step()`、`add_step()`、`cond_fit()`、`cond_callback()`，仿 luz（見上面）。Gibbs 的一次掃描與 ECM 的一輪改成一串有名字的步驟，內建的抽樣與估計結果不變。
- **修正**：ECM 遇到某些節點上機率在數值上是 0 或 1 的式子（例如把互補 log-log 連結寫成 `1 - exp(-exp(eta))`），權重 0 乘上 −Inf 變成 NaN，CM 步不動卻回報收斂。現在這些節點不計入；期望值算不出來時會警告。
- **仿射快速路徑**：線性預測式對積分變數是仿射時，E 步與 CM 步在 C++ 裡展開節點（`R/affine.R`、`src/nodes.cpp`），多類別模型快 3 到 4 倍，二元與常態模型快 2 到 3 倍。
- **多緒**：`cond_threads(n)`。ECM 的核心用 RcppParallel，結果和執行緒數無關。`cond_gibbs(rng = "stream")` 讓 PG 與 probit 擴充變數平行抽，每 4096 列一條 xoshiro256++ 亂數流，種子由 `set.seed()` 決定。
- **概似與梯度一次算完**：PCM、GPCM、TPPCM、NRM 與 GRM（logit、probit）的 Newton 提議（Gibbs）與牛頓 CM 步（ECM），值、梯度、Hessian 走過資料一次就算好（`.score_by`、`.affine_score`），不用逐方向差分。二元與常態模型照舊。
- **多群組的多類別模型**：`theta ~ normal(mu[g], sqrt(s2[g])) |> quadrature()` 現在也能配 `partial_credit()`。適應式格點在事後分配移動太遠時會自動更換。沒給 `init` 時，`cond_ecm()` 用 `cond_start()` 從條件概似得到起始難度。
- **位置的參數擴展**：能力先驗的平均用 `fix()` 固定一個元素時（參照組），ML 先放開它收斂，再平移回來，概似不變。少了這一步，EM 沿整體平移的方向每步只走一點點。
- **多群組的 Gibbs 移動**：整體平移會帶著各群的平均走。和其他群連結弱的群，連同主要由它們作答的題目一起移動，方向在燒入期由作答資訊算出。
- **標準誤**：`cond_se(fit)`，ECM 的 ML 或 MAP 用觀察資訊（數值 Hessian）加 delta 法。`method = "xpd"` 是分數外積。不可識別的元素給 NA。Gibbs 用事後標準差，不需要這個。
- **貝氏 lasso**：`b ~ double_exponential(0, s)`（要 jaba.ir 0.4.2）。ECM 是軟門檻，Gibbs 是 Park 與 Casella 的尺度混合。
- **尖峰與厚板**：`gam ~ bernoulli(pi)` 與 `lam ~ normal(0, sqrt(gam * v1 + (1 - gam) * v0))` 是 SSVS。`gam` 加 `|> enumerate()` 是 EMVS，要從好的起始值（例如 ML）開始，不然會停在全部是尖峰的局部極大。
- **bifactor**：一般因素 `g ~ normal(0, 1, dim = N) |> quadrature()` 加特定因素 `s ~ normal(0, 1, dim = c(N, S)) |> quadrature()` 自動做維度縮減，每人的成本是 S Q^2。
- **Stroud 7**：`cond_ecm(n_nodes = "stroud7")` 給 3 到 6 維的 multi_normal，3 維 27 點。不做適應時偏粗，不是預設。
- **多維 GRM**：multi_normal 的非共軛子宣告（次序反應）在 Gibbs 改用逐單位 MH。
- **探索式 CDM**：二元、加法主效果的 SSVS 版（見 `tests/testthat/test-ecdm.R`）。
- **廣義 EM**：沒有封閉解的 CM 步（次序與名義題目的參數）預設只走一步牛頓（`cond_ecm(cm_steps = 1)`）。PCM、GPCM、GRM、TPPCM 快 7 到 13 倍，收斂到同一個解。
- **觀測資料檢查**：`cond_model()` 擋下超出定義域的觀測值（bernoulli 的 2、poisson 的負數或小數、NA）。截斷常數在兩尾不再下溢。
- **記憶體保護**：ECM 建格點前估計主要陣列大小，超過實體記憶體一半就報錯。`options(jaba.memory_limit_gb = )` 可改，`Inf` 關掉。
- **Gibbs 的 MH 提議**：`cond_gibbs(mh = "newton")`（預設）把共用單位的區塊（一題的 `a` 與 `cc`）合成一組，用燒入期學到的曲率一次提議整組。每 5 次掃描有一次改用隨機漫步。`mh = "rw"` 回到逐元素隨機漫步。
- **群移動**：`cond_gibbs(moves = TRUE)`（預設）自動找出讓概似不變的平移、縮放與剪切（`theta + d` 配切點 `+ a d`，`theta * k` 配 `a / k`，`zeta + d theta` 配 `rho - d`），沿著軌道用切片抽樣。`cond_check_mixing()` 用完整的對數聯合密度檢查這兩種步驟。GRM、PCM、GPCM、NRM、TPPCM 的 ESS／秒明顯提高（數字見 lab-log E43）。共軛的 2PL 只提高一點（每秒 55 → 64）。
- **式子的 C++ 求值**（`R/expr.R`、`src/expr.cpp`）：宣告的式子第一次用到時編譯，索引只算一次，之後求值、算概似、加總在一個多緒的 C++ 迴圈做完。每個式子先抽幾列和逐列求值比對，不一致就改走逐列求值。經過類別變數的索引與不認得的函數照舊走 R。Gibbs（N = 1000，J = 8，3000 次掃描，4 執行緒）：GRM 37.8 → 10.0 秒，TPPCM 48.7 → 13.0，NRM 222.8 → 10.4，2PL（J = 10）12.2 → 4.9。
- **亂數**：`cond_gibbs(rng = "stream")` 成為預設，PG 與 probit 擴充變數多緒抽，結果和執行緒數無關。`rng = "r"` 用 R 的亂數，單緒。
- **修正**：`X %*% b` 與 `inprod()` 以前把所有列加總成一個數，平均是錯的。
- **聯合 CM 步**：同一題的斜率與截距走一步聯合牛頓。NRM 的 ML 從 5.9 秒降到 1.1 秒（N = 1000，J = 8），和 TPPCM 同速。
- **非對稱 Laplace**：`asymmetric_laplace()` 的概似在 Gibbs 用常態混合（Kozumi 與 Kobayashi，2011），平均的區塊是共軛的。ECM 會警告：密度有折點，積分不準。
- **測過的 RT 與其他模型**（`tests/testthat/test-rt.R`）：聯合 RT-IRT（null、latreg、cross）、testlet、條件相依、右設限、MNLFA、rank-1 TPPCM、LNIRT。右設限寫成 `one ~ bernoulli(probit = (mu - lim) / s)`，rank-1 寫成 `disc = al[item] * g[1:L]`。
- **多變量常態抽樣**：`mvn_draw` 改用 libjaba 的 `rmvn_prec`，一次呼叫抽所有單位，抽樣和舊版相同，CFA 的 Gibbs 快 4.6 倍。

## 授權

jaba 是自由軟體，以 GNU General Public License 第 3 版或之後的版本（GPL (>= 3)）釋出，全文見 [LICENSE.md](LICENSE.md)。Copyright (C) 2026 Jie-Wen Tsai。

jaba 連結 libjaba（GPL (>= 3)）。libjaba 裡有改寫自 R 的 nmath、PolyaGammaSamplers.jl 與 BayesLogit 的部分，聲明在 libjaba 的 `inst/COPYRIGHTS`。jaba 另外呼叫 Rcpp、RcppArmadillo 與 RcppParallel，這些套件不包含在本套件內。
