# jaba 快速上手

jaba 讓你用 BUGS 語法（和 JAGS、R2jags 一樣）寫模式，然後估計。
它把潛在變數（每人的能力、每組的隨機效果、潛在類別）直接積分掉，不必跑 MCMC，所以通常比 JAGS 快很多，結果和 lm()、lmer()、mirt 相同。

`library(jaba)` 會一起載入 nimble，所以 `nimbleCode()` 可以直接用，不必另外 `library(nimble)`。

## 0. 五個名詞

| 名詞 | 意思 |
|---|---|
| 參數 | 要估計的未知數，例如迴歸係數、題目難度、變異數。每個只有一個值（或一組固定數量的值） |
| 潛在變數 | 每個人（或每一組）各有一個、沒有觀測到的量，例如 IRT 的能力 θ、多層次模式的隨機截距、潛在類別。人數越多，它就越多 |
| 積分掉 | 不去估計每個人的潛在變數，而是對它所有可能的值取平均，只留下參數。lmer() 和 mirt 也是這樣做 |
| ML（最大概似法） | 找出讓資料出現機率最大的參數值。`lm()`、`lmer(REML = FALSE)`、`mirt()` 都是 ML |
| 先驗 | 參數的分配，寫成 `b0 ~ dnorm(0, sd = 100)`。在 ML 之下只用到「範圍」（例如 sigma 是正的），數值本身不用；換成貝氏估計（第 4 節）才會用到。**可以不寫**，jaba 會補上預設的（見第 1 節最後） |

## 1. 第一個例子：迴歸

```r
library(jaba)

code <- nimbleCode({
  for (i in 1:N) {
    mpg[i] ~ dnorm(b0 + b1 * wt[i] + b2 * hp[i], sd = sigma)
  }
  b0 ~ dnorm(0, sd = 100)
  b1 ~ dnorm(0, sd = 100)
  b2 ~ dnorm(0, sd = 100)
  sigma ~ dunif(0, 100)
})

dat <- list(mpg = mtcars$mpg, wt = mtcars$wt, hp = mtcars$hp, N = nrow(mtcars))
fit <- jaba_ml(code, dat)
fit
summary(fit)
```

`fit` 印出來長這樣，先看第二行起的「每個未知數怎麼處理」：

```
jaba ML fit: -logLik 74.326169, convergence 0, max |gradient| 2.4e-05, 0.00 s
  parameters (estimated):            b0, b1, b2, sigma
  summary() for estimates and standard errors
```

`-logLik 74.326` 和 `logLik(lm(mpg ~ wt + hp, mtcars))` 的 −74.326 相同。估計成功要同時看兩件事：`convergence 0`（最佳化程式說它停下來了），以及 `max |gradient|` 很小（小於 0.001，表示真的停在最高點）。梯度大的時候 `fit` 會多印一行提醒。

三個規則：

1. **一個 list 放全部**：資料、共變數、人數 N 都放進同一個 list。jaba 自己分辨哪些是資料（出現在 `~` 左邊的）。因子（factor）會自動轉成 1, 2, 3, … 的整數代碼。
2. **不用給起始值**（inits）。jaba 從先驗挑一個合理的值。估計不收斂時，再自己給：`jaba_ml(code, dat, inits = list(b0 = 20))`。
3. **常態分配一律寫 `sd =`**：BUGS 的 `dnorm(0, 1)` 第二個數是**精準度**（1/變異數），不是標準差。寫 `dnorm(0, sd = 1)` 最不會弄錯。

### 先驗可以不寫

上面的 `b0 ~ dnorm(0, sd = 100)` 這幾行可以整段省略，jaba 會看參數出現在哪裡，補上預設的先驗，並印出來：

```r
code <- nimbleCode({
  for (i in 1:N) {
    mpg[i] ~ dnorm(b0 + b1 * wt[i] + b2 * hp[i], sd = sigma)
  }
})
fit <- jaba_ml(code, dat)
fit
```

```
  priors added (none written in the code; used only for their range under ML):
    b0 ~ dnorm(0, sd = 60.3)   # wide normal: 10 x scale 6.03
    ...
    sigma ~ dpc_sd(6.03, 0.01)   # PC prior: P(sigma > 6.03) = 0.01
```

| 參數出現在哪裡 | 補上的先驗 |
|---|---|
| 分配的 `sd =`（標準差） | PC prior（Simpson 等人 2017，INLA 推薦的）：標準差超過 U 的機率是 1% |
| `dnorm(0, tau)` 的第二個位置（精準度） | 同一個 PC prior，換算到精準度 |
| 其他（係數、截距） | 很寬的常態 N(0, sd = 10 U) |
| `dbern()`、`dbin()` 的機率 | Uniform(0, 1) |
| `dcat()` 的類別比例 | Dirichlet(1, …, 1) |

U 是資料的尺度：反應變數是常態時，U 是它的標準差（這裡 mpg 的 SD 是 6.03）；logit、Poisson 這類模式，U 是 1。
ML 的結果不受影響（只用到「標準差是正的」這種範圍）。貝氏估計會用到它們；想用自己的先驗，就照 BUGS 寫出來，自己寫的一律優先。

## 2. 有潛在變數的模式

### 隨機截距和隨機斜率（對照 lmer）

`lmer(Reaction ~ Days + (1 | Subject) + (0 + Days | Subject), REML = FALSE)`：

```r
data(sleepstudy, package = "lme4")

code <- nimbleCode({
  for (i in 1:N) {
    rt[i] ~ dnorm(b0 + u0[subj[i]] + (b1 + u1[subj[i]]) * days[i], sd = sigma)
  }
  for (s in 1:S) {
    u0[s] ~ dnorm(0, sd = tau0)
    u1[s] ~ dnorm(0, sd = tau1)
  }
  b0 ~ dnorm(0, sd = 1000)
  b1 ~ dnorm(0, sd = 1000)
  sigma ~ dunif(0, 1000)
  tau0 ~ dunif(0, 1000)
  tau1 ~ dunif(0, 1000)
})

dat <- list(rt = sleepstudy$Reaction, days = sleepstudy$Days, subj = sleepstudy$Subject,
  N = nrow(sleepstudy), S = 18)
fit <- jaba_ml(code, dat)
fit
```

```
jaba ML fit: -logLik 876.001628, convergence 0, max |gradient| 1.3e-05, 0.32 s
  parameters (estimated):            b0, b1, sigma, tau0, tau1
  integrated out (quadrature, 10 pts): u0, u1
    (u0 is latent because its distribution depends on unknown tau0)
    (u1 is latent because its distribution depends on unknown tau1)
```

這裡不用告訴 jaba 誰是潛在變數：`u0[s] ~ dnorm(0, sd = tau0)` 的標準差 tau0 是未知數，所以 u0 一定是隨機效果，jaba 自動把它積分掉。結果和 lmer 相同（−876.002）。

### 類別自變數與 Poisson：對照 glmer

`glmer(TICKS ~ 0 + YEAR + (1 | BROOD), family = poisson)`。類別自變數（YEAR 有三個年份）最簡單的寫法是「每個類別一個截距」：`b[year[i]]`。因子直接放進 list，jaba 會轉成 1, 2, 3：

```r
data(grouseticks, package = "lme4")
brood <- droplevels(grouseticks$BROOD)

code <- nimbleCode({
  for (i in 1:N) {
    ticks[i] ~ dpois(exp(b[year[i]] + u[brood[i]]))
  }
  for (k in 1:3) {
    b[k] ~ dnorm(0, sd = 10)
  }
  for (g in 1:G) {
    u[g] ~ dnorm(0, sd = tau)
  }
  tau ~ dunif(0, 10)
})

dat <- list(ticks = grouseticks$TICKS, year = grouseticks$YEAR, brood = brood,
  N = nrow(grouseticks), G = nlevels(brood))
fit <- jaba_ml(code, dat)
```

要「截距＋差異」的寫法（和 `TICKS ~ YEAR` 一樣），把第一類固定成 0：`b[1] <- 0`，再寫 `for (k in 2:3) { b[k] ~ dnorm(0, sd = 10) }`，並加一個截距 `b0`。

和 glmer 比時注意：glmer 預設（`nAGQ = 1`）用 Laplace 近似，jaba 用每組 10 點的求積，比較精確，所以 logLik 可能差零點幾（這裡 jaba −1014.89，glmer −1015.29）。jaba 的估計值和 `glmer(..., nAGQ = 10)` 相同（tau 都是 1.2754）；但 glmer 在 `nAGQ > 1` 時印的 logLik 少了一個常數（這裡是 −549.39），不能直接和 jaba 或 `nAGQ = 1` 比。

### IRT：Rasch 與 2PL

```r
y <- as.matrix(mirt::expand.table(mirt::LSAT7))   # 1000 人 × 5 題

# Rasch：鑑別度都是 1，估題目難度 b 和能力的標準差 s_theta
code <- nimbleCode({
  for (p in 1:P) {
    theta[p] ~ dnorm(0, sd = s_theta)
    for (j in 1:J) {
      y[p, j] ~ dbern(ilogit(theta[p] - b[j]))
    }
  }
  for (j in 1:J) {
    b[j] ~ dnorm(0, sd = 2)
  }
  s_theta ~ dunif(0, 10)
})
fit <- jaba_ml(code, list(y = y, P = nrow(y), J = ncol(y)))
```

s_theta 是未知數，所以 theta 自動被積分掉。

2PL 要估鑑別度 a，能力的標準差就必須固定成 1（否則 a 和 s_theta 分不開）。這時 `theta[p] ~ dnorm(0, sd = 1)` 的分配完全已知，jaba 看不出 theta 是潛在變數，**要用 `latent =` 告訴它**：

```r
code <- nimbleCode({
  for (p in 1:P) {
    theta[p] ~ dnorm(0, sd = 1)
    for (j in 1:J) {
      y[p, j] ~ dbern(ilogit(a[j] * (theta[p] - b[j])))
    }
  }
  for (j in 1:J) {
    a[j] ~ dlnorm(0, sdlog = 1)
    b[j] ~ dnorm(0, sd = 2)
  }
})
fit <- jaba_ml(code, list(y = y, P = nrow(y), J = ncol(y)), latent = "theta")
```

忘了寫的話，jaba 會警告：

```
Warning: jaba: `theta` has 1000 elements and will be estimated one by one as parameters.
If it is one value per person or group (a latent variable), add latent = "theta"
```

多個潛在變數用 `c()`：`latent = c("theta", "eta")`。

### 什麼時候要寫 `latent`

jaba 自動認得三種潛在變數：

1. 分配裡有其他未知數：`u[s] ~ dnorm(0, sd = tau)`。
2. 離散的：`z[i] ~ dcat(pi[1:K])`（潛在類別）。
3. 資料裡的缺失值（該變數有寫 `~`）。

只有「分配完全已知、每人一個」的情況（例如 2PL 的 `theta[p] ~ dnorm(0, sd = 1)`）要自己寫 `latent`。
不確定時，看 `fit` 印出來的清單：每人一個的量應該出現在 `integrated out` 或 `summed over classes` 那行，而不是 `parameters`。

### 潛在類別分析（LCA）

```r
code <- nimbleCode({
  for (i in 1:N) {
    z[i] ~ dcat(pi[1:2])
    for (j in 1:J) {
      y[i, j] ~ dbern(p[z[i], j])     # 第 z[i] 類在第 j 題答對的機率
    }
  }
  pi[1:2] ~ ddirch(alpha[1:2])        # 兩類的比例，加起來是 1
  for (k in 1:2) {
    for (j in 1:J) {
      p[k, j] ~ dunif(0, 1)
    }
  }
})
fit <- jaba_ml(code, list(y = y, N = nrow(y), J = ncol(y), alpha = c(1, 1)),
  inits = list(p = matrix(c(0.3, 0.7), 2, ncol(y))))
post_class(fit)   # 每人屬於各類的機率（1000 × 2）
```

z 是離散的，jaba 對兩類直接加總（不是近似）。
這裡給 `p` 起始值是為了讓兩類一開始就不一樣；如果兩類起始值完全相同，估計會停在「兩類一樣」的點。
類別的編號是任意的：第 1 類和第 2 類可能和你預期的相反，看 p 的估計值判斷哪類是「高分組」。

`summary(fit)` 裡的 `alr(pi[1])` 是類別比例換成無限制尺度後的值（log(pi[1] / pi[2])），估計時用的是它。要看比例本身，用 `jaba_values(fit)$pi`。

類別多、某類很小時，常有某題的機率估到 0 或 1。這時 `fit` 會提醒梯度不接近 0，`summary()` 會說哪些標準誤算不出來（NA）。這不一定是錯，但那些參數的標準誤不能用；類別數減少，或改用貝氏估計（第 4 節）通常就會消失。

## 3. 看結果

| 函數 | 做什麼 |
|---|---|
| `fit` | −logLik、是否收斂、每個未知數怎麼處理 |
| `summary(fit)` | 估計值（est）和標準誤（se）。正的參數（例如 a）在 log 尺度估計，`est_orig`、`se_orig` 是原尺度 |
| `jaba_values(fit)` | 所有參數在原尺度的值，照 BUGS 的形狀（向量、矩陣） |
| `logLik(fit)`、`AIC(fit)` | 模式比較 |
| `jaba_fit_indices(fit, n = 人數)` | AIC、BIC、樣本數調整 BIC |
| `post_class(fit)` | 潛在類別模式：每人屬於各類的機率 |
| `jaba_casewise(fit)$eap` | 每人潛在變數的估計（EAP）；`$post_sd` 是它的標準差 |

## 4. 貝氏估計

ML 給每個參數一個最佳值和標準誤。貝氏估計給每個參數一整個**後驗分配**：在看過資料之後，參數可能落在哪裡、可能性多大。這時先驗的**數值**會被用到，所以要寫你真的相信的先驗（例如 `sd = 100` 表示「幾乎沒有意見」）。

同一份程式，同樣的引數，把 `jaba_ml` 換成下面兩個之一：

| 函數 | 怎麼算後驗 | 什麼時候用 |
|---|---|---|
| `jaba_elgm(code, dat)` | 在後驗最高點附近放一些點直接算（求積），不抽樣 | 平常用這個：快，結果固定，每次都一樣 |
| `jaba_mcmc(code, dat)` | 抽樣：預設 4 條鏈的 random-walk Metropolis | 檢查 `jaba_elgm()` 的結果，或後驗很不對稱時 |

名稱裡的 ELGM 是這種方法的名字（extended latent Gaussian model，Stringer 等人 2023），輸出標題會寫 `ELGM, AGHQ (k = 3)`：AGHQ 是它放點的方式（適應性高斯–厄米特求積）。不用記，當成「快的貝氏」就好。

`jaba_mcmc()` 和 JAGS 不一樣：JAGS 連每個人的潛在變數都抽，jaba 只抽參數，潛在變數一樣是積分掉的，所以鏈短很多也夠。

也可以只用 `jaba()`，用 `method` 指定方法：`jaba(code, dat, method = "ml")`、`method = "bayes"`（就是 `jaba_elgm()`）、`method = "mcmc"`（就是 `jaba_mcmc()`）、`method = "stan"`（用 tmbstan 的 NUTS）。估計方法的設定接在後面，例如 `jaba(code, dat, method = "mcmc", iter = 20000)`。

```r
fit_b <- jaba_elgm(code_ri, dat_ri)
fit_b
```

```
jaba ELGM, AGHQ (k = 3)
  log evidence log p(y) -918.3841 (includes the priors)
   par   mean      sd    q025   q500   q975
    b0 251.38 10.1122 231.531 251.35 271.23
    b1  10.47  0.8055   8.882  10.47  12.05
 sigma  31.24  1.7380  27.957  31.18  34.77
   tau  39.87  7.2689  27.369  39.22  55.89
```

（`code_ri`、`dat_ri` 是 sleepstudy 只有隨機截距的版本。）

- `mean`、`sd`：後驗平均和後驗標準差，相當於 ML 的估計值和標準誤。
- `q025`、`q975`：95% 可信區間的兩端；`q500` 是中位數。
- `log evidence`：比較兩個貝氏模式用，越大越好。

**正值參數**（例如 2PL 的 a，先驗是 `dlnorm`、`dgamma` 這類）在 log 尺度估計，主表印成 `log(a[1])`。下面會多印一張原尺度的表：

```
  on the original scale (mean and SD of v itself, not exp of the log-scale mean):
  par   mean     sd   q025   q500  q975
 a[1] 0.9781 0.1505 0.6775 0.9681 1.359
```

要報 a 就用這張表。不要自己把 `log(a[1])` 的平均取 `exp()`：那不是 a 的後驗平均（兩者差一點，後驗越寬差越多）。

**參數很多時**（超過 6 個，例如 5 題的 2PL 有 10 個），每一維放 3 個點會變成 3¹⁰ = 59,049 點，太慢。jaba 會自動改用稀疏格點（只要兩三百點），並印出一行說明；這時區間是從抽樣補上的。

**MCMC 的收斂**：`jaba_mcmc()` 的輸出多兩欄：

- `ess`（有效樣本數）：4 條鏈合起來，至少 400。
- `rhat`：4 條鏈是否一致，要小於 1.01。

不夠時輸出會提醒，加大 `iter`：`jaba_mcmc(code, dat, iter = 20000)`。要畫軌跡圖：`plot(fit$draws[fit$chain == 1, 1], type = "l")`。

### 同一個模式用好幾種方法估計

每次呼叫 `jaba_ml(code, dat)` 都會重新建模（大模式要幾秒）。要用同一個模式比較好幾種方法時，先用 `jaba()` 建一次：

```r
mod <- jaba(code, dat, latent = "theta")   # 只建模，不估計
mod                                         # 看每個未知數怎麼處理
fit_ml <- jaba_ml(mod)
fit_b <- jaba_elgm(mod)                     # 會說明它加上先驗重建了一次
```

`jaba()` 的引數和 `jaba_ml()` 完全一樣，差別只在**不估計**：印出來最後一行會寫 `not fitted yet`。
ML 和貝氏的目標函數不同（貝氏要加上先驗），所以 `jaba_elgm(mod)` 會用同樣的設定再建一次（印出 `rebuilding the model with bayes = TRUE`）。

## 5. 自己指定積分方法（進階，可以跳過）

jaba 對連續的潛在變數：每人（每組）只有 1–2 維、彼此獨立時，用適應性求積（每維 10 點）；交叉設計或每人很多維時，用 Laplace 近似。離散的直接加總。
要自己指定：`latent = list(random = "u", sr = "theta")`（`sr` 是求積、`random` 是 Laplace、`marginalize` 是離散加總）。
