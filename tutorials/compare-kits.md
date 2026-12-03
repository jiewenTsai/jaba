# jaba vs kits: the partial credit model by CML and by marginal ML


**kits** calibrates the KIT developmental scales with the partial credit
model (PCM) by conditional maximum likelihood (CML). CML conditions on
the raw scores, so it needs no assumption about the distribution of
ability. A conditional likelihood is not a BUGS density, so **jaba**
cannot reproduce CML. It fits the same PCM by marginal maximum
likelihood (MML) with a normal ability distribution. This tutorial shows
how close the two are, and what jaba adds: several cohorts with their
own ability distributions in one model.

## Model and data

Item $i$ has steps $l = 1, \dots, m_i$ with step parameters
$\beta_{il}$:

$$P(X_i = k \mid \theta) \propto \exp\Big(k\theta - \sum_{l \le k} \beta_{il}\Big), \qquad k = 0, \dots, m_i.$$

The data are simulated with kits: 500 children, 5 items, 7 steps in all.

``` r
library(jaba)
library(kits)
set.seed(1)
betas <- list(i1 = -2, i2 = -1, i3 = c(-0.5, 0.5), i4 = 0, i5 = c(0.5, 1.5), i6 = 2, i7 = 3)
young <- kits_sim(rnorm(500, 0), betas[1:5], prefix = "y")
dim(young)
```

    [1] 500   5

``` r
timed <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  value <- force(expr)
  list(value = value, sec = proc.time()[["elapsed"]] - t0)
}
```

## kits (CML)

``` r
fit_kits <- timed(kits_item(young, scale = "young"))
beta_kits <- coef(fit_kits$value)
beta_kits
```

      item_id item_score  beta beta_se   thr thr_se
    1      i1          1 -2.04    0.13 -2.04   0.13
    2      i2          1 -0.78    0.10 -0.78   0.10
    3      i3          1 -0.50    0.12 -0.74   0.09
    4      i3          2  0.57    0.12  0.81   0.09
    5      i4          1  0.31    0.09  0.31   0.09
    6      i5          1  0.75    0.11  0.48   0.08
    7      i5          2  1.70    0.17  1.96   0.13

## jaba (MML)

Items have different numbers of steps. The BUGS model below pads every
item to the largest number of categories `K` and gives the padded
categories a log-probability near $-100$ (`pen`), so they never occur.
`sid[i, l]` says which element of the step vector `beta` is step $l$ of
item $i$; `valid[i, l]` is 1 for a real step and 0 for padding.

``` r
code <- nimbleCode({
  for (p in 1:P) {
    z[p] ~ dnorm(0, sd = 1)
    theta[p] <- sigma * z[p]
    for (i in 1:J) {
      eta[p, i, 1] <- 0
      for (k in 2:K) {
        eta[p, i, k] <- eta[p, i, k - 1] + valid[i, k - 1] * (theta[p] - beta[sid[i, k - 1]]) + pen[i, k - 1]
      }
      for (k in 1:K) {
        e[p, i, k] <- exp(eta[p, i, k])
        prob[p, i, k] <- e[p, i, k] / sum(e[p, i, 1:K])
      }
      y[p, i] ~ dcat(prob[p, i, 1:K])
    }
  }
  for (s in 1:S) {
    beta[s] ~ dnorm(0, sd = 3)
  }
  sigma ~ dunif(0, 10)
})
```

The layers:

- `beta` and the ability SD `sigma` are outer parameters (`fixed`);
  `sigma` on the log scale.
- Ability is written non-centered, $\theta_p = \sigma z_p$, and `z` is
  integrated over a grid (`sr`). The grid stays on the standard normal
  scale whatever $\sigma$ is.
- The ability mean is 0, which identifies the location. CML instead
  identifies it through the step parameters, so the comparison centers
  both sets of $\beta$.

``` r
n_steps <- lengths(betas[1:5])
K <- max(n_steps) + 1
valid <- t(sapply(n_steps, \(m) as.numeric(seq_len(K - 1) <= m)))
first <- cumsum(c(0, n_steps[-length(n_steps)]))
sid <- t(sapply(seq_along(n_steps), \(i) first[i] + pmin(seq_len(K - 1), n_steps[i])))
pen <- (1 - valid) * -100
y <- unclass(young) + 1
build <- timed(jaba(code,
  constants = list(P = nrow(y), J = ncol(y), K = K, S = sum(n_steps), valid = valid, sid = sid, pen = pen),
  data = list(y = y),
  inits = list(beta = rep(0, sum(n_steps)), sigma = 1),
  fixed = c("beta", "sigma"),
  log_par = "sigma",
  sr = "z"))
fit <- timed(jaba_ml(build$value))
se <- timed(summary(fit$value))
se$value
```

             par          est         se par_orig   est_orig    se_orig
    1    beta[1] -2.277488614 0.15528582  beta[1] -2.2774886 0.15528582
    2    beta[2] -0.987927272 0.11684766  beta[2] -0.9879273 0.11684766
    3    beta[3] -0.683145905 0.13439079  beta[3] -0.6831459 0.13439079
    4    beta[4]  0.363566788 0.12568755  beta[4]  0.3635668 0.12568755
    5    beta[5]  0.104564618 0.10849879  beta[5]  0.1045646 0.10849879
    6    beta[6]  0.561325761 0.11793237  beta[6]  0.5613258 0.11793237
    7    beta[7]  1.434369410 0.17437905  beta[7]  1.4343694 0.17437905
    8 log(sigma)  0.005500404 0.07595091    sigma  1.0055156 0.07636982

## Comparison

``` r
beta_jaba <- se$value$est_orig[startsWith(se$value$par_orig, "beta")]
se_jaba <- se$value$se_orig[startsWith(se$value$par_orig, "beta")]
centered <- data.frame(
  step = beta_kits$item_id,
  score = beta_kits$item_score,
  true = unlist(betas[1:5]) - mean(unlist(betas[1:5])),
  kits_cml = beta_kits$beta - mean(beta_kits$beta),
  jaba_mml = beta_jaba - mean(beta_jaba),
  se_kits = beta_kits$beta_se,
  se_jaba = se_jaba
)
knitr::kable(centered, digits = 3, row.names = FALSE)
```

| step | score |   true | kits_cml | jaba_mml | se_kits | se_jaba |
|:-----|------:|-------:|---------:|---------:|--------:|--------:|
| i1   |     1 | -1.857 |   -2.040 |   -2.065 |   0.134 |   0.155 |
| i2   |     1 | -0.857 |   -0.780 |   -0.776 |   0.100 |   0.117 |
| i3   |     1 | -0.357 |   -0.498 |   -0.471 |   0.122 |   0.134 |
| i3   |     2 |  0.643 |    0.570 |    0.576 |   0.116 |   0.126 |
| i4   |     1 |  0.143 |    0.306 |    0.317 |   0.094 |   0.108 |
| i5   |     1 |  0.643 |    0.746 |    0.773 |   0.111 |   0.118 |
| i5   |     2 |  1.643 |    1.696 |    1.646 |   0.168 |   0.174 |

``` r
c(max_abs_diff = max(abs(centered$kits_cml - centered$jaba_mml)))
```

    max_abs_diff 
      0.04972157 

Time in seconds:

``` r
timing <- data.frame(
  step = c("build", "estimate", "standard errors", "total"),
  kits_cml = c(NA, fit_kits$sec, NA, fit_kits$sec),
  jaba_mml = c(build$sec, fit$sec, se$sec, build$sec + fit$sec + se$sec)
)
knitr::kable(timing, digits = 2)
```

| step            | kits_cml | jaba_mml |
|:----------------|---------:|---------:|
| build           |       NA |     2.22 |
| estimate        |     0.16 |     0.14 |
| standard errors |       NA |     0.21 |
| total           |     0.16 |     2.56 |

`kits_item()` also computes item fit and diagnostics in that time.

## Two cohorts in one jaba model

kits calibrates each cohort separately and then links the scales through
common items. With MML, jaba can fit both cohorts at once: the young
cohort answers items 1 to 5, the old cohort items 3 to 7, each cohort
has its own ability SD, and the old cohort has its own mean `mu2` (the
young mean is 0). Items a cohort did not take are `NA` and are skipped.

``` r
old <- kits_sim(rnorm(500, 2), betas[3:7], prefix = "o")
all_items <- names(betas)
stack <- matrix(NA_integer_, 1000, 7, dimnames = list(NULL, all_items))
stack[1:500, colnames(young)] <- unclass(young)
stack[501:1000, colnames(old)] <- unclass(old)
group <- rep(1:2, each = 500)

code_2 <- nimbleCode({
  for (p in 1:P) {
    z[p] ~ dnorm(0, sd = 1)
    theta[p] <- mu2 * (group[p] - 1) + sigma[group[p]] * z[p]
    for (i in 1:J) {
      eta[p, i, 1] <- 0
      for (k in 2:K) {
        eta[p, i, k] <- eta[p, i, k - 1] + valid[i, k - 1] * (theta[p] - beta[sid[i, k - 1]]) + pen[i, k - 1]
      }
      for (k in 1:K) {
        e[p, i, k] <- exp(eta[p, i, k])
        prob[p, i, k] <- e[p, i, k] / sum(e[p, i, 1:K])
      }
      y[p, i] ~ dcat(prob[p, i, 1:K])
    }
  }
  for (s in 1:S) {
    beta[s] ~ dnorm(0, sd = 3)
  }
  mu2 ~ dnorm(0, sd = 5)
  for (g in 1:2) {
    sigma[g] ~ dunif(0, 10)
  }
})
n_steps_7 <- lengths(betas)
valid_7 <- t(sapply(n_steps_7, \(m) as.numeric(seq_len(K - 1) <= m)))
first_7 <- cumsum(c(0, n_steps_7[-length(n_steps_7)]))
sid_7 <- t(sapply(seq_along(n_steps_7), \(i) first_7[i] + pmin(seq_len(K - 1), n_steps_7[i])))
pen_7 <- (1 - valid_7) * -100
build_2 <- timed(jaba(code_2,
  constants = list(P = 1000, J = 7, K = K, S = sum(n_steps_7), valid = valid_7, sid = sid_7, pen = pen_7,
    group = group),
  data = list(y = stack + 1),
  inits = list(beta = rep(0, sum(n_steps_7)), mu2 = 0, sigma = c(1, 1)),
  fixed = c("beta", "mu2", "sigma"),
  log_par = "sigma",
  sr = "z"))
fit_2 <- timed(jaba_ml(build_2$value))
s_2 <- summary(fit_2$value)
s_2[s_2$par_orig %in% c("mu2", "sigma[1]", "sigma[2]"), c("par_orig", "est_orig", "se_orig")]
```

       par_orig  est_orig    se_orig
    10      mu2 1.8247144 0.10461097
    11 sigma[1] 1.0361241 0.07372828
    12 sigma[2] 0.9835416 0.07552789

``` r
c(build = build_2$sec, estimate = fit_2$sec)
```

       build estimate 
       4.517    0.235 

The old cohort was simulated with ability mean 2 and SD 1 on the young
cohort’s scale.

## What to take away

- **CML and MML are different estimators of the same PCM.** Here the
  centered step parameters differ by at most about 0.05, less than half
  an SE, because the simulated abilities are normal. The two programs’
  SEs are not the same quantity (conditional versus marginal
  information) and differ by up to 16%. With a skewed or mixed ability
  distribution, CML stays consistent and MML with a normal distribution
  does not. kits uses CML for that reason; jaba cannot do CML.
- **kits is faster** and gives item fit, WLE scores, linking errors and
  norms, which jaba does not.
- **What jaba adds** is the marginal model itself: cohort means and SDs,
  covariates on ability, or a non-normal ability distribution (for
  example a mixture through `marginalize`), all as BUGS lines, with
  every cohort in one likelihood.
