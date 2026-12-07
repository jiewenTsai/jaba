# jaba vs tppcm (TAM): the two-parameter partial credit model


This tutorial fits the two-parameter partial credit model (TPPCM; Yu,
1991) twice: with **tppcm**, which builds a design for
`TAM::tam.mml.3pl()`, and with **jaba**, from a BUGS model. It compares
the estimates, the standard errors and the time.

## Model and data

Item $i$ has categories $k = 0, \dots, K-1$. Every step $l$ has its own
slope $a_{il}$ and intercept $d_{il}$:

$$P(X_i = k \mid \theta) \propto \exp\Big(\sum_{l \le k} (a_{il}\theta + d_{il})\Big),
\qquad \theta \sim N(0, 1).$$

The data are the four mathematics self-concept items of
`CDM::data.Students` (2400 students, 4 categories, 229 missing
responses).

``` r
library(jaba)
library(tppcm)
data(data.Students, package = "CDM")
sc <- data.Students[, c("sc1", "sc2", "sc3", "sc4")]
dim(sc)
```

    [1] 2400    4

A small timing helper:

``` r
timed <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  value <- force(expr)
  list(value = value, sec = proc.time()[["elapsed"]] - t0)
}
```

## tppcm and TAM

TAM integrates $\theta$ over fixed nodes, 21 on $[-6, 6]$ by default.
The log-likelihood depends a little on the nodes, so the comparison uses
61 nodes as well.

``` r
tam_21 <- timed(TAM::tam.mml.3pl(sc, E = tppcm(sc), est.variance = FALSE, verbose = FALSE))
nodes_61 <- seq(-6, 6, length.out = 61)
tam_61 <- timed(TAM::tam.mml.3pl(sc, E = tppcm(sc), est.variance = FALSE, verbose = FALSE,
  control = list(nodes = nodes_61)))
c(logLik_21 = -tam_21$value$ic$deviance / 2, logLik_61 = -tam_61$value$ic$deviance / 2)
```

    logLik_21 logLik_61 
    -9419.699 -9419.605 

``` r
pars_tam <- irt_pars(tam_61$value, se = TRUE, fit = FALSE)
pars_tam$items
```

           disc1    disc2     disc3       diff1     diff2    diff3
    sc1 2.939531 3.807956 1.2420716 -0.57193347 0.7801965 2.803938
    sc2 2.258538 1.626055 0.6794084 -0.26412155 0.9861553 2.870399
    sc3 2.562861 2.273906 1.0316166 -0.05487263 0.9105261 1.799350
    sc4 2.053567 2.619345 1.1773837 -1.01603684 0.3618038 1.815602

## jaba

The BUGS model writes the cumulative sum over steps with a recursion,
and the category probabilities as a softmax. jaba computes the softmax
on the log scale and vectorizes the recursion level by level.

``` r
code <- quote({
  for (p in 1:P) {
    theta[p] ~ dnorm(0, sd = 1)
    for (i in 1:J) {
      eta[p, i, 1] <- 0
      for (k in 2:K) {
        eta[p, i, k] <- eta[p, i, k - 1] + a[i, k - 1] * theta[p] + d[i, k - 1]
      }
      for (k in 1:K) {
        e[p, i, k] <- exp(eta[p, i, k])
        prob[p, i, k] <- e[p, i, k] / sum(e[p, i, 1:K])
      }
      y[p, i] ~ dcat(prob[p, i, 1:K])
    }
  }
  for (i in 1:J) {
    for (l in 1:(K - 1)) {
      a[i, l] ~ dnorm(1, sd = 2)
      d[i, l] ~ dnorm(0, sd = 3)
    }
  }
})
```

Each unknown goes in a layer:

- `a` and `d` are outer parameters (`fixed`), estimated by maximum
  likelihood. Their priors are ignored under ML.
- `theta` is integrated out over a grid (`sr`, sequential reduction), 70
  midpoints on $[-7, 7]$. This is the same idea as TAM’s nodes, with a
  finer grid.
- Missing responses are skipped.

`dcat()` needs categories 1 to K, so the responses are shifted by 1.

``` r
y <- as.matrix(sc) + 1
build <- timed(jaba(code,
  constants = list(P = nrow(y), J = ncol(y), K = 4),
  data = list(y = y),
  inits = list(a = matrix(1, 4, 3), d = matrix(0, 4, 3)),
  fixed = c("a", "d"),
  sr = "theta"))
model <- build$value
fit <- timed(jaba_ml(model))
se <- timed(summary(fit$value))
c(logLik = -fit$value$nll)
```

       logLik 
    -9419.604 

## Comparison

TAM reports step difficulties $b_{il} = -d_{il} / a_{il}$. The SEs of
$b$ come from the delta method.

``` r
est <- se$value
a_jaba <- matrix(est$est[1:12], 4, 3)
d_jaba <- matrix(est$est[13:24], 4, 3)
b_jaba <- -d_jaba / a_jaba
a_tam <- as.matrix(pars_tam$items[, c("disc1", "disc2", "disc3")])
b_tam <- as.matrix(pars_tam$items[, c("diff1", "diff2", "diff3")])
se_a_jaba <- matrix(est$se[1:12], 4, 3)
se_a_tam <- as.matrix(pars_tam$se[, c("disc1", "disc2", "disc3")])
comparison <- data.frame(
  quantity = c("logLik", "max |a difference|", "max |b difference|", "max |SE(a) difference|"),
  value = c(
    sprintf("TAM 61 nodes %.3f, jaba %.3f", -tam_61$value$ic$deviance / 2, -fit$value$nll),
    signif(max(abs(a_jaba - a_tam)), 2),
    signif(max(abs(b_jaba - b_tam)), 2),
    signif(max(abs(se_a_jaba - se_a_tam)), 2)
  )
)
knitr::kable(comparison)
```

| quantity                 | value                                  |
|:-------------------------|:---------------------------------------|
| logLik                   | TAM 61 nodes -9419.605, jaba -9419.604 |
| max \|a difference\|     | 0.0059                                 |
| max \|b difference\|     | 0.0013                                 |
| max \|SE(a) difference\| | 0.0012                                 |

Time in seconds:

``` r
timing <- data.frame(
  step = c("build (parse, generate, tape)", "estimate", "standard errors", "total"),
  TAM_21_nodes = c(NA, tam_21$sec, NA, tam_21$sec),
  TAM_61_nodes = c(NA, tam_61$sec, NA, tam_61$sec),
  jaba = c(build$sec, fit$sec, se$sec, build$sec + fit$sec + se$sec)
)
knitr::kable(timing, digits = 2)
```

| step                          | TAM_21_nodes | TAM_61_nodes | jaba |
|:------------------------------|-------------:|-------------:|-----:|
| build (parse, generate, tape) |           NA |           NA | 2.07 |
| estimate                      |         0.32 |         0.74 | 1.40 |
| standard errors               |           NA |           NA | 1.12 |
| total                         |         0.32 |         0.74 | 4.59 |

``` r
model$timing
```

       parse generate     tape 
       0.710    0.412    0.361 

## What to take away

- **Same model, same answer.** jaba’s log-likelihood equals TAM’s with
  61 nodes to 1e-3. The slopes agree within 0.006, the difficulties
  within 0.0013 and the SEs of the slopes within 0.0012. TAM’s default
  21 nodes give a log-likelihood about 0.1 lower.
- **TAM is faster.** jaba's `jaba_ml()` takes about twice as long as TAM with 61 nodes,
  and building the model adds about 2 seconds: reading the BUGS code, generating the RTMB
  objective and taping it (about 53 nodes per person, 2400 persons). The standard errors use
  the exact AD Hessian, because the model has no Laplace layer.
- **jaba changes the model by changing BUGS lines.** The GPCM is
  `a[i, l] <- alpha[i]`; the Rank-1 product form is
  `a[i, l] <- alpha[i] * gam[l]` with `gam[1] <- 1`. The latter is not a
  linear design, so tppcm fits it with `xxirt_tppcm()`, not TAM. Score
  tests, M2 and differential step functioning are tppcm’s own work and
  have no jaba counterpart.
