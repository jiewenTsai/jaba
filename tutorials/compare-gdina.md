# jaba vs GDINA: DINA, higher-order DINA and LCDM


Cognitive diagnosis models (CDMs) give each examinee a profile of $K$
binary attributes
$\boldsymbol\alpha_i = (\alpha_{i1}, \dots, \alpha_{iK})$. The profile
is discrete, so it is not estimated: it is summed out exactly. **jaba**
does this with `marginalize`, in two ways:

- **profile form:** one class per examinee, `z[i] ~ dcat(pr[1:L])`, over
  the $L = 2^K$ profiles;
- **attribute form:** $K$ binary nodes per examinee,
  `alpha[i, k] ~ dbern(...)`, as in textbooks. jaba sums them jointly
  over the $2^K$ profiles.

This tutorial fits three models to the ECPE data (2922 examinees, 28
items, 3 attributes) with **GDINA** and with jaba, and compares the
log-likelihoods, the item parameters and the time.

``` r
library(jaba)
library(GDINA)
dat <- as.matrix(realdata_ECPE$dat)
q_mat <- as.matrix(realdata_ECPE$Q)
n_att <- ncol(q_mat)
att <- as.matrix(attributepattern(n_att))
n_prof <- nrow(att)
timed <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  value <- force(expr)
  list(value = value, sec = proc.time()[["elapsed"]] - t0)
}
```

## 1. DINA with a saturated attribute distribution (profile form)

Item $j$ is answered correctly with probability $1 - s_j$ by examinees
who have all the attributes it requires ($\eta_{lj} = 1$), and with
probability $g_j$ otherwise. GDINA by default leaves the $2^K$ profile
probabilities free.

``` r
fit_dina_g <- timed(GDINA(dat, q_mat, model = "DINA", verbose = 0))
```

In jaba, the profile probabilities are a softmax, the ideal responses
$\eta_{lj}$ are a constant matrix, and the guessing and slipping
parameters are on the logit scale.

``` r
ideal <- 1 * ((att %*% t(q_mat)) == matrix(rowSums(q_mat), n_prof, nrow(q_mat), byrow = TRUE))
code_dina <- nimbleCode({
  e[1] <- exp(0)
  for (l in 2:L) {
    e[l] <- exp(alpha[l - 1])
  }
  for (l in 1:L) {
    pr[l] <- e[l] / sum(e[1:L])
  }
  for (l in 1:(L - 1)) {
    alpha[l] ~ dnorm(0, sd = 3)
  }
  for (j in 1:J) {
    for (l in 1:L) {
      p[l, j] <- ideal[l, j] * ilogit(one_minus_slip[j]) + (1 - ideal[l, j]) * ilogit(guess[j])
    }
    guess[j] ~ dnorm(0, sd = 3)
    one_minus_slip[j] ~ dnorm(0, sd = 3)
  }
  for (i in 1:N) {
    z[i] ~ dcat(pr[1:L])
    for (j in 1:J) {
      y[i, j] ~ dbern(p[z[i], j])
    }
  }
})
build_dina <- timed(jaba(code_dina,
  constants = list(N = nrow(dat), J = ncol(dat), L = n_prof, ideal = ideal),
  data = list(y = dat),
  inits = list(alpha = rep(0, n_prof - 1), guess = rep(-1, ncol(dat)), one_minus_slip = rep(1, ncol(dat))),
  fixed = c("alpha", "guess", "one_minus_slip"),
  marginalize = "z"))
fit_dina <- timed(jaba_ml(build_dina$value))
se_dina <- timed(summary(fit_dina$value))
```

``` r
gs <- coef(fit_dina_g$value, what = "gs")
est <- se_dina$value
g_jaba <- plogis(est$est[startsWith(est$par, "guess")])
s_jaba <- 1 - plogis(est$est[startsWith(est$par, "one_minus_slip")])
data.frame(
  quantity = c("logLik", "max |diff| guessing", "max |diff| slipping"),
  GDINA = c(as.numeric(logLik(fit_dina_g$value)), NA, NA),
  jaba = c(-fit_dina$value$nll, max(abs(g_jaba - gs[, "guessing"])), max(abs(s_jaba - gs[, "slip"])))
)
```

                 quantity     GDINA          jaba
    1              logLik -42841.59 -4.284149e+04
    2 max |diff| guessing        NA  5.403970e-03
    3 max |diff| slipping        NA  1.573245e-03

## 2. Higher-order DINA (attribute form)

In a higher-order model the attributes are independent given a
continuous ability $\theta_i$:

$$P(\alpha_{ik} = 1 \mid \theta_i) = \operatorname{logit}^{-1}(\lambda_k \theta_i - \delta_k), \qquad
\theta_i \sim N(0, 1).$$

GDINA’s `att.dist = "higher.order"` fixes the slopes $\lambda_k = 1$ by
default (a Rasch-type higher-order model), so we do the same. In jaba
this is the textbook code: the attributes are `dbern` nodes summed out
by `marginalize`, and $\theta_i$ is in `sr`, summed over a grid.

``` r
fit_ho_g <- timed(GDINA(dat, q_mat, model = "DINA", att.dist = "higher.order", verbose = 0))
code_ho <- nimbleCode({
  for (i in 1:N) {
    theta[i] ~ dnorm(0, sd = 1)
    for (k in 1:K) {
      alpha[i, k] ~ dbern(ilogit(theta[i] - d[k]))
    }
    for (j in 1:J) {
      eta[i, j] <- prod(pow(alpha[i, 1:K], Q[j, 1:K]))
      y[i, j] ~ dbern(eta[i, j] * ilogit(one_minus_slip[j]) + (1 - eta[i, j]) * ilogit(guess[j]))
    }
  }
  for (k in 1:K) {
    d[k] ~ dnorm(0, sd = 3)
  }
  for (j in 1:J) {
    guess[j] ~ dnorm(0, sd = 3)
    one_minus_slip[j] ~ dnorm(0, sd = 3)
  }
})
build_ho <- timed(jaba(code_ho,
  constants = list(N = nrow(dat), J = ncol(dat), K = n_att, Q = q_mat),
  data = list(y = dat),
  inits = list(d = rep(0, n_att), guess = rep(-1, ncol(dat)), one_minus_slip = rep(1, ncol(dat))),
  fixed = c("d", "guess", "one_minus_slip"),
  sr = "theta", marginalize = "alpha"))
fit_ho <- timed(jaba_ml(build_ho$value))
```

GDINA reports the intercepts with the opposite sign ($-\delta_k$).

``` r
rbind(
  GDINA = c(logLik = as.numeric(logLik(fit_ho_g$value)), -fit_ho_g$value$struc.parm[, 2]),
  jaba = c(-fit_ho$value$nll, jaba_values(fit_ho$value)$d)
)
```

             logLik                                 
    GDINA -43064.40 -0.3528104 -0.6642260 -0.8829282
    jaba  -43064.39 -0.3516806 -0.6380893 -0.8821683

`post_class()` is not available here: the attribute probabilities depend
on $\theta_i$, so the profile posterior needs a sum over the $\theta$
grid, which jaba does not do yet. In the profile form without `sr`
(sections 1 and 3), `post_class()` gives the $N \times 2^K$ matrix.

## 3. LCDM (saturated logit G-DINA)

The LCDM writes the logit of a correct response as an intercept, main
effects of the required attributes, and their interaction. Items with
one attribute have two parameters, items with two attributes have four.
GDINA calls this `model = "logitGDINA"`.

``` r
fit_lcdm_g <- timed(GDINA(dat, q_mat, model = "logitGDINA", verbose = 0))
att_of <- apply(q_mat, 1, \(r) which(r == 1))
it1 <- which(rowSums(q_mat) == 1)
it2 <- which(rowSums(q_mat) == 2)
code_lcdm <- nimbleCode({
  e[1] <- exp(0)
  for (l in 2:L) {
    e[l] <- exp(alpha[l - 1])
  }
  for (l in 1:L) {
    pr[l] <- e[l] / sum(e[1:L])
  }
  for (l in 1:(L - 1)) {
    alpha[l] ~ dnorm(0, sd = 3)
  }
  for (l in 1:L) {
    for (m in 1:J1) {
      eta[l, it1[m]] <- lam1[m, 1] + lam1[m, 2] * att[l, a1[m]]
    }
    for (m in 1:J2) {
      eta[l, it2[m]] <- lam2[m, 1] + lam2[m, 2] * att[l, b1[m]] + lam2[m, 3] * att[l, b2[m]] +
        lam2[m, 4] * att[l, b1[m]] * att[l, b2[m]]
    }
  }
  for (m in 1:J1) {
    for (c in 1:2) {
      lam1[m, c] ~ dnorm(0, sd = 5)
    }
  }
  for (m in 1:J2) {
    for (c in 1:4) {
      lam2[m, c] ~ dnorm(0, sd = 5)
    }
  }
  for (i in 1:N) {
    z[i] ~ dcat(pr[1:L])
    for (j in 1:J) {
      y[i, j] ~ dbern(ilogit(eta[z[i], j]))
    }
  }
})
build_lcdm <- timed(jaba(code_lcdm,
  constants = list(N = nrow(dat), J = ncol(dat), L = n_prof, att = att, it1 = it1, it2 = it2,
    a1 = sapply(att_of[it1], `[`, 1), b1 = sapply(att_of[it2], `[`, 1), b2 = sapply(att_of[it2], `[`, 2),
    J1 = length(it1), J2 = length(it2)),
  data = list(y = dat),
  inits = list(alpha = rep(0, n_prof - 1), lam1 = cbind(rep(-1, length(it1)), 2),
    lam2 = cbind(rep(-1, length(it2)), 1, 1, 0)),
  fixed = c("alpha", "lam1", "lam2"),
  marginalize = "z"))
fit_lcdm <- timed(jaba_ml(build_lcdm$value))
```

``` r
pr_jaba <- exp(c(0, fit_lcdm$value$par[1:(n_prof - 1)]))
pr_jaba <- pr_jaba / sum(pr_jaba)
rbind(
  GDINA = c(logLik = as.numeric(logLik(fit_lcdm_g$value)), as.numeric(extract(fit_lcdm_g$value, "posterior.prob"))),
  jaba = c(-fit_lcdm$value$nll, pr_jaba)
) |> round(4)
```

             logLik                                                        
    GDINA -42738.62 0.3010 0.0022 0.0131 0.1243 0.0140 0.0158 0.1807 0.3489
    jaba  -42738.56 0.3028 0.0000 0.0113 0.1237 0.0156 0.0138 0.1824 0.3504

jaba’s log-likelihood is slightly higher. The second profile (only the
first attribute) has probability near 0, and one interaction is near its
boundary; `summary()` warns about these directions and leaves their SEs
as `NA`.

## Time

``` r
data.frame(
  model = c("DINA (profile)", "higher-order DINA (attributes, sr theta)", "LCDM (profile)"),
  GDINA_sec = round(c(fit_dina_g$sec, fit_ho_g$sec, fit_lcdm_g$sec), 2),
  jaba_build_sec = round(c(build_dina$sec, build_ho$sec, build_lcdm$sec), 2),
  jaba_fit_sec = round(c(fit_dina$sec, fit_ho$sec, fit_lcdm$sec), 2)
)
```

                                         model GDINA_sec jaba_build_sec
    1                           DINA (profile)      0.44           8.87
    2 higher-order DINA (attributes, sr theta)      0.31          26.87
    3                           LCDM (profile)      5.95          11.09
      jaba_fit_sec
    1         1.08
    2        13.15
    3         1.15

Most of jaba’s time is building the model: nimble parses 2922 × 28
response nodes, and in the attribute form also 2922 × 3 attribute nodes.
The higher-order fit is slower because each examinee’s 8 profiles are
summed at each of the 70 grid points of $\theta$.

## What to take from this

- The profile form (`z[i] ~ dcat()`) and the attribute form
  (`alpha[i, k] ~ dbern()`) give the same likelihood when the profile
  probabilities factor as the attribute model says; the package tests
  check this to 1e-10.
- The attribute form lets the attribute distribution be a model:
  independent attributes, a higher-order $\theta$ in `sr`, or covariates
  in the logit.
- Free higher-order slopes ($\lambda_k$ in `fixed` with `log_par`) are
  one more line; with 3 attributes they are weakly identified, and on
  ECPE they run to 5–10.
