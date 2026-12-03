# jaba vs Mplus: the User's Guide examples

Mplus 8.8 (Linux) ships its User's Guide examples (`Examples/usersguide`, 235 input files
with data). We ran a representative example of each model family in Mplus, then wrote the same
model in BUGS and fitted it with jaba. This page lists what matched, what jaba cannot do, and
how long each took. It is a record of one run, not a rendered tutorial: it needs a licensed
Mplus. The scripts that wrote the BUGS models are summarized at the end.

Settings:

- Mplus defaults, except that examples using WLSMV or Bayes were switched to `ESTIMATOR = ML`
  so the log-likelihoods are comparable.
- jaba ran with ML from one start (k-means for the latent profile model). The numerical
  integration in each example is either exact or a grid sum (`sr`).
- Times are wall-clock seconds on one machine. For jaba they are build (nimble parse + code
  generation + taping) plus fit; for Mplus the whole run, including its random starts for
  mixtures.

## Examples that match

| Example | Model | jaba layers | logLik Mplus | logLik jaba | npar | Mplus s | jaba s (build + fit) |
|---|---|---|---|---|---|---|---|
| 3.1 | linear regression | fixed | −694.334 | −694.334 | 4 | 0.02 | 0.62 |
| 3.4 | logistic regression | fixed | −109.438 | −109.438 | 3 | 0.01 | 0.27 |
| 3.5 | logistic regression | fixed | −202.620 | −202.620 | 3 | 0.04 | 0.14 |
| 3.6 | multinomial logistic | fixed (softmax `dcat`) | −433.426 | −433.426 | 6 | 0.03 | 0.32 |
| 3.7 | Poisson regression | fixed | −966.884 | −966.884 | 3 | 0.02 | 0.14 |
| 3.8 part 1 | zero-inflated Poisson | `marginalize` (`zero[i] ~ dbern`) | −758.855 | −758.855 | 6 | 0.02 | 0.74 |
| 3.8 part 2 | negative binomial | fixed | −1087.414 | −1087.414 | 4 | 0.03 | 0.18 |
| 3.11 | path analysis | fixed | −2364.002 | −2364.002 | 15 | 0.01 | 0.42 |
| 5.1 | CFA, 2 factors | `random` (Laplace, exact here) | −4906.609 | −4906.609 | 19 | 0.02 | 1.00 |
| 5.2 | CFA, binary, 2 factors (ML) | `sr`, 70 × 70 grid | −1606.431 | −1606.345 | 13 | 0.15 | 14.2 |
| 5.5 part 2 | 2PL IRT, 20 items | `sr` | −6265.315 | −6265.314 | 40 | 0.13 | 1.46 |
| 6.1 | linear growth | `random` | −3016.386 | −3016.386 | 9 | 0.02 | 0.84 |
| 6.4 | growth, binary (ML) | `sr`, 30 × 30 grid | −1191.138 | −1191.130 | 5 | 0.07 | 12.9 |
| 6.6 | growth, Poisson | `sr`, 70 × 70 grid | −3446.329 | −3446.345 | 5 | 2.05 | 17.7 |
| 6.19 | discrete-time survival | fixed; `NA` after the event | −726.559 | −726.559 | 5 | 0.01 | 0.34 |
| 7.3 | LCA, binary | `marginalize` | −965.244 | −965.244 | 9 | 0.06 | 0.46 |
| 7.9 | latent profile analysis | `marginalize` | −3177.162 | −3177.162 | 13 | 0.05 | 0.53 |
| 7.27 | IRT mixture (2 classes) | `marginalize` + `sr` | −8193.989 | −8193.988 | 33 | 6.24 | 4.3 |
| 8.1 | growth mixture with covariate | `marginalize`, analytic `dmnorm` | −3183.703 | −3183.703 | 15 | 0.21 | 1.03 |
| 8.9 | latent class growth, binary | `marginalize` | −1272.307 | −1272.307 | 5 | 0.02 | 0.59 |
| 9.1a | two-level random intercept | `random` | −1525.938 | −1525.938 | 6 | 0.02 | 0.35 |
| 9.2a | two-level random slope | `random` (2 per cluster) | −1596.165 | −1596.165 | 10 | 0.03 | 0.46 |
| 9.6 | two-level CFA | `random` (within and between factors) | −6544.186 | −6544.187 | 19 | 0.11 | 1.46 |
| 11.1 | growth with missing data (FIML) | `random`; `NA` responses skipped | −734.851 | −734.851 | 9 | 0.01 | 0.45 |

Notes on the rows that differ in the third decimal:

- **6.6:** Mplus with its default 15 integration points gives −3446.329; with
  `INTEGRATION = 60` it gives −3446.345, the same as jaba. The difference was Mplus's
  integration error.
- **6.4:** jaba used a coarse 30 × 30 grid; the 0.008 gap is of the size of the grid error
  seen in 6.6.
- **5.2:** the estimates agree to about 0.003, and the gap of 0.087 does not shrink when Mplus
  uses 60 points or jaba uses a 160 × 160 grid. Evaluated at Mplus's estimates, jaba's
  log-likelihood is −1606.345. Two factor variances near 10 on the logit scale make the
  integrand sharp; the cause is not resolved. The one-dimensional IRT example (5.5) matches
  to 0.001.
- **11.1:** Mplus's own input adds `AUXILIARY = (m) z`, which puts z into the likelihood
  (−1009.197). Without it Mplus gives −734.851, equal to jaba. In jaba an auxiliary
  variable is written as one more modeled variable.

The fit indices of 5.1, 6.1 and 11.1 (`jaba_fit_indices()`) also equal Mplus: chi-square,
df, p-value, baseline chi-square, CFI, TLI, RMSEA and its 90% interval, AIC, BIC and the
sample-size adjusted BIC.

## Speed

- **Small models:** Mplus takes 0.01–0.2 s and jaba 0.3–1.5 s. Almost all of jaba's time is
  building the model: nimble parses the BUGS code node by node, then the objective is taped.
  The fit itself is usually under 0.1 s.
- **Two-dimensional numerical integration (5.2, 6.4, 6.6):** jaba takes 13–18 s against
  0.1–2 s for Mplus. jaba's grid has 900 to 4900 points per person; Mplus uses adaptive
  quadrature with 15 points per dimension.
- **IRT mixture (7.27):** jaba is faster, 4.3 s against 6.2 s, because Mplus runs 50 random
  starts.

## What jaba cannot do (yet)

| Mplus examples | Feature | Status in jaba |
|---|---|---|
| 4.1–4.7, 5.24–5.30 | EFA with rotation, ESEM | not possible: rotation is not a likelihood. A CFA with the same loadings can be fitted |
| 3.2, 3.3, 6.2, 6.3, 8.3 | censored (Tobit) outcomes | not yet: needs `dinterval` or a censored density; the truncation code (`T()`) has the CDFs it needs |
| 6.20, 7.30, 8.17, 9.18 | Cox regression | not possible: the partial likelihood is not a BUGS density. Parametric survival (6.21, 6.22) is possible |
| 8.12–8.15, 10.12, 10.13 | hidden Markov and latent transition models | only as one `dcat()` over the combined states (K^T states); a chain of class nodes `c[i, t]` cannot be marginalized yet |
| 10.1–10.11 | two-level mixtures | a cluster random effect inside the classes must go in `sr`, not `random`; untested |
| 3.12, 3.13, 5.2, 6.4, 9.9, 9.15 | WLSMV, WLSM | not possible: least-squares estimators. jaba fits these models by ML |
| 3.18, 5.31–5.33, 6.23–6.28, 9.30–9.40 | Bayes, DSEM | the models can be written in BUGS; `jaba_mcmc()` (tmbstan, MH) or `jaba_elgm()` fit them, but they were not compared here |
| 11.5–11.8 | multiple imputation, plausible values | not a jaba feature |
| 12.x | Monte Carlo facility | use R (SimDesign) around `jaba()` |
| 9.24–9.27 | cross-classified models | Mplus has Bayes only; jaba fits crossed effects by ML with Laplace (not compared) |
| 5.13 | latent interaction (LMS, XWITH) | possible (factors in `sr`, the product in the code), not run |
| 5.14, 6.12, 9.20 | multiple groups, individually varying times, three levels | possible, not run |

## How the BUGS models were written

- Factors and growth factors are written non-centered with a Cholesky factor:
  `f[i, 1] <- c11 * z1[i]`, `f[i, 2] <- c21 * z1[i] + c22 * z2[i]`, with `z1`, `z2` standard
  normal in `random` (Gaussian outcomes, where Laplace is exact) or `sr` (categorical or count
  outcomes).
- Mplus's fixed loadings (`y1@1`) are declarations, `lam[1] <- 1` and `lam[2] <- l[1]`; a
  vector can mix fixed and estimated elements (`mi[1] <- 0` with `mi` in `fixed`).
- Mixtures use `c[i] ~ dcat(pr[1:K])` in `marginalize`. When a mixture has random effects
  with Gaussian outcomes (8.1), they are integrated analytically with `dmnorm` and the implied
  covariance, as Mplus and lcmm do.
- Zero inflation is a mixture with one binary node:
  `zero[i] ~ dbern(ilogit(...))`, `y[i] ~ dpois(lambda[i] * (1 - zero[i]))`.
