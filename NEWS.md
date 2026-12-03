# jaba 0.3.0 (2026-12-03)

## API

- One build function, `jaba()`, and three estimators: `jaba_ml()`
  (maximum likelihood or posterior mode), `jaba_elgm(k)` (Gaussian at the
  mode for `k = 1`, AGHQ/ELGM otherwise) and `jaba_mcmc(method = "mh" |
  "stan" | "gibbs")`. The 0.2 functions `jaba_eb()`, `jaba_aghq()`,
  `jaba_stan()`, `jaba_mh()` and `jaba_gibbs()` are now internal.

## Numerical stability

- `dbern`/`dbin` with `ilogit(eta)` are computed on the logit scale
  (`dbinom_robust`), including nimble's lifted `ilogit` nodes.
- `exp()` links are computed on the log scale: `dpois(exp(eta))` and
  `log(lambda) <- eta` use a log-rate Poisson density, softmax
  probabilities `e[k] / sum(e[1:K])` are normalized with log-sum-exp
  (in `dcat()` and in `marginalize`), and `log(exp(E))` is simplified.
- `summary()` and AGHQ use a scale-aware outer Hessian: central
  differences of the AD gradient with a per-parameter step that shrinks
  until the curvature settles. `sdreport()`'s default fixed step gave
  wrong SEs for parameters on a tiny scale.
- `summary()` sets SEs to `NA` (with a warning) for estimates at a bound,
  on a likelihood ridge, or running off to infinity; the runaway test
  steps along the flagged direction, so it does not depend on the
  parameter scale.
- nlminb's "NA/NaN function evaluation" warnings are muffled and counted
  in `fit$n_nan_eval`.

## Diagnostics

- `jaba_ml()` warns when an `sr` grid step exceeds the prior SD at the
  estimate, and checks the grid range: with `check_grid` (default: when
  the prior mass outside the grid exceeds 1e-10 and the build took under
  10 s) it widens every grid and recomputes -logLik; otherwise it checks
  the prior mass outside the grid.
- `jaba()` estimates the memory needed when `sr` and `random` are mixed
  and warns when it exceeds half the available memory.

## Bug fixes

- Memory leak: nimble models no longer keep the build frame (and the
  RTMB tapes) alive; nimble's per-model R5 classes are freed.

# jaba 0.2.0

- Bayesian outer layer (`bayes = TRUE`): EB, AGHQ (product and sparse
  grids), tmbstan, SIR draws, MH and Gibbs; `blavaan_posterior()`.

# jaba 0.1.0

- BUGS model parsed by nimble, objective generated for RTMB; layers
  `fixed`, `random`, `sr`, `marginalize`, `pd_par`; `jaba_ml()`;
  `blavaan2bugs()`.
