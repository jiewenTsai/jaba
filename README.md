# jaba: Just Another Bayesian Approximation

jaba fits statistical models with RTMB. You write the model in an R-embedded syntax (`jaba_model()`). jaba translates it into its own intermediate representation (IR), generates a vectorized RTMB objective function, and hands it to RTMB's automatic differentiation and Laplace approximation. BUGS code and hand-written RTMB functions go through the same estimators.

It is an engine, not a new estimator. Every integration method is an existing tool. jaba does three things:

- It lets each unknown use its own integration method: adaptive quadrature, a fixed grid, an exact sum over classes, or Laplace.
- It puts these layers together. Persons go in the inner layer, effects with rich information (random items, groups, raters) in a Laplace layer, and means and variances in the outer layer, fitted by ML, ELGM or MCMC.
- It fits models in modules (`|> cut()`): a measurement module first, then the structural part with the measurement estimates fixed and the standard errors corrected.

Version: 0.7.0 (development, 2026-12-07). See [NEWS.md](NEWS.md) for the changes in each version. The earlier line, with nimble parsing the BUGS code, continues as the separate package [jabaBugs](https://github.com/jiewenTsai/jabaBugs).

Installation:

```r
remotes::install_github("jiewenTsai/jaba")
```

## Quick start

A 2PL on the LSAT7 data, in long format (one row per response):

```r
library(jaba)
y_wide <- as.matrix(mirt::expand.table(mirt::LSAT7))
n_person <- nrow(y_wide)
n_item <- ncol(y_wide)
lsat7 <- list(
  y = as.vector(y_wide),
  person = rep(seq_len(n_person), times = n_item),
  item = rep(seq_len(n_item), each = n_person),
  n_person = n_person,
  n_item = n_item
)

twopl <- jaba_model({
  log_a ~ normal(0, 1, dim = n_item)
  b ~ normal(0, 2, dim = n_item)
  theta ~ normal(0, 1, dim = n_person) |> quadrature()
  y ~ bernoulli(logit = exp(log_a[item]) * (theta[person] - b[item]))
})

fit <- jaba(twopl, data = lsat7, method = "ml")
fit            # -logLik 2658.806 (mirt: 2658.805), theta by adaptive quadrature with 10 points
summary(fit)   # estimates and standard errors
```

Each line declares one unknown or the data. A pipe after a declaration says how the unknown is integrated out:

| Pipe | Integration |
|---|---|
| `\|> quadrature(points = )` | Adaptive Gauss–Hermite quadrature per unit. Without `points`: 10 per dimension up to 3 dimensions, 7 for 4, 4 from 5 on. `jaba_ml()` checks the number of points and refits with twice as many when the estimate would move more than 0.1 joint SEs |
| `\|> grid(nodes = )` | A fixed grid, summed directly (sequential reduction) |
| `\|> laplace()` | Laplace approximation |
| `\|> enumerate()` | Exact sum over the classes of a discrete unknown |
| `\|> vi()` | Gaussian variational approximation |
| `\|> cut()` | Estimated from the measurement module only, then fixed (see below) |

Unknowns without a pipe are outer-layer parameters. Under ML only the range of their prior is used (`half_normal` keeps `sigma` positive). The Bayesian fits use the whole prior. `method = "ml"`, `"bayes"` (ELGM), `"mcmc"`, `"stan"` or `"vi"` picks the outer layer. The distributions are `normal`, `lognormal`, `half_normal`, `student_t`, `logistic`, `exponential`, `gamma`, `weibull`, `beta`, `beta_proportion`, `uniform`, `bernoulli`, `binomial`, `poisson`, `negative_binomial`, `zero_inflated_poisson`, `categorical`, `ordered_logistic`, `ordered_probit`, `partial_credit`, `shash`, `asymmetric_laplace`, `multi_normal`, `lkj_corr`, `dirichlet`, `wishart`, `inv_wishart`, `random_walk` and `loglik`. See `?jaba_model`.

## Three layers: random item parameters

The two-parameter partial credit model with random item parameters has three layers. `theta` is integrated out by quadrature per person, the item parameters by Laplace, and their means and SDs are estimated in the outer layer:

```r
tppcm_random <- jaba_model({
  mu_a ~ normal(0, 1)
  sigma_a ~ half_normal(1)
  mu_b ~ normal(0, 3, dim = 3)
  sigma_b ~ half_normal(2)
  log_a ~ normal(mu_a, sigma_a, dim = c(n_item, 3)) |> laplace()
  b ~ normal(mu_b, sigma_b, dim = c(n_item, 3)) |> laplace()
  theta ~ normal(0, 1, dim = n_person) |> quadrature(points = 10)
  y ~ partial_credit(theta[person], b[item, ], disc = exp(log_a[item, ]))
})
```

Once `theta` is integrated out, every item parameter depends on every other through the persons, so the Laplace block is dense. TMB's sparse Hessian tape is then slow and large. jaba 0.7.0 has a structured Laplace layer for this case (Louis' identity for the Hessian, adjoint gradient). `control = list(laplace_engine = "auto")` picks it when the block is dense and has at least 20 elements. Its value and gradient equal TMB's to rounding. With 400 persons and 10 items, `jaba_ml()` takes about 43 s (TMB: 961 s) and `jaba(method = "bayes")` with 3 points per outer dimension finishes with 1.6 GB of memory (TMB stopped after 11.9 GB). The tutorial [tppcm-random-items](tutorials/tppcm-random-items.md) compares the two engines.

## Modular estimation: `cut()`

`|> cut()` marks parameters that the measurement module alone should determine. Below, the item difficulties come from the Rasch model alone, and the school model (`u`, `gamma`, `tau`, `sw`) cannot change them:

```r
rasch_schools <- jaba_model({
  b ~ normal(0, 5, dim = n_item) |> cut()
  gamma ~ normal(0, 5)
  tau ~ half_normal(2)
  sw ~ half_normal(2)
  u ~ normal(gamma * z, tau, dim = n_school) |> laplace()
  theta ~ normal(u[school], sw, dim = n_person) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item])
})
# schools: a list with y, person, item, school (of each person), z (a school covariate)
# and the sizes n_person, n_item, n_school
fit_cut <- jaba(rasch_schools, data = schools, method = "ml")
summary(fit_cut)
```

jaba fits the measurement module first (here a Rasch model with a free SD of `theta`), moves the estimates of `b` into the data, and fits the rest. On simulated data (30 schools of 20 persons, 6 items) this takes 2.3 s. The estimates equal those of the full model when it is correctly specified (`gamma` 0.361, `tau` 0.402, `sw` 0.974). The second-step SEs without correction are too small (`sw` 0.067 against 0.071). `cut(se = )` chooses the standard errors:

| `se` | Method |
|---|---|
| `"corrected"` (default) | Two-step correction (Murphy and Topel 1985) |
| `"naive"` | Second step only, measurement estimates treated as known |
| `"sandwich"` | Stacked M-estimator |
| `"md"` | Sandwich with the Mancl and DeRouen (2001) small-sample correction |

`method = "bayes"` gives the cut posterior, `jaba_pbmi()` a posterior bootstrap, and `cut(feedback = TRUE)` prints how far the full model would move the cut parameters. `cut()` also works in BUGS code.

## Other front ends

BUGS code, as written for JAGS, WinBUGS and nimble, is read by jaba itself:

```r
code <- quote({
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
fit <- jaba_ml(code, list(y = y_wide, P = nrow(y_wide), J = ncol(y_wide)), latent = "theta")
```

One list holds data, covariates and sizes. Starting values are optional. `latent` names the per-person (or per-group) unknowns. Unknowns whose distribution involves another unknown (`u[s] ~ dnorm(0, sd = tau)`), discrete unknowns (`z[i] ~ dcat(...)`) and missing values are recognized as latent without being named, and jaba picks the integration method for each. The [quick start tutorial](tutorials/quickstart.md) ([Chinese](tutorials/quickstart-zh.md)) walks through regression, lmer and glmer models, Rasch, 2PL and latent classes in BUGS code.

`jaba_rtmb(f, parameters, sr = "theta", random = ...)` wraps a hand-written RTMB objective into a model for the same estimators. `blavaan2bugs()` turns a model in lavaan syntax into BUGS code.

The rest of this README describes the full interface of the BUGS front end and the estimators: `jaba()` builds the model with explicit layers (`fixed`, `random`, `sr`, `marginalize`), and `jaba_ml()`, `jaba_elgm()` or `jaba_mcmc()` fits it. A pipe in `jaba_model()` corresponds to a layer: `quadrature()` and `grid()` to `sr`, `laplace()` to `random`, `enumerate()` to `marginalize`, and no pipe to `fixed`.

## Terms

| Term | In one sentence |
|---|---|
| Outer-layer parameters | Parameters in `fixed` (item parameters, regression coefficients, variances); they are optimized, or their posterior is approximated |
| Inner layer | Unknowns integrated out first inside the objective function: `random`, `sr`, `marginalize` |
| Laplace | Integrates by treating the integrand as normal near its mode; accurate when information is rich, biased when information is sparse |
| SR | Sequential reduction: sums directly over a fixed midpoint grid, separately for each unit |
| ML/MML | Maximum likelihood. `jaba_ml()` maximizes over `fixed` after the inner layer (`random`, `sr`, `marginalize`) is integrated out, so with an inner layer it is marginal maximum likelihood (MML; Laplace and the grid are approximate integration). Quantities put in `fixed` are maximized, not integrated out (profiled). For example, putting θ in `fixed` gives JML |
| MAP | Posterior mode; with `bayes = TRUE`, `jaba_ml()` returns this, not ML |
| EB | The name INLA and ELGM use for "use only one point, the mode, for the outer layer". In this package it is `jaba_elgm(k = 1)`, and the output label reads "Gaussian at the mode". It is not classical empirical Bayes: classical EB treats the hyperparameters as known and gives no SD. k = 1 gives the outer layer a Gaussian approximation with an SD, but the SD is often too small |
| AGHQ | Adaptive Gauss–Hermite quadrature: places k points per dimension using the mode and curvature |
| ELGM | The combination of Laplace in the inner layer and AGHQ in the outer layer (Stringer et al., 2023) |
| log p(y) | Evidence: the marginal likelihood integrated over all parameters, **including the prior**; available only under `bayes = TRUE`. It is not the same quantity as the ML `-logLik` |
| SIR | Sampling importance resampling: draw from a Gaussian proposal, then resample by the true posterior weights |
| u scale | Values of the outer-layer parameters after transformation to an unconstrained scale (log, logit); quadrature is done here |

## Workflow

```
jaba_model({ ... }) ─┐
BUGS code ───────────┼──> declarations (jaba's IR)
                     │    (jaba_rtmb(f) skips the IR and code generation)
          ──jaba code generation──> vectorized RTMB objective function (−log L)
          ──RTMB::MakeADFun──> tape
          ──outer layer──> jaba_ml()    maximization (ML; MAP when bayes = TRUE)
                           jaba_elgm()  quadrature (k = 1 is the Gaussian approximation at the mode, k > 1 is AGHQ, grid = "sparse" is a sparse grid)
                           jaba_mcmc()  sampling (method = "mh", "stan", "gibbs")
          ──inner layer replaced──> jaba_vi()  Gaussian variational approximation per unit (ELBO)
```

`jaba_vi(fit)` replaces the integral over the continuous latent variables by a Gaussian `q` per unit with a full covariance, estimated together with the outer parameters by maximizing the ELBO (expectations by Gauss–Hermite nodes, `method = "gh"`: a 1-D rule on the marginal for every term that uses one latent element, sigma points for a normal prior, the product rule only for terms that use several; or fixed draws, `method = "draws"`). The likelihood is still the one generated from the BUGS code. Standard errors come from the Schur complement of the -ELBO Hessian. For a Gaussian model `q` is the exact posterior and the results equal ML; the ELBO is a lower bound, so `logLik()` and `anova()` refuse these fits.

Users need only four functions: `jaba()` builds the model, and one of `jaba_ml()`, `jaba_elgm()` or `jaba_mcmc()` handles the outer layer. `jaba(code, data, method = "ml" | "bayes" | "mcmc" | "stan" | "vi")` does both in one call. `jaba_elgm()` and `jaba_mcmc()` need priors. If the model was built with `bayes = FALSE`, they rebuild it automatically with the same settings (and print a message). Post-processing of results: `summary()`, `coef()`, `vcov()`, `jaba_values()`, `jaba_delta()` and `jaba_wald()` (delta-method SEs and Wald tests of functions of the estimates), `jaba_draws()`, `jaba_moment()`, `post_class()`. `summary(fit, scale = "original")` lists every estimated element as written in the BUGS code (`a[1]`, `Om[2, 1]`, and deterministic variables such as `sigma <- 1 / sqrt(tau)`) with delta-method SEs, z, p and intervals. `anova(fit0, fit1)` gives likelihood-ratio tests, `nobs()` the number of independent units (used by `BIC()`). A `jaba_ml()` fit can be passed directly to `jaba_elgm()` or `jaba_mcmc()`, which then start from its estimates; `summary()` and `vcov()` also work on their results. `jaba_ml(..., weights = w)` fits with unit (cluster) weights, such as level-2 sampling weights, and gives sandwich SEs.

`jaba(..., bayes = TRUE)` adds the priors of the `fixed` variables, and the Jacobians of the `log_par` and `pd_par` transformations, to the objective function. Then −`obj$fn` is the log posterior of the outer-layer parameters (up to a constant); `random`, `sr` and `marginalize` are already integrated out inside it.

### How the Bayesian outer layer works

- **Unconstrained scale.** Bounded outer-layer parameters (for example a precision with a `dgamma` prior, or ρ with a `dbeta` prior) are first moved to the unconstrained scale u by a log or logit transformation, and the log Jacobian of the transformation is added. EB and AGHQ both work on the u scale. The summaries are then transformed back to the original scale element by element.
- **k = 1** (`jaba_elgm(k = 1)`): finds the posterior mode on the u scale and gives a Gaussian approximation from the Hessian. This equals AGHQ with k = 1. It also gives the Laplace approximation of the log marginal likelihood log p(y).
  - **Where it is equivalent to INLA's EB.** INLA's `int.strategy = "eb"` (the ELGM of Stringer et al. 2023 also uses the name EB) integrates over the hyperparameters with only one point, the mode θ*. So the posterior of the latent variables is p(x | θ*, y), and log p(y) is a Laplace approximation. AGHQ with k = 1 also has only this one point, so the two are the same at this step.
  - **Where it differs from INLA's EB.** The summaries of the outer-layer parameters themselves differ: k = 1 directly reports the Gaussian given by the Hessian (on the u scale, then transformed back to the original scale). INLA computes the hyperparameter marginals separately, and they need not be this Gaussian.
  - **Difference from classical empirical Bayes.** Classical EB plugs in the hyperparameter estimates as known and gives no posterior SD for them. k = 1 does give an SD, but it is often 10–30% too small. Before reporting intervals, check with k > 1 or `jaba_draws(method = "sir")`.
- **AGHQ** (`jaba_elgm(k)`, default k = 3): uses the aghq package to place kᵈ Gauss–Hermite points near the mode. Means and SDs use the quadrature moments. Quantiles use the quantiles of the marginal posteriors, transformed back to the original scale. It refuses to run when kᵈ exceeds `max_points`.
- **Sparse grid** (`jaba_elgm(k, grid = "sparse")`): when there are many outer-layer parameters, it uses a Smolyak sparse grid (level k) built by mvQuad and passes it to aghq as `basegrid`. For posterior expectations of other functions of the parameters, use `jaba_moment(fit, f)`. With d = 30, level 3 has only 1,891 points (the product grid has 3³⁰). The sparse grid only does normalization and moments, so the summary has only the mean and SD, and the quantiles are NA. For intervals, use `jaba_draws()`.
- **Sampling** (`jaba_draws()`):
  - EB samples from the Gaussian approximation by default.
  - AGHQ uses sampling importance resampling (SIR) by default. The proposal is a Gaussian with variance inflated by 1.5, and the weights use the true log posterior (with the inner layer integrated out).
  - In a test (Seeds): log τ has a long tail. AGHQ k = 5 underestimates its SD by 13%, and SIR brings it back in line with tmbstan.
- **tmbstan** (`jaba_mcmc(method = "stan")`):
  - With `laplace = FALSE` (default), `random` is also sampled. This is the gold standard.
  - With `laplace = TRUE`, `random` stays under Laplace, and it samples the same posterior as EB/AGHQ. Use it to separate "the error of the inner Laplace" from "the error of the outer quadrature".
  - Either way, `sr` and `marginalize` are integrated out inside the objective function: `marginalize` sums exactly over the classes, and `sr` sums over the given grid (accurate only if the grid is wide and fine enough).

- **MH** (`jaba_mcmc()`, the default method):
  - Random-walk Metropolis–Hastings on the outer layer; the inner layer is still integrated out inside the objective function. This is the MCMC-INLA structure: sample the outer layer, integrate the inner layer approximately.
  - The proposal is a Gaussian on the u scale, with covariance equal to the inverse Hessian at the mode. The step size is tuned during warmup (`iter` includes warmup, as in Stan) toward a target acceptance rate of 0.234, then fixed.
  - Each step makes one objective function evaluation. With a `random` layer, that is one inner optimization.
  - It samples the same approximate posterior as AGHQ. Its uses are to check whether the AGHQ k is large enough, and to serve as the continuous step of Gibbs.
  - In a test (Seeds, 20,000 iterations, 8 seconds): the SD of log τ is 1.23 under MH. AGHQ with k = 3, 5, 7 gives 0.97, 1.13, 1.22 in turn, and SIR gives 1.25. Too small a k underestimates long tails.
- **Gibbs** (`jaba_mcmc(model, gibbs = list(cp = 1:K))`):
  - For discrete outer-layer parameters, such as change points or model indicators. Such parameters have no gradient and cannot go in `fixed`.
  - Write the prior in BUGS as usual (`cp ~ dcat(pi[1:K])`), and give cp a starting value in `data` when calling `jaba()`. jaba builds one model for each value and passes the value in as data, so the prior is included automatically.
  - Each iteration: first, for each discrete parameter, enumerate the candidate values and draw from the exact conditional distribution; then do MH on the continuous parameters.
  - The number of models is the product of the numbers of values of the discrete parameters. So it suits only a few discrete parameters with a few dozen values each.
  - If the discrete variable is one per person (latent classes), use `marginalize`: one evaluation sums exactly, which is cheaper than Gibbs.
  - In a test (Poisson change point, T = 30, 29 models): building the models took 9.7 seconds and sampling took 16 seconds. The total variation distance between the posterior of cp and the closed-form solution is 0.005, and the errors of E[λ₁] and E[λ₂] are within 2 MCSE (`bench/mcmc/changepoint.R`).
- **Why there is no MALA**: when all outer-layer parameters are continuous, NUTS in `jaba_mcmc(method = "stan")` is already better than MALA. MH is needed mainly for discrete parameters, and discrete parameters have no gradient.

`blavaan2bugs()` sits at the very front. It uses blavaan's own JAGS export (`target = "jags"`) to turn a model in lavaan syntax into BUGS code.

## Layers

Each unknown goes into one layer:

| Layer | Meaning | Integration or estimation |
|---|---|---|
| `fixed` | Outer-layer parameters | Optimized by `jaba_ml()`; under ML their priors enter only through their range, which bounds the estimate |
| `random` | Random effects with rich information | Laplace approximation (RTMB) |
| `sr` | One latent variable per person (for example θ) | Direct sum over a midpoint grid (sequential reduction), written into the objective function |
| `marginalize` | One discrete node: a class per unit, `z[i] ~ dcat()` (LCA, LPA, mixtures), or K binary attributes per unit, `alpha[i, k] ~ dbern()` (DINA, LCDM, higher-order models) | Exact sum over the classes, or jointly over the 2^K attribute profiles; `post_class()` gives the posterior probabilities |
| `pd_par` | Positive definite matrices in `fixed` | log-Cholesky scale |
| `log_par` | Positive parameters in `fixed` | log scale |

Principles for choosing layers:

- Give θ to SR: each θ has information from only J items. Laplace treats its posterior as normal, which is a poor approximation when J is small, and the error spills into outer-layer parameters such as the variance of θ.
- Give effects with rich information (many observations per unit) to Laplace. Conversely, do **not** put such effects in `sr`: when the posterior is very narrow, a fixed grid has only one or two points inside it, and the grid sum loses accuracy (Theorem 1 of Bilodeau, Stringer & Tang, 2026 is about exactly this problem with non-adaptive grids).
- Sum discrete classes exactly.

Which BUGS lines are used under ML: only the densities of the priors of `fixed` variables are dropped. Their range is kept as a bound: `sigma ~ dunif(0, 100)` caps the ML estimate of `sigma` at 100, and `print(fit)` says so when an estimate stops at such a bound. Distributions of inner-layer variables, such as `theta[p] ~ dnorm(0, 1)` and `b[i] ~ dnorm(0, tau)`, are part of the model and are always kept. In the 2PL example above: `a[j] ~ dlnorm(...)` and `b[j] ~ dnorm(...)` are not used under ML; `theta[p] ~ dnorm(0, 1)` and `y[p, j] ~ dbern(...)` are used.

The `sr` grid:
- The default is `seq(-7, 7, 0.2)`, that is, 70 midpoints, assuming a standard normal prior for θ.
- When the scale of θ is estimated, write it in non-centered form: `z[p] ~ dnorm(0, 1)`, and use `sigma * z[p]` in the likelihood, so the grid does not become coarser as σ changes.
  - The centered form (`u[g] ~ dnorm(0, sd = sigma)` put directly in `sr`) loses accuracy when σ is smaller than the grid step, and can create spurious extrema. In a test: a GLMM with no between-group variation (the MLE of σ is 0), with step 0.2, `jaba_ml()` stopped at σ = 0.113 with convergence code 0 and gradient 1e−5, and its −logLik was 1.09 larger than the true solution (σ = 0).
  - `jaba_ml()` checks this: when the prior of an `sr` variable is `dnorm`, it plugs in the estimates to compute the prior SD, and warns if it is smaller than the grid step. The non-centered form stops correctly at σ = 0 on the same data. At σ = 0.77 the two forms agree to 1e−7.
- When the grid range is too narrow, SR simply drops the probability outside the range. The likelihood is biased, and σ is pulled down. In a test (Rasch, 1000 persons, 20 items, default ±7 grid, θ in centered form):

  | True σ | Centered σ̂ | Non-centered σ̂ | −logLik difference | Prior probability outside range |
  |---|---|---|---|---|
  | 1.5 | 1.457 | 1.457 | 0.001 | 1.5e−6 |
  | 2.5 | 2.372 | 2.419 | 3.4 | 0.0032 |
  | 4.0 | 3.302 | 3.951 | 63.1 | 0.034 |

  In the non-centered form the grid is on z, so its range is ±7 σ regardless of the size of σ.

  `jaba_ml(check_grid = )` checks the grid range:
  - It widens each end of each `sr` grid by half of the original range (same step), rebuilds the model, and computes −logLik at the estimates. It warns if the difference from the original grid exceeds 0.01. This catches truncation of either the prior or the posterior: with very easy items and a ±4 grid, only 6e−5 of the standard normal prior lies outside the grid, but the posterior of persons with all items correct is truncated, the −logLik difference is 0.049, and it warns. With ±7 it does not warn.
  - The default (`check_grid = NULL`) recomputes only when needed: when more than 1e−10 of the `dnorm` prior at the estimates lies outside the grid (or the prior is not `dnorm`), and building the model takes less than 10 seconds. The reason: the posterior probability outside the grid is at most "the prior probability outside the grid ÷ p(yᵢ)". With the default ±7 and a standard normal prior this is 2.6e−12, so the check can be skipped at no extra time.
  - When it does not recompute (`check_grid = FALSE`, or model building takes more than 10 seconds), it falls back to checking only the prior: it warns if the prior probability outside the range is larger than 1e−4.
- With many items, the posterior of θ is very narrow and a fixed grid loses accuracy. Measured with the default step 0.2, against step 0.01:

  | Setting | −logLik difference |
  |---|---|
  | J = 20 | < 1e−4 |
  | J = 60 | 0.004 |
  | J = 200 (a about 3) | 2.2, b off by 0.1 |

  With many items, halve the step to confirm the results do not change, or move the variable to `random`.
- For `sr` variables with bounded priors (`dunif`, `dbeta`, positive distributions), the grid must lie inside the support; otherwise jaba() raises an error.
- With more than one dimension per person (for example `theta[p, 1:2] ~ dmnorm(...)`), the grid is the product of the per-dimension grids. The cost is the number of grid points raised to the number of dimensions. So far only one two-dimensional 2PL has been checked against mirt.
- **Memory.** With `sr` only, memory grows with the number of data rows and does not depend on the number of grid points (in a 2PL test, about 90 bytes per row; P = 2000, J = 10 adds only 110 MB). When `sr` and `random` are mixed, the inner Laplace must be computed at every grid point of every `sr` unit, and memory is about

  number of `sr` units × number of grid points × (data rows per unit + r²) × 280 bytes,

  where r is the number of `random` elements that one `sr` unit touches. In a crossed design (θ in `sr`, item effects in `random`), r is the number of items, so it grows fast. In a nested design (θ under school effects), r is 1. jaba() computes this estimate when building the model and warns if it exceeds half of the available memory. In tests, the estimate was within ±20% (P 100–2000, J 10–20, grid 30–120, up to 2.2 GB).

When building the model, jaba() checks:
- whether the names in each layer exist;
- whether the layers are mutually exclusive;
- whether `log_par` and `pd_par` belong to `fixed`;
- whether starting values for the `fixed` variables are complete, and whether the starting values of `log_par` are positive;
- whether every stochastic node that affects the data is placed in some layer.

An unknown not placed in any layer would be treated as a constant. So jaba() raises an error in this case: decide which layer it belongs to, or move it to `constants`. Nodes used only for prediction that do not affect the data (for example `y_new`) need no layer.

The SEs in `summary()` come from the Hessian of the outer-layer parameters:
- Without a Laplace layer (no `random`, or only `sr` and `marginalize`), it uses the exact AD Hessian (`obj$he()`). TMB tapes the `sr` grid sum like any other computation, so its second derivatives are available; in a test the AD Hessian matched numerical differences to 4e−9.
- With a Laplace layer, TMB does not provide the Hessian: the Hessian of the Laplace approximation needs third and fourth derivatives of the joint objective through the inner mode, and TMB stops with "Hessian not yet implemented for models with random effects" (with `intern = TRUE`: "Order not implemented"). jaba then takes central differences of the AD gradient. For each parameter, the step starts at 1e−3·max(|x|, 1) and is divided by 10 each time, until two successive curvatures differ by less than 1%.
- The covariance is the inverse of this Hessian. `sdreport()` is not called: it retapes the model and computes the random-effect parts, which `summary()` does not use (5 of the 6 seconds of `summary()` for a TPPCM with 2400 persons).
- Why not the default `optimHess` of `sdreport()`: its step is fixed at 1e−3, which gives wrong results when a parameter's SE is much smaller than 1e−3. In a test (GLMM, x multiplied by 1e5, β1 about 1e−5): the `optimHess` SE was 6 times too large, and numDeriv was 6% too small. The new method agrees to 1e−5 with the result for standardized x. On ordinary scales the new and old SEs differ by less than 6e−6, and `summary()` takes about 2.5 times as long (crossed three-level model: 0.5 → 1.3 seconds).
- The AGHQ Hessian in `jaba_elgm()` uses the same rule. With the AD Hessian it is carried to the unconstrained u scale by the chain rule: H_u = −(D H_x D + diag(g_x ∘ x″)) + diag((log J)″), with D = diag(dx/du).

In three situations the SE is NA with a warning; the SEs of the other parameters are computed as usual (treating these parameters as fixed):

| Situation | Example | Criterion |
|---|---|---|
| Stopped at `lower`/`upper` | MLE of a variance component is 0 | Distance between the estimate and the bound ≤ 1e−6. The usual SE does not apply on the boundary; tests need a chi-bar-square mixture distribution |
| Running off to infinity | In LCA, the probability of an item in a class is 0 or 1; complete separation | Smallest Hessian eigenvalue < 1e−7 × largest eigenvalue, and, moving along this direction in both directions by the distance at which the quadratic approximation predicts a rise of 2, the likelihood on one side rises by less than 1/4 of the predicted amount (one side is flat). The second step makes the criterion independent of the parameter scale: when the SD of x is 1e4 or 1e5, the eigenvalue ratio is also below 1e−7, but both sides rise quadratically, so it is not counted as a boundary |
| Likelihood flat along a ridge | b and σ with only 1 item | After scaling the Hessian to a unit diagonal, the smallest eigenvalue < 1e−4 (the correlation of the estimates is almost ±1). Measured: unidentified 1.5e−5; collinear but identified regression (r = 0.9988) 1.3e−3 |

`NA` values in scalar responses are skipped (ML under missing at random, the same as FIML for the responses). The result is identical to deleting the NAs first and writing the model in long format. A missing value that other nodes depend on (a missing covariate or mediator) is integrated out when the variable is modeled (`x[i] ~ dnorm(mx, sd = sx)`), passed as data with its `NA`s, and put in `random` or `sr`: only the missing elements become latent, and the observed ones stay data. For a normal covariate in a linear model this is exact and equals FIML with `fixed.x = FALSE` in lavaan. Other patterns stop with a message instead of giving an `NA` objective: an `NA` in an unmodeled covariate, a partly missing `dmnorm` row, or a missing value with dependents whose variable is in no layer.

Censored data use JAGS's `dinterval`: `y[i] ~ dnorm(mu[i], sd = s)` with `c[i] ~ dinterval(y[i], cut[1:K])`, where `y` is `NA` for the censored rows and `c` gives their interval. Those rows contribute log(F(upper) − F(lower)) (left, right and interval censoring; the distributions of `T()`). This equals `survival::survreg()` and Mplus `CENSORED ARE`.

`jaba_fit_indices(fit, y = Y)` gives AIC, BIC and the sample-size adjusted BIC, and, for continuous outcomes `Y`, the chi-square against the saturated model (fitted by EM when `Y` has missing values), CFI, TLI and RMSEA with its 90% interval. With covariates the model conditions on (`x = X`), the saturated model is the regression of `Y` on `X`, as in Mplus. On the Mplus examples 3.11, 5.1, 6.1 and 11.1 every index equals the Mplus output; SRMR is not computed.

`dbern(ilogit(eta))` and `dbin(ilogit(eta), n)` are automatically computed on the logit scale (`RTMB::dbinom_robust`). Reason: when eta is larger than about 37, ilogit equals 1 in double precision, log(1 − p) for y = 0 becomes −Inf, and the `sr` grid sum then turns it into NaN. In a stress test of a crossed 2PL, this happened once when a was estimated at about 7. This rewrite also covers user-written `p[i] <- ilogit(eta[i])` (as long as every declaration of `p` has this form). Hand-written logistic functions are recognized too: `1 / (1 + exp(-E))`, `1 / (1 + exp(E))` and `exp(E) / (1 + exp(E))` become `ilogit()`.

The probit and complementary log-log links get the same treatment. `dbern(phi(eta))` (also `iprobit`) uses log Φ(eta) and log Φ(−eta) from RTMB's `pnorm(log.p = TRUE)`, which is accurate at eta = −40. `dbern(icloglog(eta))` uses log(1 − p) = −exp(eta) and log p = log(1 − exp(−exp(eta))) via `logspace_sub`. Both also apply to `dbin` and to deterministic nodes such as `p[i] <- icloglog(eta[i])`. In a test (n = 200), the rewritten forms equal the literal forms to 1e−10 at moderate eta, stay finite at a slope of 30 where the literal forms give Inf, and the cloglog estimates match `glm(family = binomial("cloglog"))` to 2e−6.

For the same reason, `exp` is also computed on the log scale (for |eta| > 709, exp overflows or becomes 0):
- `dpois(exp(eta))` and `log(lambda[i]) <- eta[i]` are changed to `dpois_log`, which takes log λ directly.
- The softmax form `p[k] <- e[k] / sum(e[1:K])` (with `e[k] <- exp(...)`) is changed to store log p and normalize with logsumexp. This applies to `dcat(p[1:K])` and to the class probabilities of `marginalize`.
- `log(exp(E))` is simplified to E.
- In a test: at moderate eta, the rewritten form agrees with the original to 1e−10. The original form becomes NaN at log a = 5 (Poisson) and 7 (softmax); after the rewrite it is finite.

`jaba_ml()` suppresses the "NA/NaN function evaluation" warnings from `nlminb` and records their count in `fit$n_nan_eval`. These warnings come from the optimizer trying points outside the parameter space mid-run (for example a covariance matrix that is not positive definite). `nlminb` shrinks the step and backs off on its own, and the result is not affected (the PoliticalDemocracy SEM still matches lavaan's −logLik 1548.818). The final convergence code and gradient are checked as usual.

### Scale: which outputs `log_par` affects

| Output | Scale |
|---|---|
| `jaba_values(fit)` | Original scale (a, not log a) |
| `coef(fit)`, `est`/`se` in `summary(fit)`, `fit$par` | The scale of `model$obj$par`, with names labeled `log(a)`; `summary()` also gives `par_orig`/`est_orig`/`se_orig` on the original scale (labeled `a`, SE by the delta method) |
| `summary(fit, scale = "original")` | Original scale, one row per element of the BUGS code |
| Summaries of `jaba_elgm()`/`jaba_mcmc()`, `jaba_draws()`, values received by `f` in `jaba_moment()` | The scale of `model$obj$par`: `log_par` variables are log values, labelled `log(a)`. `summary(x, scale = "original")` and `jaba_moment(x, f, values = TRUE)` use the original scale |
| `lower`, `upper` | The scale of `model$obj$par` |

For positive priors (`dgamma` and so on) without `log_par`, the outer-layer lower bound is 1e−8; the bounds of `dunif(min, max)` are taken from min and max. A prior like `dgamma(0.001, 0.001)` has 97.6% of its mass below 1e−8, so in this case the posterior and log p(y) amount to using a truncated prior. The likelihood over that region is usually negligible, but be aware of it. Using `log_par` removes the truncation. Under improper priors such as `dflat` and `dhalfflat`, log p(y) has no meaning.

With `bayes = TRUE`, adding `log_par` or not changes the posterior mode. The Jacobian makes the objective function the posterior of log a, so the MAP from `jaba_ml()` is the mode of log a, not the mode of a. Posterior means and quantiles are not affected, apart from the transformation.

### Ordinal data: `dordlogit`

`y[i] ~ dordlogit(eta[i], cut[1:K])` is the ordered (cumulative) logit, P(y ≥ k + 1) = ilogit(eta − cut[k]), with y coded 1, …, K + 1. It is computed on the log scale, so far quadrature points give no NaN, and it is one vectorized line instead of K + 1 nodes per observation. Per-item cut points are written `cut[item[i], 1:K]`; the GRM is `dordlogit(a[j] * theta[i], b[j, 1:K])`. Cut points without a prior get an ordered default (the first ~ N(0, 10), then positive gaps ~ Exp(1)). Against `ordinal::clm()` and `clmm(nAGQ = 20)` the log-likelihoods agree to 1e-6. On the PISA GRM (4,838 students in schools), the model has 58,000 nodes instead of 203,000, fits in 3 minutes, matches the RTMB version to 3e-6, and `summary()` no longer runs out of memory.

### `dcat_sum_one`: skipping the dcat normalization

The log density of a data node `y[i] ~ dcat(p[i, 1:K])` is by default `log p[i, y_i] − log Σ_k p[i, k]`. If the BUGS code already makes the probabilities sum to 1 (for example, an ordinal model written as differences of cumulative probabilities), you can set `jaba(..., dcat_sum_one = TRUE)` to drop the second term. If you turn this option on when the probabilities do not sum to 1, the objective function is wrong, and jaba does not check. The index node of `marginalize` is always normalized.

k23 (Kruschke movie ratings, ordinal probit, 7 categories):

| Model | −logLik (same for both) | Per fn+gr (default → sum_one) | Estimation time |
|---|---|---|---|
| Outer layer only | 158.86887 | 0.03 → 0.03 ms | 0.002 → 0.001 s |
| Decade Laplace | 166.07041 | 0.83 → 0.57 ms | 0.048 → 0.015 s |
| Decade SR | 166.07040 | 0.40 → 0.17 ms | 0.028 → 0.012 s |
| Decade Laplace + year | 158.86887 | 0.90 → 0.57 ms | 0.037 → 0.022 s |

All times are very short; only their relative sizes are meaningful.

## Theoretical basis

- **ELGM**: Stringer, Brown & Stafford (2023, *JCGS* 32(1), 84–98). Laplace in the inner layer, AGHQ over low-dimensional hyperparameters in the outer layer. The "approximate Bayesian" in jaba refers to this outer layer.
- **SR inside RTMB**: Cahill, Thorson & Kristensen (2026, arXiv:2609.13333, preprint, not peer reviewed). As stated in the abstract: automatically simplify and marginalize discrete latent variables, then estimate together with AD and Laplace. jaba's `sr` and `marginalize` belong to this line.
- **Statistical source of SR**: Ogden (2015).
- **Swapping integration rules block by block**: Hamasha (2026, *MethodsX*) is a parallel approach from the same period.

Sources of each component (volumes and issues checked against Crossref/arXiv on 2026-12-03):

- **RTMB/TMB**: Kristensen, Nielsen, Berg, Skaug & Bell (2016, *JSS* 70(5)), doi:10.18637/jss.v070.i05. Automatic differentiation and the inner Laplace.
- **nimble** (jaba follows its standardized parameter names; it parsed BUGS for jaba up to 0.4.2; its results for the test models are saved in `tests/testthat/testdata`, so the tests do not need it): de Valpine, Turek, Paciorek, Anderson-Bergman, Temple Lang & Bodik (2017, *JCGS* 26(2), 403–413), doi:10.1080/10618600.2016.1172487.
- **blavaan** (source of `blavaan2bugs()`): Merkle & Rosseel (2018, *JSS* 85(4)), doi:10.18637/jss.v085.i04.
- **aghq package** (outer quadrature of `jaba_elgm()`): Stringer (2021, arXiv:2101.04468, preprint).
- **Sparse grid** (`grid = "sparse"`): Heiss & Winschel (2008, *Journal of Econometrics* 144(1), 62–80), doi:10.1016/j.jeconom.2007.12.004. Smolyak-type sparse grids used for likelihood integration; the grid is built by the mvQuad package.
- **tmbstan** (`jaba_mcmc(method = "stan")`, including `laplace = TRUE`): Monnahan & Kristensen (2018, *PLOS ONE* 13(5), e0197954), doi:10.1371/journal.pone.0197954.
- **MCMC outer layer with approximate inner layer** (MH and Gibbs in `jaba_mcmc()`): Gómez-Rubio & Rue (2018, *Statistics and Computing*), MCMC-INLA. Volume and issue not yet checked.
- **SIR** (`jaba_draws()`): the sampling–importance resampling of Rubin (1988), in *Bayesian Statistics 3*; the book chapter has no DOI, and the page numbers are not yet checked.

Honest notes:

- `jaba_ml()` is ML, not Bayesian. With `bayes = TRUE`, `jaba_ml()` gives the posterior mode (MAP), found on the scale of `model$obj$par` (see "Scale" above). For standard errors use `summary(fit)`.
- jaba's AGHQ uses the aghq package for quadrature over the outer layer, and RTMB handles the inner layer. This is the same division of labor as in ELGM. jaba does not call `aghq::marginal_laplace_tmb()`, so it produces no posterior draws of the random effects. For the posterior of the random effects, use `jaba_mcmc(method = "stan", laplace = FALSE)`.
- The AGHQ product grid has kᵈ points, so it suits only models with few outer-layer parameters. With many outer-layer parameters (for example the blavaan CFA, d = 30), use the sparse grid, EB, or EB plus SIR.

## Examples

```r
library(jaba)   # BUGS code is written inside quote({ ... })

y <- as.matrix(mirt::expand.table(mirt::LSAT7))   # 1000 persons × 5 items
code <- quote({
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
  inits = list(a = rep(1, ncol(y)), b = rep(0, ncol(y))),   # theta starts at 0 when no starting value is given
  fixed = c("a", "b"), sr = "theta", log_par = "a", sr_grid = seq(-7, 7, 0.1))   # 0.1: matches the number of points in mirt
fit <- jaba_ml(mod)   # -logLik 2658.805
jaba_values(fit)      # a and b on the original scale
summary(fit)          # standard errors
```

blavaan:

```r
spec <- blavaan2bugs("visual =~ x1 + x2 + x3
                      textual =~ x4 + x5 + x6
                      speed =~ x7 + x8 + x9",
  data = lavaan::HolzingerSwineford1939, fun = "bcfa")
fit <- jaba_ml(jaba(spec))
coef(fit)   # lavaan parameter names: variances (not precisions), residual covariances
```

BUGS/JAGS model text works too, as a string or a file path. JAGS truncation (`T(0,)`) is
rewritten to `T(ddist(...), lo, hi)`, and the density is divided by F(U) − F(L) (`dnorm`, `dlnorm`, `dlogis`, `dgamma`,
`dexp`, `dweib`, `dbeta`; `dt` only as a half-t at its location). Constant bounds also become parameter bounds:

```r
mod <- jaba("model.bug", data = ..., constants = ..., inits = ..., fixed = ...)
```

Densities that BUGS does not have are built in:

- `y ~ dordlogit(eta, cut[1:K])`: the ordered logit (see "Ordinal data" below).
- `y ~ dordprobit(eta, cut[1:K])`: the ordered probit, P(y ≥ k + 1) = Φ(eta − cut[k]); otherwise the same as `dordlogit`.
- `s ~ dpc_sd(u, alpha)`, `tau ~ dpc_prec(u, alpha)`: PC priors for a standard deviation or a precision with P(SD > u) = alpha (the defaults when no prior is written).

- `y ~ dshash(mu, sigma, nu, tau)`: the sinh-arcsinh distribution (Jones & Pewsey 2009), equal to gamlss's `SHASHo`. `nu` sets the skewness and `tau` the tails (`tau < 1` heavier than normal). Its CDF is available, so `T()` and `dinterval` censoring work.
- `y ~ dald(mu, sigma, tau)`: the asymmetric Laplace distribution, whose location `mu` is the `tau` quantile. It is the likelihood of Bayesian quantile regression (Yu & Moyeed 2001). The density has a kink at `y = mu`. Under ML, the location estimate minimizes the check loss, as `quantreg::rq()` does, but the objective has corners there. With `bayes = TRUE`, use `jaba_mcmc()`.

Adaptive quadrature for `sr`: `jaba(..., sr = c("z1", "z2"), sr_adaptive = 10)` replaces the fixed `sr_grid` by adaptive Gauss–Hermite quadrature with 10 points per dimension. `jaba_ml()` centers each unit's grid at its posterior mode under the starting values, scales it by the posterior covariance there, and fits; the centers are then moved to the modes under the new estimates and the fit repeated until the log-likelihood changes by less than 1e-6 (usually 3–4 rounds, kept in `fit$adaptive_path`). An earlier version started from a Laplace fit, which diverged for the 2PL on LSAT6 (slopes to 1e45); starting from the starting values gives mirt's −2466.653 there. The gain is largest with two or more `sr` dimensions per unit, where the fixed grid must be fine because each unit's posterior is narrow: on Mplus UG 6.6 the total time fell from 17.7 s to 5.5 s (log-likelihood −3446.3442 against −3446.3445 for a 70 × 70 grid), on 10.1 (two-level mixture) from 30 s to 3 s, and on 5.13 (LMS) from 90 s to 14 s, with the same log-likelihoods. `random` variables stay in the Laplace layer. With one point per dimension (`sr_adaptive = 1`) `jaba_ml()` fits the Laplace approximation itself: with centers fixed within a round, one point gives a different and wrong estimate (a random-effect SD of 12.3 against 1.80 from `glmer`). A warning says when the centers have not settled after 10 rounds. In 0.7.0 `|> quadrature()` in `jaba_model()` is always adaptive. With the structured Laplace layer, each person's grid is centred and scaled at the posterior mean and SD of theta given the Laplace-layer mode (moment centring), and `jaba_elgm()` re-centres it at every outer node without retaping. Otherwise `jaba_elgm()` and `jaba_mcmc()` re-centre at the posterior mode for each value of the outer parameters.

Case-wise results: `jaba_casewise(fit, q = 7)` splits the marginal log-likelihood into one term per independent unit and differentiates each term with respect to the outer parameters. A unit is the smallest group of latent variables (`random`, `sr`, `marginalize`) that the data connect: the persons when each person has a theta, the schools when students are nested in schools. Each unit's integral uses adaptive Gauss–Hermite quadrature, centered at the unit's Laplace mode and scaled by its posterior covariance; `q = 1` is the Laplace approximation. The result holds the per-unit log-likelihoods, the scores, the EAPs and posterior SDs of the latent variables, and the individual parameter contributions (IPC, `par + n H^{-1} score_i`). `jaba_ipcr(fit, covariates)` regresses the IPCs on unit covariates (IPC regression, Arnold et al., 2020). Checks: for a 2PL the scores and EAPs equal `mirt::estfun()` and `mirt::fscores()` (differences below 1e-5); for a random-intercept model and a latent class model the per-unit log-likelihoods and scores equal the closed forms; in the Poisson growth model of Mplus UG 6.6 (two latent variables per person) the per-person terms sum to the fitted log-likelihood with q = 15. Latent variables with `map`, and units with many latent dimensions at large `q` (the grid has `q^d` points), are not supported.

Exploratory factor analysis: fit the model with any identified unrotated loading matrix, for example zeros above the diagonal (`lam[1, 2] <- 0`, ...) and independent standard normal factors. Then rotate it with `jaba_rotate(fit, "lam", resid_sd = "s", method = "geomin")`. The likelihood does not depend on the rotation, so the fit and its indices equal Mplus `TYPE = EFA`. The rotation uses GPArotation, with random starts and Mplus's geomin epsilon. Its standard errors use the delta method: a numerical Jacobian of the rotated solution, restarted from the solution's own rotation, times the observed-information covariance. On Mplus UG 4.1 (3 factors) the loadings, factor correlations, residual variances and all their SEs equal Mplus to the third decimal. On Holzinger–Swineford they equal `lavaan::efa(information = "observed")`. Not tested yet: categorical EFA (factors in `sr`) and ESEM (target rotation, which needs a target matrix that `jaba_rotate()` does not pass on yet).

Cox regression is written as the counting-process Poisson model of the BUGS *Leuk* example. It has one row per person and event time in the risk set, `dn[r] ~ dpois(exp(b * x[id[r]] + lh[k[r]]))`, with the log baseline hazard increments `lh` in `fixed`. The estimates of `b` and their SEs equal `survival::coxph(ties = "breslow")`. The maximized log-likelihood is the partial log-likelihood + Σ d_k log d_k − D. A frailty term goes in `random`.

Comparison tutorials against other packages (tppcm/TAM, birtRcpp, birt, kits, GDINA, mclust and
lcmm, 25 examples of the Mplus User's Guide), with estimates, standard errors and time, and the
three-layer TPPCM with random item parameters, are in [`tutorials/`](tutorials/README.md).

Full scripts are in `inst/examples/`:

| File | Content |
|---|---|
| `01_2pl_lsat7.R` | 2PL; θ by SR |
| `02_lca_marginalize.R` | Latent classes; exact sum over `cls[i] ~ dcat()` |
| `03_blavaan_cfa.R` | blavaan CFA, compared with lavaan |
| `04_blavaan_sem.R` | blavaan SEM with equality constraints and residual covariances, compared with lavaan |
| `05_seeds_bayes.R` | Seeds (BUGS Vol. I): EB, AGHQ k = 3, tmbstan (the k = 5 in the validation table below comes from the L5 tests) |
| `06_blavaan_cfa_bayes.R` | Bayesian blavaan CFA: EB, EB+SIR, sparse-grid AGHQ, compared with blavaan's JAGS MCMC (same code and priors) |

## Validation (2026-12-03)

| Example | Reference | −logLik difference | Parameter difference |
|---|---|---|---|
| LSAT7 2PL (SR, 140 midpoints) | mirt 1.47 (141 points, ±7) | about 4e−7 | a, b < 1e−4 |
| HS CFA (`blavaan2bugs`) | lavaan 0.7.2 | < 1e−8 | 30 free parameters ≤ 2.1e−6 |
| PoliticalDemocracy SEM (two-stage start) | lavaan | Same to 3 printed decimals (1548.818); L5 test relative tolerance 1e−8 | Largest 1.2e−4 (residual covariance y2~~y4); fit takes about 140 seconds |

Bayesian outer layer (Seeds, outer layer d = 5: α0, α1, α2, α12, log τ; posterior SDs):

| Method | α0 | α1 | α2 | α12 | log τ | Time |
|---|---|---|---|---|---|---|
| EB (k = 1) | 0.167 | 0.278 | 0.237 | 0.385 | 0.92 | 0.03 s |
| AGHQ k = 5 | 0.188 | 0.308 | 0.267 | 0.427 | 1.13 | 5.7 s |
| AGHQ k = 5 + SIR sampling | 0.189 | 0.306 | 0.267 | 0.428 | 1.29 | |
| tmbstan, `laplace = TRUE` (same posterior as EB/AGHQ) | 0.193 | 0.314 | 0.276 | 0.441 | 1.30 | 97 s |
| tmbstan, `laplace = FALSE` (b also sampled) | 0.194 | 0.312 | 0.276 | 0.435 | 1.25 | 5.3 s |

How to read it:

- **The inner Laplace is accurate here.** The two tmbstan results are very close.
- **The gap comes mainly from the number of outer quadrature points.** Under the gamma(0.001, 0.001) prior, log τ has a long tail that k = 5 misses, and SIR recovers it.
- **EB SDs are 10–30% too small**, in the same direction as the author's experience with other RTMB models.

Bayesian blavaan CFA (HS, outer layer d = 30, blavaan's default priors; `06_blavaan_cfa_bayes.R`). The reference is blavaan's JAGS MCMC run on the same code (3 chains × 5000, about 70 seconds):

| Method | Time | Mean difference / JAGS posterior SD (max) | SD ratio (range) |
|---|---|---|---|
| EB (Gaussian approximation) | 1 s | 0.67 (speed ~~ speed) | 0.81–1.11 |
| EB+SIR (10000 proposals, ESS about 800) | about 1 min (including conversion to lavaan parameters) | 0.17 | 0.90–1.06 |
| Sparse-grid AGHQ, level 3 (1,891 points) | 2.3 s; moments converted to lavaan parameters take about 20 s | 0.09 | 0.65–1.03 |

(`06_blavaan_cfa_bayes.R`, 2026-12-03.)

- EB is most biased for the speed factor (the loading of x9 and the factor variance), because the posteriors of these parameters are skewed. After the SIR correction, the remaining differences are on the order of Monte Carlo error.
- The sparse grid gives the most accurate means, with no sampling error; but it underestimates the SDs of skewed parameters (lowest 0.65 of JAGS, for a loading of the speed factor). A level-3 sparse grid is exact only for low-degree polynomials in u, so it cannot capture the second moments of skewed parameters. Recommendation: take means and log p(y) from the sparse grid, and intervals from SIR.
- log p(y): EB −3858.105, sparse grid −3858.112.

Another set of validations from development is in the author's development directory (`nella/comparison/bugs_rtmb/`, not shipped with the package):

- 28 BUGS examples from 6 books, compared with each book's ports;
- marginalization: LCA, DINA (compared with CDM), LGMM;
- fair timing.

## Tests

`tests/testthat` is layered following rtmb-testing:

| Layer | Content |
|---|---|
| L1 Structure | Objective function is finite, number of parameters, rows of `post_class` sum to 1 |
| L2 Derivatives | AD gradient vs numDeriv (SR layer, marginalization layer); Jacobian of `pd_par` vs numerical Jacobian (2 × 2 Wishart, 1e−8); inverse, derivative and Jacobian of the bound transformations; `bayes = TRUE` adds the priors |
| L3 Integration | SR vs direct sum over the midpoint grid (1e−10), marginalization vs class-by-class sum (1e−10), difference between Laplace and SR for θ; conjugate normal mean: AGHQ and EB posterior mean, SD and log p(y) vs closed form (1e−6); three-dimensional normal regression: sparse-grid AGHQ mean, SD, second moments and log p(y) vs closed form (1e−6); upper bound on the number of sparse-grid points vs mvQuad |
| L4 Reference values | mirt 2PL, lavaan CFA; reference values frozen in `testdata/reference.rds`, generated by `testdata/make_reference.R` |
| L5 | PoliticalDemocracy SEM (about 2–3 min); Seeds AGHQ k = 5 and SIR vs tmbstan (about 20 s); runs only when `JABA_TEST_LEVEL=5` |

```sh
Rscript -e 'testthat::test_local(".")'
JABA_TEST_LEVEL=5 Rscript -e 'testthat::test_local(".")'
```

## Known limitations

- **Ordinal indicators are not supported.** In blavaan only the Stan target supports ordinal indicators, not the JAGS export, so `blavaan2bugs()` handles only continuous indicators.
- **Residual covariances have a non-differentiable point.** blavaan writes residual covariances with phantom variables: ρ = −1 + 2·parvec, loading sign(ρ)·sqrt(|ρ|θ). This is not differentiable at ρ = 0, and the default start is exactly at ρ = 0. For such models `jaba_ml()` automatically uses a two-stage start:
  1. Fix ρ at 1e−4 and estimate the other parameters.
  2. Use 0.8 times the residual correlation at the Laplace mode as the start for ρ, then estimate all parameters.
- **`marginalize` takes one discrete variable**: either `z[i] ~ dcat()`, or K binary attributes `alpha[i, k] ~ dbern()` summed jointly over 2^K profiles (K <= 12). Two separate discrete variables per unit (for example a class and an attribute) are not supported; write them as one `dcat()` over the combined states.
- **No Laplace variable inside a marginalized block.** If a `random` variable enters the declarations summed over the classes (for example the random intercept and slope of a growth mixture model), its integrand is a mixture with several modes and the Laplace approximation is wrong without warning (in a test, −logLik was 170 too large). jaba stops with an error. Put the variable in `sr` (exact, but each unit's grid is evaluated once per class), or integrate it analytically: for Gaussian outcomes, write `y[i, 1:T] ~ dmnorm(m[z[i], 1:T], cov = V[1:T, 1:T])` with the implied covariance, as lcmm does.
- **Start of the Bayesian outer layer.** `jaba_elgm()`/`jaba_mcmc()` by default first run `jaba_ml()` (two-stage when blavaan has residual covariances), then find the mode again on the u scale.
- **With a Laplace layer, the outer Hessian uses numerical differences of the AD gradient** (in both `summary()` and AGHQ), because TMB has no Hessian for the Laplace approximation. Each parameter needs a step search first, about 4d to 2(max_shrink + 1)d gradient evaluations, which is slow when the outer d is large. Without a Laplace layer the Hessian is exact AD.
- **Links rewritten to stable scales:** `ilogit` (and hand-written logistic), `phi`/`iprobit`, `icloglog`, `exp` and softmax. Other nonlinear expressions are computed literally, and extreme values may overflow.
- **Build time.** jaba reads the BUGS code itself; up to 0.4.2 nimble parsed it, which dominated the build time of large models (TPPCM with 2400 persons: 6.8 seconds). Over the full test suite, parsing took 2.7 seconds with jaba's reader against 181 seconds with nimble. When model building takes more than 10 seconds, the grid range check in `jaba_ml()` looks only at the prior; for a full check set `check_grid = TRUE`.
- **Taping time grows with the number of nodes.** Declarations that refer to themselves (for example a cumulative sum over categories, `eta[p, i, k] <- eta[p, i, k - 1] + ...`) are vectorized level by level, with one line per dependency depth; above 100 levels (for example a long time series) they fall back to one loop per row. Code with one loop per row (for example `dmnorm` with different parameters per row) cannot be fully vectorized.

## Possible future work

- Posterior of the random effects (deferred, decided on 2026-12-03): at each outer grid point of AGHQ, store the inner mode and Hessian (for SR, store the grid weights), and sum them with the outer weights into a Gaussian mixture, as in INLA/ELGM. For now, for the posterior of the random effects, use `jaba_mcmc(method = "stan", laplace = FALSE)`.

## License

jaba is free software under the GNU General Public License, version 3 or later (GPL (>= 3)); see [LICENSE.md](LICENSE.md). Copyright (C) 2026 Jie-Wen Tsai.

jaba calls, but does not include, RTMB (GPL (>= 2)) and TMB (GPL-2).
