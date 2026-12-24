# jaba

English | [繁體中文](README.zh-TW.md)

jaba reads a model written with `jaba_model()`, decides how each block of parameters is updated, and runs a Gibbs sampler and an ECM algorithm from that one plan. You write the model. You do not derive the full conditional distributions by hand.

Version: 0.10.0. See [NEWS.md](NEWS.md) for the changes in each version.

Status: under development. The interface may still change, the package is not on CRAN, and there is no paper describing it yet. Results checked against other software are under [Verified results](#verified-results), and the limits under [Known limitations](#known-limitations).

## Terms

jaba has its own words for a few textbook things. This README uses them as follows.

| Word here | Textbook term |
|---|---|
| declaration | One statement of the model: a prior (`b ~ normal(0, 1.5, dim = J)`) or a likelihood (`y ~ bernoulli(...)`) |
| block | The parameters of one declared variable, updated together (all item slopes `a`, for example): a block of a blocked Gibbs sampler |
| child declaration | A statement that reads the block, so a factor of its full conditional distribution |
| plan, update | The form of the full conditional chosen for each block: a conjugate draw (normal, gamma, ...) or Metropolis–Hastings (MH) |
| augmentation variable | The auxiliary variable of data augmentation: Pólya–Gamma for a logit link, the latent normal response of Albert and Chib for a probit link |
| sweep | One Gibbs iteration over all blocks |
| `quadrature()` variable, integrated variable | A continuous latent variable or random effect that is integrated out numerically: theta in IRT, the factors in CFA, the random effects of a mixed model |
| `enumerate()` variable | A discrete latent variable that is summed out: the class of a latent class or mixture model |
| node | Quadrature point |
| unit | The level that carries the latent variable: a person, a subject, a cluster |
| `prior = "ml"` | Marginal maximum likelihood (MML), the estimator of mirt, lavaan and lme4 |
| `prior = "map"` | Posterior mode (Bayes modal estimation): the priors of the parameters stay in the objective |
| ECM, CM step | Expectation conditional maximization: EM whose M step is one conditional maximization per block |
| `eap`, `psd` | Posterior mean (EAP score) and posterior SD of a person's latent value |
| `collapse` | In `cond_ecm()`: persons with the same response pattern are computed once. In `cond_gibbs()`: a collapsed sampler, which draws the parameters with the latent variable integrated out |
| step, callback, `ctx` | The words of the luz package: a named part of one iteration, a function called at a fixed point of the loop, and the object that holds the current state |
| outer layer (table of related packages) | The parameters left after the latent variables are integrated out: item parameters, fixed effects, variance components |
| functional model (table of related packages) | A model given as a list of R functions (the parameters and the log joint density) |

## Installation

R 4.4 or later and a C++ compiler (Rtools on Windows). Install jaba.ir (the model language) and libjaba (the C++ headers) first.

```r
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba.ir")
remotes::install_github("jiewenTsai/libjaba")
remotes::install_local("jaba")          # the folder of this package
```

Some tests use pgladder and birtRcpp. Install them too to run those tests. Without them the tests are skipped.

## Related packages

| Package | What it does |
|---|---|
| jaba.ir | The model language `jaba_model()`, the graph intermediate representation, the transforms and the declaration-level graph plan. Every other package reads it |
| jaba.rtmb | The RTMB engine: each unknown gets its own integration method (quadrature, grid, sum, Laplace); the outer layer is fitted by ML, ELGM or MCMC |
| jaba.torch | The R torch engine. Writes a model as a lumos functional model: MML, MAP, Laplace, variational inference and sampling |
| lumos | Float64 torch primitives, bijectors, quadrature and batched engines under jaba.torch |
| jaba | This package. Conditional updates planned from the graph: Gibbs sampling and ECM, with a C++ core |
| jaba.code | Writes a jaba model's sampler or ECM as plain R code; the message graph and the rules can be edited |
| libjaba | Header-only C++ core (Polya-Gamma, truncated normal, ordinal responses, elementary symmetric functions) that jaba links to |

## Quick start

This block runs as it is. The data are a simulated 2PL (200 persons, 8 items) in long format, one row per response.

```r
library(jaba.ir)
library(jaba)

set.seed(1)
N <- 200
J <- 8
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)
theta <- rnorm(N)
a <- runif(J, 0.7, 1.5)
b <- rnorm(J)
y <- rbinom(N * J, 1, plogis(a[item] * (theta[person] - b[item])))
data <- list(y = y, person = person, item = item, N = N, J = J)

model <- jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})

cm <- cond_model(model, data)
plan <- cond_plan(cm)
plan
#> jaba plan: one block per variable
#>  block   n     support  children update
#>      a   8    (0, Inf) y (logit) normal
#>      b   8 (-Inf, Inf) y (logit) normal
#>  theta 200 (-Inf, Inf) y (logit) normal

fit_ecm <- cond_ecm(cm, plan, prior = "ml")     # marginal maximum likelihood
fit_ecm
#> jaba ECM (ml): 50 iterations, converged = TRUE, objective = -886.215890
#> SQUAREM: 99 ECM steps, 41 of 49 extrapolations accepted
#> E-step on 80 response patterns of 200 persons
print(summary(fit_ecm), digits = 3)             # estimates, standard errors, Wald intervals
#>     par estimate    se   lower  upper
#> 1  a[1]    1.383 0.486  0.4299  2.337
#> 2  a[2]    0.371 0.280 -0.1776  0.920
#> 3  a[3]    1.538 0.370  0.8135  2.262
#> 4  a[4]    2.125 0.567  1.0134  3.236
#> 5  a[5]    1.014 0.257  0.5101  1.519
#> 6  a[6]    0.901 0.250  0.4107  1.392
#> 7  a[7]    0.891 0.241  0.4182  1.364
#> 8  a[8]    1.359 0.320  0.7312  1.987
#> 9  b[1]   -1.968 0.464 -2.8775 -1.059
#> 10 b[2]    5.510 3.995 -2.3194 13.339
#> 11 b[3]    0.551 0.154  0.2500  0.853
#> 12 b[4]    0.272 0.119  0.0384  0.505
#> 13 b[5]    0.190 0.174 -0.1506  0.530
#> 14 b[6]    0.526 0.217  0.1002  0.952
#> 15 b[7]   -0.134 0.188 -0.5024  0.234
#> 16 b[8]    0.526 0.162  0.2076  0.844
logLik(fit_ecm)
#> 'log Lik.' -886.2159 (df=16)
AIC(fit_ecm)
#> [1] 1804.432

fit_gibbs <- cond_gibbs(cm, plan, n_iter = 2000, n_burn = 1000)
print(head(summary(fit_gibbs), 4), digits = 3)  # posterior mean, SD, quantiles, ess, rhat
#>    par  mean    sd  q2.5  q50 q97.5 ess rhat
#> 1 a[1] 1.410 0.329 0.846 1.38  2.11 124 1.01
#> 2 a[2] 0.773 0.193 0.445 0.75  1.20 126 1.00
#> 3 a[3] 1.398 0.282 0.885 1.38  1.97 333 1.00
#> 4 a[4] 1.585 0.315 1.012 1.57  2.25 205 1.01
```

A `cond_ecm()` fit has `coef()`, `vcov()`, `confint()`, `logLik()`, `nobs()`, `AIC()`, `BIC()` and `summary()`. `prior = "map"` (the default) finds a posterior mode, not the maximum of the likelihood. `logLik()` then gives the log-likelihood at the mode, and `AIC()` and `BIC()` are `NA`. Use `prior = "ml"` to compare models.

```r
fit_map <- cond_ecm(cm, plan)                   # prior = "map"
AIC(fit_map)
#> [1] NA
```

### More than one chain

`cond_gibbs()` runs one chain by default. The `rhat` of `summary()` then compares the first half of that chain with the second half. It shows a chain that is still drifting. It cannot show a chain that is stuck in one of several modes. To check for that, run several chains with `chains` and give each chain its own starting values.

```r
fit_4 <- cond_gibbs(cm, plan, n_iter = 2000, n_burn = 1000, chains = 4)   # same starting values, different random numbers
max(summary(fit_4)$rhat)
#> [1] 1.014267
```

With several chains, each chain is split in two and `rhat` compares all the halves. The example below is a latent class model with 2 classes (200 persons, 6 items). The two chains start from values with the class labels swapped.

```r
set.seed(1)
N <- 200
J <- 6
K <- 2
p_true <- matrix(runif(J * K), J, K)
p_true[, 1] <- seq(0.15, 0.35, length.out = J)
p_true[, 2] <- seq(0.85, 0.65, length.out = J)
cls_true <- sample(K, N, replace = TRUE, prob = c(0.6, 0.4))
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)
lca_data <- list(y = rbinom(N * J, 1, p_true[cbind(item, cls_true[person])]),
  person = person, item = item, N = N, J = J, K = K)

lca <- jaba_model({
  w ~ dirichlet(rep(1, K))
  p ~ beta(1, 1, dim = c(J, K))
  cls ~ categorical(w, dim = N) |> enumerate()
  y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)
})
cm_lca <- cond_model(lca, lca_data)

init_1 <- cm_lca$values
init_1$p <- matrix(rep(c(0.2, 0.8), each = J), J, K)
init_2 <- cm_lca$values
init_2$p <- matrix(rep(c(0.8, 0.2), each = J), J, K)

set.seed(1)
one <- cond_gibbs(cm_lca, n_iter = 1000, n_burn = 500, init = init_1, monitor = c("w", "p"))
max(summary(one)$rhat)
#> [1] 1.002416
two <- cond_gibbs(cm_lca, n_iter = 1000, n_burn = 500, init = list(init_1, init_2),
  monitor = c("w", "p"), chains = 2)
max(summary(two)$rhat)
#> [1] 8.974446
```

One chain gives a largest `rhat` of 1.002. The two chains together give 8.974. Neither `rhat` nor `ess` is rank-normalized (they equal `posterior::rhat_basic()`, not `posterior::rhat()`). The chains run one after another, not in parallel.

## Functions

| Task | Function | What it does |
|---|---|---|
| Build the model | `cond_model()` | Reads the jaba.ir model and the data, checks the observed values and builds the declaration-level graph |
| Plan | `cond_plan()` | One row per block: its support, the declarations that read it, and its update (normal, gamma, discrete, multivariate normal, MH and others) |
| Gibbs sampling | `cond_gibbs()` | Pólya–Gamma augmentation for logit, Albert–Chib for probit, exact draws for conjugate blocks, MH for the rest. `collapse = TRUE` integrates the ability out before sampling |
| ECM | `cond_ecm()` | Marginal maximum likelihood or the posterior mode by Gauss–Hermite quadrature, with SQUAREM acceleration and an exit from saddle points |
| Standard errors and scores | `cond_se()`, `cond_scores()` | Observed information and the delta method. Person scores |
| Conditional maximum likelihood | `cond_model(..., cml = "theta")` | CML and Bayesian CML for the Rasch family |
| Show and change the steps | `cond_setup()`, `set_step()`, `add_step()`, `cond_fit()`, `cond_callback()` | In the manner of luz: the algorithm is a list of named steps. You can replace one step or attach callbacks |
| Checks | `cond_check_conditionals()`, `cond_geweke()`, `cond_check_ecm()`, `cond_check_mixing()`, `cond_check_grid()` | Generic checks that run on any model that can be planned |
| Graphs | `cond_mermaid()`, `cond_dot()`, `plot()` | The DAG of the model, its moral graph or its plan, as Mermaid text, Graphviz DOT text or a base R plot |
| Your own distribution | `cond_distribution()` | Registers a log density of your own |

Two things are in the separate package jaba.code: `cond_code()`, which writes the sampler or the ECM as plain R code that you can read and change, and the message graph and rules (`cond_messages()`, `cond_rules()`).

Supported models: IRT (2PL, probit, PCM, GPCM, GRM, NRM, TPPCM), multiple groups, bifactor, latent class and mixture models, cognitive diagnosis models, CFA, growth curves and SEM, response time models, the Bayesian lasso and spike-and-slab priors. The sections below describe most of them. Multiple groups, bifactor, response time models, the lasso and spike-and-slab priors have no section here; their models are in `tests/testthat/` (`test-start.R`, `test-bifactor.R`, `test-rt.R`, `test-lasso.R`, `test-spikeslab.R`).

## How the planner decides

Each estimated variable is one block. A block gets an exact normal draw (`normal`) when all three conditions hold.

1. Its prior is normal. It may be truncated.
2. Every declaration that reads it has a logit, probit or normal likelihood.
3. It enters the linear predictor linearly and does not enter a scale parameter.

Condition 3 is checked numerically. The planner sets the block to 0, to 1 and to random values, and evaluates the linear predictor each time under two random states of the other variables. The block passes only if the predictor equals `c0 + c1 * x` every time (error below 1e-8). So `a`, `b` and `theta` of the 2PL are all normal blocks, and `s` in `theta / s` is not.

A precision block gets an exact gamma draw (`gamma`). The conditions: the prior is an untruncated `gamma(alpha, beta)`, every declaration that reads the block is a normal (or lognormal) likelihood whose mean does not contain the block, and the precision `1 / sd^2` equals `c * x` with `c` free of the block. Examples are `y ~ normal(mu, 1 / sqrt(tau))` and the hierarchical `beta ~ normal(0, 1 / sqrt(phi))`. This too is checked numerically. The conditional is Gamma(alpha + n / 2, beta + Σ c r² / 2), where r is the response minus the mean.

A variance block gets an exact inverse gamma draw (`invgamma`). The conditions are the same, with the prior `inv_gamma(alpha, beta)` (Stan's parameterization: beta is a scale) and `sd^2 = c * x`, as in `y ~ normal(mu, sqrt(s2))`. The conditional is InvGamma(alpha + n / 2, beta + Σ r² / (2 c)). A standard deviation that is itself the parameter (`sigma ~ half_normal(1)` with `normal(mu, sigma)`) is not conjugate and gets MH.

Every other block gets Metropolis–Hastings (`mh`). The proposals are made on the log or logit scale of the prior's support, with the Jacobian. `cond_gibbs(mh = "rw")` is a random walk with one proposal per element. During burn-in the step size is tuned every 50 sweeps towards an acceptance rate of 0.44. The default, `mh = "newton"`, proposes the elements of a unit together (an item's slope and cutpoints, for example) from a normal approximation whose curvature is learned during burn-in, and uses the random walk in every fifth sweep. With fewer than 200 burn-in sweeps it is the random walk throughout.

The three kinds of child declaration give one formula. For each element of a block, the precision and the linear term are sums over the rows of its child declarations:

| Child declaration | Augmentation variable | Added to the precision | Added to the linear term |
|---|---|---|---|
| logit (Pólya–Gamma) | ω ~ PG(n, η) | ω c1² | c1 (y − n/2 − ω c0) |
| probit (Albert–Chib) | z ~ N(η, 1), truncated | c1² | c1 (z − c0) |
| normal or lognormal | none | c1² / s² | c1 (y − c0) / s² |

Here η = c0 + c1 x, and x is the element of the block that the row reads.

## Models

### Latent class models, mixtures and binary attributes

A categorical variable (with a `categorical(w)` or `bernoulli(p)` prior) is planned as `discrete`. It is drawn by enumeration: each element is set to each of its possible values, the prior plus the log-likelihood of all child declarations is computed, and a value is drawn in proportion. This is the exact conditional, whatever the distributions of the child declarations.

A categorical variable often sits in the index of another parameter, as in `p[item, cls[person]]` or `mu[z]`. Which element of `p` a row reads then depends on the current class. The planner marks such a child declaration as dynamic and recomputes the mapping from the current classes before every update. So `mu` is still a normal block and `s2` is still an inverse gamma block.

Two more conjugate blocks:

- `dirichlet`: `w ~ dirichlet(alpha)`, and every declaration that reads `w` is `categorical(w)`. The conditional is Dirichlet(alpha + the number of units in each class).
- `beta`: `p ~ beta(a, b)` without truncation, and every declaration that reads it is `bernoulli(p = p[...])` or `binomial` with the element itself as the probability (checked numerically). The conditional is Beta(a + successes, b + failures). A probability that is not the element itself, such as `0.2 + 0.6 * g`, gets MH.

Tested models (the latent class model is `lca` above):

```r
# normal mixture
gmm <- jaba_model({
  w ~ dirichlet(rep(2, K))
  mu ~ normal(0, 5, dim = K)
  s2 ~ inv_gamma(3, 2)
  z ~ categorical(w, dim = N) |> enumerate()
  x ~ normal(mu[z], sqrt(s2), observed = TRUE)
})

# binary attributes (the skeleton of DINA, with guessing and slipping fixed)
attributes <- jaba_model({
  pa ~ beta(2, 2, dim = J)
  al ~ bernoulli(pa, dim = c(N, J)) |> enumerate()
  y ~ bernoulli(p = 0.2 + 0.6 * al[person, item], observed = TRUE)
})
```

### CFA and multidimensional theta

A `multi_normal()` variable is planned as `mvnormal`. Each row (each person) is a D-dimensional vector. The declarations that read it may be logit, probit or normal. Each row of such a declaration may read elements of one person only, and the linear predictor must be affine in that person's vector: η = c0 + c′x_i. c may have several nonzero elements, so cross-loadings and multidimensional IRT (a1 θ1 + a2 θ2) are covered. c0 and c are found numerically (the vector is set to 0, then to 1 in one dimension at a time) and then checked at random values. Each person's conditional is multivariate normal with Q_i = P0 + Σ h c c′ and b_i = P0 m + Σ c t, where h and t are the terms of the table for normal blocks.

There are two conjugate blocks for covariance matrices:

- `invwishart`: `Phi ~ inv_wishart(nu, Sigma)`, and every declaration that reads it is `multi_normal(..., cov = Phi)` with a mean free of Phi. The conditional is IW(nu + n, Sigma + Σ (x − m)(x − m)′).
- `wishart`: `P ~ wishart(nu, Sigma)` with `multi_normal(..., prec = P)`. The conditional is W(nu + n, (Sigma⁻¹ + Σ (x − m)(x − m)′)⁻¹).

A tested CFA:

```r
cfa <- jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N)
  y ~ normal(nu[item] + lam[item] * eta[person, fac[item]], sqrt(psi[item]), observed = TRUE)
})
```

The plan: `lam` and `nu` are normal, `psi` is invgamma, `Phi` is invwishart and `eta` is mvnormal.

For maximum likelihood, mark the factors with `|> quadrature()`. The block below fixes the loading of one marker item per factor at 1 (`mk`), as lavaan does, and compares the fit with `lavaan::cfa()`. The data are simulated: 300 persons, 6 items, two factors with correlation 0.5.

```r
set.seed(1)
N <- 300
J <- 6
fac <- rep(1:2, each = 3)                       # items 1 to 3 load on factor 1, items 4 to 6 on factor 2
eta_true <- matrix(rnorm(N * 2), N) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
lam_true <- rep(c(1, 0.8, 1.2), length.out = J)
nu_true <- seq(-0.5, 0.5, length.out = J)
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)
y <- rnorm(N * J, nu_true[item] + lam_true[item] * eta_true[cbind(person, fac[item])], sqrt(0.4))
cfa_data <- list(y = y, person = person, item = item, fac = fac, N = N, J = J,
  zero = c(0, 0), I2 = diag(2), mk = c(1, 0, 0, 1, 0, 0))

cfa_ml <- jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N) |> quadrature()
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) * eta[person, fac[item]],
    sqrt(psi[item]), observed = TRUE)
})
fit_cfa <- cond_ecm(cond_model(cfa_ml, cfa_data), prior = "ml", tol = 1e-9, n_nodes = 5)
sprintf("%.3f", tail(fit_cfa$objective, 1))     # the marginal log-likelihood
#> [1] "-2398.621"

Y <- as.data.frame(matrix(y, N, J, dimnames = list(NULL, paste0("y", 1:6))))
fit_lavaan <- lavaan::cfa("f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6", data = Y, meanstructure = TRUE)
sprintf("%.3f", lavaan::logLik(fit_lavaan))
#> [1] "-2398.621"
round(matrix(fit_cfa$values$Phi, 2), 3)         # factor covariance matrix
#>       [,1]  [,2]
#> [1,] 0.972 0.493
#> [2,] 0.493 1.265
round(lavaan::lavInspect(fit_lavaan, "cov.lv"), 3)
#>       f1    f2
#> f1 0.972      
#> f2 0.493 1.265
```

### Growth curves and SEM

The person intercepts and slopes of a growth curve are written as `b ~ multi_normal(mu, cov = Phi, dim = N)`, with `mu` estimated. `mu` has a normal prior, its child declaration is this `multi_normal()`, and the mean is affine in `mu` (checked numerically). So the conditional of `mu` is jointly normal: Q = prior precision + Σ C_i′ P_i C_i and b = Σ C_i′ P_i (b_i − c0_i). The elements of the block are correlated, so the whole block is drawn at once (Cholesky). When `mu` appears in the covariance, or its prior is truncated, the planner stops with a message.

```r
growth <- jaba_model({
  mu ~ normal(0, 10, dim = 2)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  psi ~ inv_gamma(2, 1)
  b ~ multi_normal(mu, cov = Phi, dim = N)
  y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi), observed = TRUE)
})
```

A latent regression (the structural part of a SEM) is written with one-dimensional normals and needs no new kind of block: `eta1 ~ normal(0, sqrt(v1), dim = N)` and `eta2 ~ normal(beta * eta1, sqrt(v2), dim = N)`. `beta` is a normal block (its child declaration is `eta2`), `eta1` is a normal block (its child declarations are `eta2` and the measurement model), and `v1` and `v2` are inverse gamma blocks.

ECM: when the growth factors carry `|> quadrature()`, the CM step of `mu` uses each person's posterior mean E[b_i] (the mean is linear in b, so this is exact), and Phi uses the second moments under the node weights. Adaptive quadrature is used.

When `eta1` and `eta2` of the SEM both carry `|> quadrature()`, ECM integrates them jointly. Each person has a two-dimensional grid. The prior weight of a node is the sum of the log densities of the two prior declarations, of `eta1` and of `eta2` given `eta1`, so it changes with `beta`, `v1` and `v2`. Each row may read the integrated variables of one person only. The adaptive grid finds each person's conditional mode and Hessian by a general numerical Newton method (evaluated for all persons at once), and needs no conjugate form. A one-dimensional `quadrature()` variable whose prior mean or SD is estimated (for example `theta ~ normal(0, sigma)`) takes the same path.

### Cognitive diagnosis models (DINA, G-DINA, higher-order DINA)

When one row reads the K attributes of a person, `alpha[person, 1:K]`, the planner treats the whole row as one joint discrete block (`discrete_joint`):

- Gibbs: each person is drawn among the 2^K profiles at once.
- ECM: the 2^K profiles are the nodes. Together with a continuous `quadrature()` variable (the theta of the higher-order DINA) they form a product grid.

Three more things let the DINA model be used as it is written in jaba.ir (golden model g347):

- A deterministic declaration (`mastery <- prod(alpha[person, ]^Q[item, ])`) is substituted into the expressions that read it.
- A slice index `alpha[person, ]` takes a whole row per data row, and `prod()` and `sum()` work row by row.
- In `prob = m * plogis(a) + (1 - m) * plogis(b)`, when `m` consists of discrete variables and data only, the expression is rewritten as `plogis(m * a + (1 - m) * b)`. The two are equal when `m` is 0 or 1. After compiling, a numerical check confirms that `m` takes only the values 0 and 1, and the fit stops if it does not. After the rewrite `a` and `b` are normal blocks, conjugate through Pólya–Gamma augmentation.

Verified: the ML estimates of DINA and G-DINA (logit) agree with the GDINA package (independent attributes), and the higher-order DINA agrees with the higher-order 2PL of GDINA (GDINA needs a strict convergence criterion).

### Polytomous items (PCM, GPCM, TPPCM, GRM, NRM)

`partial_credit()` of jaba.ir (with `disc` it is the GPCM, with `disc = a[item, ]` the TPPCM), `ordered_logistic()` and `ordered_probit()` (GRM) and `categorical(logit = ...)` (NRM) can all be used.

- When one row reads several steps of the same item (`d[item, ]`), the block is updated by unit: the elements read by one row form a unit (an item). Gibbs proposes the h-th element of every unit at a time (MH), and ECM takes one-dimensional Newton steps coordinate by coordinate.
- `|> fix(values)`: fixed elements are not proposed and do not move (the first category of the NRM is fixed at 0). `|> ordered(axis = )`: starting cutpoints that are not increasing are replaced by equally spaced ones, the target is −Inf when the order is violated, and forward simulation sorts along `axis`. `tie()` is not supported yet.
- The log probability of the chosen category is computed in C++ (`.ordinal_loglik_nodes`). When the logits of the NRM are affine in θ, all nodes are computed in one call.
- For the NRM, slopes that are all 0 are a saddle point (θ then affects no response). The starting values have to break the symmetry.
- For the TPPCM, give the step slopes `lower = 0`. Without it a slope that crosses 0 makes the steps diverge.

### Conditional maximum likelihood and Bayesian CML

For the Rasch family (`partial_credit()` without `disc`, or `bernoulli(logit = theta[person] - ...)`), `cond_model(..., cml = "theta")` removes the ability by conditioning on the total score. `cond_ecm(prior = "ml")` is then CML, with standard errors from the information matrix. `prior = "map"` gives the mode of the conditional likelihood times the prior, and `cond_gibbs()` samples the item parameters from that same posterior (MH, element by element). The step parameters are computed from the model, so the RSM and the LLTM work too. Fix one item parameter with `fix()`. The gradient and the information matrix come from the formulas of the conditional probabilities (`src/cml.cpp`), the optimizer is Newton's method, and with missing responses the persons are grouped by response pattern. When the range of the difficulties is extreme, the computation switches to the log scale with numerical differences.

## Order of one sweep

One sweep draws all discrete blocks first, then the Dirichlet and beta blocks. Next come all MH blocks, whose target is the exact conditional with the augmentation variables integrated out. Then all augmentation variables are drawn, then all normal and multivariate normal blocks, and then all gamma, inverse gamma, Wishart and inverse Wishart blocks. The child declarations of these last blocks are normal likelihoods and need no augmentation variable. With the default `moves = TRUE` the sweep ends with group moves, which shift or rescale a whole vector such as `theta` together with the change of the other parameters that leaves the likelihood the same.

The augmentation variables are drawn after the MH step and do not enter its acceptance probability. So the MH step and the augmentation step together are a valid kernel for the pair (block, augmentation variables), and the whole sweep leaves the posterior invariant.

## ECM

A variable marked with `|> quadrature()` in the model is integrated out by Gauss–Hermite quadrature (Bock and Aitkin, 1981). A `multi_normal()` variable marked with `|> quadrature()` uses a product grid (9 points per dimension by default, 5 for three or more dimensions). The nodes are m + A z, where A A′ is the prior covariance. When the factor covariance Phi is estimated, the prior weight of a node becomes the multivariate normal density under the current Phi, and the CM step of Phi is the second moment under the node weights (the E(a a′ | w) of McLachlan and Krishnan, 2008, section 5.11). ECM stays monotone. Adaptive quadrature (`adaptive`) is then the default: each person's grid is centred at the conditional mode, scaled by the curvature there, and the fit is repeated until the parameters stop moving.

A categorical variable marked with `|> enumerate()` has its possible values as nodes. The prior weight of a node is its prior (`w`, for example), computed again in every E step.

In both cases the other blocks are estimated by marginal maximum likelihood (`prior = "ml"`) or as a marginal posterior mode (`prior = "map"`). Without an integrated variable, all blocks together go to the joint posterior mode.

Each iteration computes the node weights once and then updates the blocks in the order of the plan.

- Normal block: for a logit child declaration, the Pólya–Gamma mean at the current value, E[ω] = n tanh(η/2)/(2η), gives a quadratic lower bound. The bound touches the logistic log-likelihood at the current value, so this step is MM. For probit the step uses the Albert–Chib latent mean and is EM. A normal child declaration gives an exact quadratic. The solution is clamped to the truncation bounds.
- Gamma block: the expected objective in x is (shape − 1) log x − rate x, and the step takes its mode (shape − 1) / rate (shape / rate under `ml`). An inverse gamma block takes rate / (shape + 1) (rate / shape under `ml`). For a child declaration of the integrated variable, the squared residuals are averaged with the node weights, so this step is exact EM.
- Dirichlet block: the expected counts plus alpha − 1 (nothing added under `ml`), normalized. This is an exact M step.
- Beta block: (a − 1 + expected successes) / (a + b − 2 + expected total) (the expected proportion of successes under `ml`).
- Multivariate normal block (not integrated): the quadratic lower bound of the normal block, solving Q x = b for each person.
- Inverse Wishart block: (Sigma + S) / (nu + n + p + 1) (S / n under `ml`). Wishart block: (nu + n − p − 1) times the posterior scale.
- MH block: Newton steps element by element, each kept only if it raises the expected objective. The number of steps per CM step is `cm_steps` (1 by default). Blocks that share their units, such as the slopes and intercepts of an item, take one joint Newton step.

Every step raises the expected objective, so the marginal objective never goes down. `cond_check_ecm()` checks this.

SQUAREM acceleration is on by default (Varadhan and Roland, 2008, `accelerate = TRUE`). One ECM iteration is a map F. From x, SQUAREM takes two steps, F(x) and F(F(x)), and extrapolates along the differences of the two steps. The extrapolation is done on the unbounded scale of each block's prior support (log or logit; log(w_k / w_K) for a Dirichlet block; the log of the Cholesky diagonal for a covariance matrix), so it cannot leave the support. The extrapolated point is kept only if the objective after one more step is not below that of two plain ECM steps. Otherwise the two plain steps are kept, so the trace of the objective still never goes down. SQUAREM uses only differences of iterates and needs no derivatives. `accelerate = FALSE` gives plain ECM.

Persons with the same posterior are merged by default (`collapse = TRUE`, `R/collapse.R`). This needs exactly one one-dimensional integrated variable and one unit per person. The prior may differ between persons (multiple groups, a latent regression).

- Known slopes, or one slope shared by all items (Rasch, PCM): the total score is a sufficient statistic. Persons with the same items, the same prior and the same total score form one class, whichever items they solved. The item-level rows are merged too, into class × item × response with a count.
- Other models (2PL, GPCM, GRM, NRM): only persons with identical data are merged, as mirt and TAM do.

The E step and the objective are computed once per class and multiplied by the number of persons. The result equals the fit without merging, up to rounding error. `eap`, `psd` and the node weights are expanded back to every person, and `fit$n_patterns` is the number of classes. Models outside this scope (multidimensional integration, enumeration, bifactor, no two persons alike) run on the usual path. A 2PL with N = 5000 and J = 5 has only 32 response patterns, and one fit goes from 0.55 s to 0.05 s. A multiple-group PCM with 11 waves (1.17 million rows, 72,615 visits) merges into 607 classes and goes from 163 s to 6 s.

### ML on the boundary

When ML does not converge, `fit$drifting` lists the elements whose steps over the last 20 iterations did not shrink geometrically. This usually means that the ML solution lies on the boundary (the guessing probability of an item going to 0, for example). `prior = "map"` with a weak prior then converges normally.

When the probability of an item goes to 0, ML has no finite maximum on the logit scale, and EM approaches the supremum only at the rate 1/k. There are three ways to handle this.

- `prior = "map"` (the default): a weak prior brings the solution back inside, and the fit converges normally.
- `bounds = list(guess = c(-9.21, 9.21))`: ML within a range (GDINA keeps probabilities in [1e-4, 1 − 1e-4]). Drift is checked every 25 iterations. A drifting element jumps onto the bound, and the jump is accepted only if the objective does not go down. `fit$at_bounds` lists the elements that stop on a bound. This suits a single coordinate that goes to the boundary (the guess and slip of DINA). In the logit parameterization of G-DINA several coefficients go to the boundary together (b0 → −∞, b1 → +∞), a bound on single coordinates does not help, and MAP is the way.
- `newton = TRUE` (the default): an ECME-style line search. Every 25 iterations drift is checked. In the subspace of the drifting elements a Newton direction of the observed-data objective is taken (numerical gradient and Hessian), and the step along it is doubled until the objective stops rising. This also covers the G-DINA case, where several coefficients go to the boundary together. `fit$toward_boundary` lists the elements pushed towards the boundary. Their estimates mean "very large" and are not meaningful numbers.
- With `newton = FALSE` the drift is only reported: `fit$drifting` lists the elements that are still moving steadily.

### Person scores

After ECM has estimated the item parameters, `cond_scores(fit, method)` gives a score for each person: `"wle"` (Warm's weighted likelihood), `"jeffreys"` (the MAP under the Jeffreys prior, which the kits package calls WLE), `"map"` (the posterior mode under the model's prior) or `"eap"`. It is limited to one one-dimensional `quadrature()` variable for now. `"wle"` and `"jeffreys"` differ by Σ p l′ l″ / (2I). This term is 0 for Rasch, PCM, GPCM, the logit 2PL, the NRM and the logit GRM, and not 0 for probit.

```r
head(cond_scores(fit_ecm, "wle"), 3)
#>         theta        se
#> 1 -0.09005159 0.6190001
#> 2  0.12747678 0.5951697
#> 3 -1.50111467 0.9505954
```

## Steps and callbacks, in the manner of luz

luz fixes the training loop. The user replaces one step of it, or attaches callbacks at fixed points. jaba divides the work in the same way, for teaching and for customizing.

```r
s <- cond_setup(cm, "gibbs")        # or "ecm"; settings of the method go here too, for example prior = "ml"
s                                   # every step of one sweep: its name, its kind, the conditional it draws from
#> jaba setup: one Gibbs sweep, 6 steps
#>  1. (augment)  [augment]
#>       augmentation variables given everything: omega ~ Polya-Gamma(size, eta) for logit rows,
#>       z ~ N(eta, 1) truncated by y for probit rows
#>  2. a  [normal]
#>       x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 /
#>       sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal
#>       rows enter with 1 / sd^2 in place of omega
#>  3. b  [normal]
#>       x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 /
#>       sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal
#>       rows enter with 1 / sd^2 in place of omega
#>  4. theta  [normal]
#>       x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 /
#>       sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal
#>       rows enter with 1 / sd^2 in place of omega
#>  5. (linked groups)  [link]
#>       one MH step that moves weakly linked groups together with the items they mostly
#>       answered (directions found in burn-in; does nothing in other models)
#>  6. (group moves)  [moves]
#>       shift or rescale a whole vector together with the change of the other parameters that
#>       keeps the likelihood the same; the size of the move is drawn from its exact conditional
#>       (moves = TRUE)
fit <- cond_fit(s, n_iter = 2000, n_burn = 1000)
```

Without your own steps and callbacks, `cond_fit()` gives exactly what `cond_gibbs()` or `cond_ecm()` gives with the same seed, because it runs the same list of steps.

### Replacing a step

A step is a function of `ctx`. It reads the current values from `ctx$values` and writes the new values back. `ctx$data` holds the data and the constants.

```r
# your own Polya-Gamma draw of the 2PL difficulties: eta = c0 + c1 * b with c1 = -a and c0 = a * theta
my_b <- function(ctx) {
  v <- ctx$values; person <- ctx$data$person; item <- ctx$data$item
  a <- v$a[item]
  omega <- cond_draw_pg(1, a * (v$theta[person] - v$b[item]))
  prec <- 1 / 1.5^2 + rowsum(omega * a^2, item)[, 1]
  num <- rowsum(omega * a^2 * v$theta[person] - a * (v$y - 0.5), item)[, 1]
  ctx$values$b <- rnorm(length(prec), num / prec, 1 / sqrt(prec))
}
s2 <- set_step(s, "b", my_b)
set.seed(2)
check <- cond_geweke(s2)            # is the whole sweep still correct? (about half a minute)
max(abs(check$z))                   # z statistics of 34 moments
#> [1] 1.62286
```

- Gibbs: your step has to leave the full conditional of its block unchanged (an exact draw, or MH). It runs before the augmentation variables are drawn and does not see them, like the built-in MH blocks. When the step is wrong, the z values of `cond_geweke()` are large.
- `cond_log_conditional(ctx, "b", values)` gives the log full conditional density of every element (up to a constant), so an MH step takes only a few lines.
- ECM: a step computes the new parameters from `ctx$weights` (the posterior weights, units by nodes) and `ctx$nodes`. Check it with `cond_check_ecm()`. With your own CM step, identical persons are not merged and the grid is not adaptive.
- `add_step()` adds a step and keeps the built-in ones.
- A step that changes the data, changes a length or gives a value that is not finite stops at once with an error that names the step.

### Callbacks

`cond_callback()` is called at six points: `on_fit_begin`, `on_iter_begin`, `on_step_begin`, `on_step_end`, `on_iter_end` and `on_fit_end`.

```r
# watch EM converge: store the difficulties and the objective after every iteration
e <- cond_setup(cm, "ecm", prior = "ml", accelerate = FALSE)
fit <- cond_fit(e, callbacks = cond_callback_history())
matplot(fit$records$b, type = "l")

# your own callback: stop early
stop_early <- cond_callback(on_iter_end = function(ctx) if (ctx$iter >= 50) ctx$stop <- TRUE)
fit_50 <- cond_fit(e, callbacks = stop_early)
c(all = fit$iterations, stopped = fit_50$iterations)
#>     all stopped 
#>     402      50
```

Values stored with `ctx$log(name, value)` are returned in `fit$records`. The built-in callbacks are `cond_callback_progress()` and `cond_callback_history()`. With `accelerate = TRUE` SQUAREM also runs iterations from extrapolated values, so the objective that a callback sees can go down for a moment. Use `accelerate = FALSE` for teaching.

### What you can customize

- Expressions and link functions: a model can contain any R expression, or a function of your own (`options(jaba.ir.custom_funs = list(f = ...))`, or a function of the calling environment used directly). Forms that the planner does not recognize get MH (Gibbs) and numerical Newton steps (ECM).
- Updates: `set_step()` and `add_step()`.
- Watching and controlling a fit: `cond_callback()`.
- New distributions: `cond_distribution()` registers a log density for one number per row with scalar arguments. The package knows nothing about its form, so the parameters involved get MH in Gibbs and numerical Newton steps in ECM. Any other distribution needs a change in the tables of jaba.ir (`dsl_dists`) and jaba (`dist_table`).

## Checks

These checks read only the IR, so they run on any model that can be planned.

| Function | What it checks |
|---|---|
| `cond_check_conditionals()` | For normal, multivariate normal, gamma, inverse gamma, beta, Dirichlet, Wishart and inverse Wishart blocks: whether log q(x) minus the (augmented) full conditional computed directly from the declarations is constant over random points |
| `cond_geweke()` | Whether the moments of forward simulation (generated from the IR) and of the successive-conditional chain agree |
| `cond_check_ecm()` | That the objective is monotone, that the gradient is near 0, and that `optim()` started at the solution cannot climb further |

```r
cond_check_conditionals(cm, plan) < 1e-10   # the spread of the difference, per block (about 1e-13 here)
#>     a     b theta 
#>  TRUE  TRUE  TRUE
unlist(cond_check_ecm(fit_ecm))
#>     monotone     gradient   optim_gain   optim_diff 
#> 6.750724e-09 6.562743e-04 5.839252e-08 8.373649e-04
```

## Speed

- `cond_graph(cm)` prints the declaration graph of the model: which variables each declaration reads (parents) and which declarations read it (children). A deterministic declaration stays in the graph after it is substituted into the expressions, marked `determ (inlined)`.
- The E step of ECM and the CM step of a normal block compute all quadrature nodes at once: the integrated variable gets one more dimension for the nodes, and `v[a, b]` is rewritten as `v[a, b, .q]`. The result equals that of a loop over the nodes (the tests compare to 1e-12). Expressions that are not supported fall back to the loop.
- The row-by-row reduction (`prod(alpha[person, ]^Q[item, ])`) is cached with the values of the variables it reads as the key. It is reused only when the input is the same, so it cannot return a wrong value.
- After all nodes are evaluated at once, the arithmetic of fixed shape runs in C++ (`src/nodes.cpp`): the Pólya–Gamma expected contributions of logit child declarations to normal blocks (fused into one loop; nodes with a posterior weight below 1e-14 are skipped) and the logit likelihood. The expressions themselves are still evaluated in R.
- The samplers and the distribution kernels are in the header-only libjaba (`LinkingTo: libjaba`). The `src` of jaba keeps only the element-wise loops and the kernels that stack the nodes. Before and after the move to libjaba, the draws and the likelihood values for the same seed are identical bit for bit.

Time and memory benchmark: `bench/run.sh <library path> <output tsv>` runs one Rscript per case and records the seconds, the largest R heap (max used of `gc()`) and the largest resident memory of the process (`/usr/bin/time -l`). Benchmark a clean build: delete `src/*.o` first. The object files that `devtools::load_all()` leaves behind are compiled with -O0, and an `R CMD INSTALL` that reuses them is about half as fast.

## Verified results

The numbers below were measured on a cloud machine with R 4.6.2, except where another machine is named.

- 2PL (N = 200, J = 8): all three blocks are planned as normal, and 1500 sweeps take 3.1 s.
- Probit with a lognormal prior: `a` goes to MH automatically, with an acceptance rate of 0.43.
- 2PL by marginal ML with SQUAREM (local machine, R 4.5.3, `sim_2pl(N = 500, J = 10, seed = 1)`, 41 nodes, tol = 1e-8): plain ECM takes 181 iterations and 9.9 s. SQUAREM takes 25 iterations, 49 ECM steps and 3.0 s, with 18 extrapolations accepted. The two objectives differ by 9e-8. The largest gradient is 1.6e-4 with SQUAREM (1.3e-3 with plain ECM).
- 2PL by marginal ML (cloud, N = 500, J = 10, 41 nodes, no SQUAREM): converged in 250 iterations and 42 s. The smallest change of the objective per iteration is 9.8e-10 (it never goes down), and the largest gradient is 7.0e-4. `optim()` started at the ECM solution climbs only 1.2e-8 further, and the parameters differ by at most 4.8e-5.
- LCA (`sim_lca()`, N = 200, J = 6, K = 2, ML): SQUAREM converges in 9 iterations and 17 steps and agrees with a hand-written EM. The largest gradient is 9.7e-8, and `optim()` climbs 1.1e-13 further. The ML of the normal mixture (N = 300) agrees with a hand-written EM to the 7th decimal. Largest Geweke |z|: LCA 2.11, normal mixture 2.28, binary attributes 1.60.
- Two-factor CFA (`sim_cfa()`, N = 300, J = 6, factor correlation 0.5): 600 Gibbs sweeps take 3.4 s, the standardized loadings are 0.75 to 1.30 (true values 0.8 to 1.2), and the factor correlation is 0.44. ECM on the product grid for a two-dimensional 2PL (81 nodes) converges in 8.3 s, and `optim()` climbs 9.4e-9 further. The CFA with fixed marker items and adaptive quadrature (5 points per dimension) converges in 4.4 s with a marginal log-likelihood of −2398.621, equal to lavaan's, and the loadings, residual variances and Phi agree to the third decimal (the example in [CFA and multidimensional theta](#cfa-and-multidimensional-theta)). The growth curve by ECM agrees with lavaan's `growth()` (−1013.090). The SEM with joint integration takes 3.7 s and agrees with lavaan's `sem()` (−2270.720, beta 0.549). The Rasch model with an estimated sigma agrees with `lme4::glmer(nAGQ = 21)` (−1381.351); the block below repeats this comparison. Largest Geweke |z|: CFA 2.99, Wishart with logit 2.10.

```r
set.seed(3)
N <- 300
J <- 8
theta_true <- rnorm(N, 0, 1.3)
b_true <- seq(-1.5, 1.5, length.out = J)
person <- rep(seq_len(N), J)
item <- rep(seq_len(J), each = N)
rasch_data <- list(y = rbinom(N * J, 1, plogis(theta_true[person] - b_true[item])),
  person = person, item = item, N = N, J = J)

rasch <- jaba_model({
  b ~ normal(0, 3, dim = J)
  sigma ~ gamma(2, 1)
  theta ~ normal(0, sigma, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
fit_rasch <- cond_ecm(cond_model(rasch, rasch_data), prior = "ml", tol = 1e-10)
sprintf("%.4f", logLik(fit_rasch))
#> [1] "-1381.3505"
# glmer warns here that its gradient check failed (max|grad| = 0.015)
fit_glmer <- suppressWarnings(lme4::glmer(y ~ 0 + item + (1 | person), family = binomial, nAGQ = 21,
  data = data.frame(y = rasch_data$y, item = factor(item), person = factor(person))))
sprintf("%.4f", logLik(fit_glmer))
#> [1] "-1381.3507"
c(jaba = fit_rasch$values$sigma, glmer = sqrt(lme4::VarCorr(fit_glmer)$person[1]))   # SD of theta
#>     jaba    glmer 
#> 1.247686 1.247844
```

## Tests

The tests are in `tests/testthat/`, 40 files in all.

## Known limitations

The first four items were tested again in 0.10.0. The others were written for earlier versions and were not tested again one by one for this version.

- A variable can be defined by one declaration only. A second definition is rejected when `cond_model()` translates the model (`jaba_model: defined more than once`).
- ECM for a mixture model needs asymmetric starting values from you (for two classes, one high and one low `p`, for example). Symmetric starting values stop at the point where the classes are identical (2-class LCA, 150 persons, 6 items: the mean of `p` is 0.49 in both classes, and `converged` is `TRUE`). `cond_ecm()` then warns, but it does not choose other starting values itself. Gibbs has the label switching problem, and nothing is done about it at present.
- The chains of `cond_gibbs(chains = )` run one after another, not in parallel. You have to give the starting values. The package does not spread the chains out by itself.
- A model that is not identified is not stopped when it is fitted. `cond_se()` marks the elements that are not identified as `NA`, and you have to look at them.
- The default grid is a product grid, so in high dimension the number of nodes is the number of points per dimension to the power D. (`n_nodes = "stroud7"` gives a smaller grid for a 3- to 6-dimensional `multi_normal()` variable. It is coarse without adaptation and is not the default. Bifactor models are reduced in dimension automatically.) Without integration ECM finds the joint posterior mode, and the Phi of a CFA shrinks towards 0 (diagonal about 0.03 with N = 100). This is the degeneracy of the joint mode of a hierarchical model, not marginal ML, so mark the factors with `quadrature()` to estimate Phi.
- Adaptive quadrature changes the grid between phases, and the objective becomes another numerical approximation. So monotonicity is guaranteed within a phase only. An `enumerate()` variable has to be categorical or Bernoulli. ECM stops for a categorical variable that is not summed out.
- Growth curves and SEM use the centred parameterization. With a very vague prior (for example `mu ~ normal(0, 10)`) and few persons, the means and the latent variables move together and the chain mixes slowly.
- When the ML estimate does not exist (parameters running to the boundary, for example), SQUAREM does not help: most extrapolations are rejected, and each iteration costs one more ECM step.

## Sources

The samplers (Pólya–Gamma, truncated normal, inverse Gaussian and others) were first moved from `src/rng.cpp` of birtRcpp, with the algorithms unchanged, and are now in `rng.hpp` of libjaba. The Pólya–Gamma sampler is translated from the Julia package PolyaGammaSamplers.jl (MIT), which in turn follows BayesLogit. The pure C++ `pnorm` and `qnorm` are ported from R's nmath. The notices are in `inst/COPYRIGHTS` of libjaba. `src/blocks.cpp` follows the design of `blocks_r.cpp` of birtRcpp, changed into a general element-wise version.

## Citation

There is no paper yet. `citation("jaba")` gives the entry for the package:

```r
citation("jaba")
#> To cite the jaba package in publications use:
#>
#>   Tsai J (2026). _jaba: Conditional Updates (Gibbs and ECM) Planned
#>   from the jaba.ir Graph_. R package version 0.10.0.
#>
#> A BibTeX entry for LaTeX users is
#>
#>   @Manual{,
#>     title = {{jaba}: Conditional Updates (Gibbs and ECM) Planned from the jaba.ir Graph},
#>     author = {Jie-Wen Tsai},
#>     year = {2026},
#>     note = {R package version 0.10.0},
#>   }
```

## License

jaba is free software under the GNU General Public License, version 3 or later (GPL (>= 3)); see [LICENSE.md](LICENSE.md). Copyright (C) 2026 Jie-Wen Tsai.

jaba links to libjaba (GPL (>= 3)). libjaba contains parts adapted from R's nmath, PolyaGammaSamplers.jl and BayesLogit; the notices are in `inst/COPYRIGHTS` of libjaba. jaba also calls, but does not include, Rcpp, RcppArmadillo and RcppParallel.
