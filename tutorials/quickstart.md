# jaba quick start

Write the model in BUGS (as for JAGS or R2jags), then fit it with one call. jaba integrates the latent variables (abilities, random effects, latent classes) out of the likelihood instead of sampling them, so the results equal those of `lm()`, `lmer()` or `mirt`, and are usually much faster than JAGS.

Write the BUGS code inside `quote({ ... })`; nimble is not needed. (`quote({ ... })` gives the same object, so older code still works when nimble is installed.)

A Chinese version, tested with undergraduate readers, is in [quickstart-zh.md](quickstart-zh.md).

## 0. Five terms

| Term | Meaning |
|---|---|
| Parameter | An unknown to estimate: a regression coefficient, an item difficulty, a variance. Its size does not grow with the sample |
| Latent variable | One unobserved value per person (or group): an IRT ability, a random intercept, a latent class. More persons, more of them |
| Integrate out | Instead of estimating each person's latent value, average over all its possible values, leaving only the parameters. `lmer()` and `mirt` do the same |
| ML | Maximum likelihood: the parameter values under which the data are most probable. `lm()`, `lmer(REML = FALSE)` and `mirt()` are ML |
| Prior | The distribution of a parameter, `b0 ~ dnorm(0, sd = 100)`. Under ML only its range is used (sigma is positive); Bayesian fitting (section 4) uses the values too. **Optional**: jaba adds default priors (end of section 1) |

## 1. First example: regression

```r
library(jaba)

code <- quote({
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

```
jaba ML fit: -logLik 74.326169, convergence 0, max |gradient| 2.4e-05, 0.00 s
  parameters (estimated):            b0, b1, b2, sigma
  summary() for estimates and standard errors
```

−logLik 74.326 equals `logLik(lm(mpg ~ wt + hp, mtcars))`. A fit is good when `convergence` is 0 and `max |gradient|` is small (below 0.001); otherwise `fit` prints a note.

Three rules:

1. **One list for everything**: data, covariates and sizes such as `N`. jaba tells data (variables on the left of `~`) from constants. Factors become codes 1, 2, 3, ….
2. **No starting values needed**: jaba picks them from the priors. If a fit fails, give some: `jaba_ml(code, dat, inits = list(b0 = 20))`.
3. **Always write `sd =` in `dnorm`**: in BUGS, `dnorm(0, 1)` means precision 1 (1 / variance), not standard deviation 1.

### Priors are optional

The `b0 ~ dnorm(0, sd = 100)` lines can be left out; jaba adds default priors from where each parameter appears, and prints them:

```
  priors added (none written in the code; used only for their range under ML):
    b0 ~ dnorm(0, sd = 60.3)   # wide normal: 10 x scale 6.03
    sigma ~ dpc_sd(6.03, 0.01)   # PC prior: P(sigma > 6.03) = 0.01
```

| Where the parameter appears | Default prior |
|---|---|
| `sd =` of a distribution | PC prior (Simpson et al. 2017, the one INLA recommends): P(SD > U) = 0.01 |
| second position of `dnorm(0, tau)` (precision) | the same PC prior, on the precision |
| elsewhere (coefficients, intercepts) | wide normal N(0, sd = 10 U) |
| probability of `dbern()`, `dbin()` | Uniform(0, 1) |
| class proportions of `dcat()` | Dirichlet(1, ..., 1) |

U is the scale of the data: the SD of the response when it is normal (6.03 for mpg), and 1 for logit, Poisson and similar models. ML results do not change (only "an SD is positive" is used). Bayesian fits use these priors; write your own in BUGS to replace them.

## 2. Models with latent variables

### Random intercept and slope (lmer)

`lmer(Reaction ~ Days + (1 | Subject) + (0 + Days | Subject), REML = FALSE)`:

```r
data(sleepstudy, package = "lme4")

code <- quote({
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

No `latent` argument was needed: the SD of `u0[s]` is the unknown `tau0`, so `u0` is a random effect and is integrated out. The result equals lmer (−876.002).

### Factor predictors and a Poisson GLMM (glmer)

`glmer(TICKS ~ 0 + YEAR + (1 | BROOD), family = poisson)`. The simplest way to code a factor predictor is one intercept per level, `b[year[i]]`; the factor goes into the list as it is:

```r
data(grouseticks, package = "lme4")
brood <- droplevels(grouseticks$BROOD)

code <- quote({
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

For an intercept plus contrasts (as in `TICKS ~ YEAR`), add `b0`, fix the first level with `b[1] <- 0`, and write `for (k in 2:3) { b[k] ~ dnorm(0, sd = 10) }`.

glmer's default (`nAGQ = 1`) is the Laplace approximation; jaba uses 10 quadrature points per group, which is more accurate, so the log-likelihoods can differ by a few tenths (−1014.89 here, glmer −1015.29). The estimates equal `glmer(..., nAGQ = 10)` (tau 1.2754 in both), but glmer's log-likelihood with `nAGQ > 1` omits a constant (it prints −549.39), so compare it with neither.

### IRT: Rasch and 2PL

```r
y <- as.matrix(mirt::expand.table(mirt::LSAT7))   # 1000 persons x 5 items

# Rasch: all slopes 1; estimate the difficulties b and the SD of ability
code <- quote({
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

`s_theta` is unknown, so `theta` is integrated out automatically.

In the 2PL the slopes `a` are estimated, so the SD of ability must be fixed at 1 (otherwise `a` and the SD cannot be told apart). Then `theta[p] ~ dnorm(0, sd = 1)` is fully known, and jaba cannot see that `theta` is latent. **Say so with `latent =`**:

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
fit <- jaba_ml(code, list(y = y, P = nrow(y), J = ncol(y)), latent = "theta")
```

Without it, jaba warns:

```
Warning: jaba: `theta` has 1000 elements and will be estimated one by one as parameters.
If it is one value per person or group (a latent variable), add latent = "theta"
```

Several latent variables: `latent = c("theta", "eta")`.

### When to write `latent`

jaba recognizes three kinds of latent variables by itself:

1. Those whose distribution involves another unknown: `u[s] ~ dnorm(0, sd = tau)`.
2. Discrete ones: `z[i] ~ dcat(pi[1:K])` (latent classes).
3. Missing values of a variable that has a `~` line.

Only a per-person unknown with a fully known distribution, such as `theta[p] ~ dnorm(0, sd = 1)` in the 2PL, needs `latent`. When in doubt, read the list that `fit` prints: per-person quantities belong under `integrated out` or `summed over classes`, not `parameters`.

### Latent class analysis

```r
code <- quote({
  for (i in 1:N) {
    z[i] ~ dcat(pi[1:2])
    for (j in 1:J) {
      y[i, j] ~ dbern(p[z[i], j])     # probability that class z[i] answers item j correctly
    }
  }
  pi[1:2] ~ ddirch(alpha[1:2])        # class proportions, summing to 1
  for (k in 1:2) {
    for (j in 1:J) {
      p[k, j] ~ dunif(0, 1)
    }
  }
})
fit <- jaba_ml(code, list(y = y, N = nrow(y), J = ncol(y), alpha = c(1, 1)),
  inits = list(p = matrix(c(0.3, 0.7), 2, ncol(y))))
post_class(fit)   # each person's class probabilities (1000 x 2)
```

`z` is discrete, so jaba sums over the two classes exactly. The starting values of `p` make the classes differ at the start; with identical starts the fit stays at "both classes equal". Class labels are arbitrary: read `p` to see which class is which.

`alr(pi[1])` in `summary(fit)` is log(pi[1] / pi[2]), the unconstrained scale used for fitting; `jaba_values(fit)$pi` gives the proportions.

With many classes or a small class, some probabilities often end at 0 or 1. `fit` then notes that the gradient is not near 0, and `summary()` names the parameters whose SEs are NA. The other SEs are usable; fewer classes or Bayesian fitting (section 4) usually remove the problem.

## 3. Results

| Function | What it gives |
|---|---|
| `fit` | −logLik, convergence, and how each unknown was handled |
| `summary(fit)` | Estimates (`est`) and SEs (`se`). Positive parameters (such as `a`) are fitted on the log scale; `est_orig` and `se_orig` are on the original scale |
| `jaba_values(fit)` | All parameters on the original scale, in the shapes of the BUGS code |
| `logLik(fit)`, `AIC(fit)` | Model comparison |
| `jaba_fit_indices(fit, n = persons)` | AIC, BIC, sample-size adjusted BIC |
| `post_class(fit)` | Latent class models: class probabilities per person |
| `jaba_casewise(fit)$eap` | Each person's latent value (EAP); `$post_sd` its posterior SD |

## 4. Bayesian fitting

ML gives each parameter one best value and an SE. Bayesian fitting gives each parameter a whole posterior distribution; now the prior values matter, so write priors you believe (`sd = 100` means "almost no opinion"). Same code and arguments; replace `jaba_ml` by one of:

| Function | How | When |
|---|---|---|
| `jaba_elgm(code, dat)` | Quadrature: points placed around the posterior mode, no sampling | The default choice: fast and deterministic |
| `jaba_mcmc(code, dat)` | Sampling: 4 chains of random-walk Metropolis over the parameters | To check `jaba_elgm()`, or for very skewed posteriors |

ELGM is the name of the method (extended latent Gaussian model, Stringer et al. 2023); the output title reads `ELGM, AGHQ (k = 3)`, AGHQ being how the points are placed. Unlike JAGS, `jaba_mcmc()` samples only the parameters; the latent variables stay integrated out.

The same three can be reached from `jaba()` with `method`: `jaba(code, dat, method = "ml")`, `method = "bayes"` (= `jaba_elgm()`), `method = "mcmc"` (= `jaba_mcmc()`), or `method = "stan"` (NUTS by tmbstan). Settings of the estimator follow, for example `jaba(code, dat, method = "mcmc", iter = 20000)`.

```
jaba ELGM, AGHQ (k = 3)
  log evidence log p(y) -918.3841 (includes the priors)
   par   mean      sd    q025   q500   q975
    b0 251.38 10.1122 231.531 251.35 271.23
    b1  10.47  0.8055   8.882  10.47  12.05
 sigma  31.24  1.7380  27.957  31.18  34.77
   tau  39.87  7.2689  27.369  39.22  55.89
```

(sleepstudy with a random intercept.) `mean` and `sd` are the posterior mean and SD; `q025` and `q975` bound the 95% credible interval; `log evidence` compares Bayesian models (larger is better).

- **Positive parameters** (priors such as `dlnorm`, `dgamma`) are fitted on the log scale and shown as `log(a[1])`; a second table gives them on the original scale. Report that table: `exp()` of the mean of `log(a[1])` is not the posterior mean of `a[1]`.
- **Many parameters** (more than 6, such as the 10 of a 5-item 2PL): a product grid would have 3^10 = 59,049 points, so jaba switches to a sparse grid (a few hundred points) with a message, and fills in the quantiles from SIR draws.
- **MCMC convergence**: `ess` (effective sample size over the 4 chains) should be at least 400 and `rhat` below 1.01; the output says so when they are not. Increase `iter`: `jaba_mcmc(code, dat, iter = 20000)`. Trace plot: `plot(fit$draws[fit$chain == 1, 1], type = "l")`.

### One model, several fits

Every `jaba_ml(code, dat)` builds the model again (seconds for large models). Build it once with `jaba()`, which takes the same arguments but does not fit (its printout ends with `not fitted yet`):

```r
mod <- jaba(code, dat, latent = "theta")
fit_ml <- jaba_ml(mod)
fit_b <- jaba_elgm(mod)   # rebuilds once with the priors added (it says so)
```

## 5. Choosing the integration method (advanced)

For continuous latent variables, jaba uses adaptive quadrature (10 points per dimension) when the persons (or groups) are independent and each has one or two latent dimensions, and the Laplace approximation otherwise (crossed designs, many dimensions per person). Discrete ones are summed exactly. To choose yourself: `latent = list(random = "u", sr = "theta")` (`sr` is quadrature, `random` is Laplace, `marginalize` is the exact sum). The full set of layer arguments (`fixed`, `random`, `sr`, `marginalize`, `sr_grid`, ...) is described in the README.
