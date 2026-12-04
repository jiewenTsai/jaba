# Simulation: integration of a random intercept when units have few observations

ADEMP plan for `sim_quadrature.R` (2026-12-04).

## Aims

How much do the integration methods of jaba differ in a logit model with a random intercept, as the number of observations per unit grows from 5 to 40?

The Laplace approximation is known to bias the random-effect SD downwards when each unit has little information (few binary observations). Adaptive Gauss–Hermite quadrature (AGHQ) and a fine fixed grid should remove that bias. The study measures:

- how large the Laplace bias is in jaba;
- how many AGHQ points are needed (5 or 10);
- what each method costs in time.

## Data-generating mechanism

- 200 units (`G`), `n_obs` binary observations each.
- `y[i] ~ Bernoulli(ilogit(b0 + b1 * x[i] + u[g[i]]))`, with `x ~ N(0, 1)` at the observation level and `u[j] ~ N(0, tau^2)`.
- `b0 = -1`, `b1 = 0.5`.

Factors, fully crossed (8 conditions):

| Factor | Levels |
|---|---|
| `n_obs` (observations per unit) | 5, 10, 20, 40 |
| `tau` (random-intercept SD) | 0.5, 1.5 |

## Estimands

`b0`, `b1` and `tau`.

## Methods

All four are fitted with `jaba_ml()`; only the integration of `u` differs.

| Label | Setting |
|---|---|
| `laplace` | `latent = list(laplace = "u")` |
| `aghq5` | `latent = list(quadrature = "u"), sr_adaptive = 5` |
| `aghq10` | `latent = list(quadrature = "u"), sr_adaptive = 10` |
| `grid` | non-centred `z ~ dnorm(0, 1)`, `u = tau * z`, `latent = list(grid = "z")` (default grid `seq(-7, 7, 0.2)`) |

The fixed grid is written non-centred, as the jaba documentation asks: with the centred form and a small `tau` the grid is coarse relative to the SD of `u`. jaba warns about this. In one data set the centred form gave −logLik 571.489, against 571.370 for the non-centred form and for `glmer(nAGQ = 25)`.

In the non-centred form, `tau` is a coefficient with an unidentified sign. Its absolute value is reported, and the interval is flipped to match.

The intervals are 95% Wald intervals from `summary(fit, scale = "original")`. For `tau`, Laplace and AGHQ compute the interval on the log scale; the grid method computes it on the `tau` scale.

## Performance measures

For each parameter:

- bias, with its Monte Carlo SE;
- RMSE;
- coverage of the 95% interval;
- mean fitting time in seconds, excluding model building;
- the rate of fits that failed or did not converge.

Replications: 500 per condition. The MCSE of a coverage of 0.95 is then sqrt(0.95 · 0.05 / 500) = 0.0097.

Coverage of `tau` is expected to fall below 0.95 when `tau = 0.5` and `n_obs = 5`. Some estimates then sit at 0, where the Wald interval does not apply (jaba returns `NA` for that SE; those replications count as not covered, and their share is in `no_ci_rate`).

## Running

Smoke run, 5 replications, written to `report_smoke/`:

```sh
SIM_DEV=. Rscript bench/sim_quadrature/sim_quadrature.R
```

Full run, written to the frozen `report/` folder:

```sh
R CMD INSTALL .
SIM_REPS=500 SIM_CORES=8 Rscript bench/sim_quadrature/sim_quadrature.R
```

The full run takes an estimated 2 to 4 hours on 8 cores. Most of the time goes to building the nimble model (about 1 s per method per data set) and to AGHQ with 10 points.

Output:

- `table_recovery.csv`: one row per condition × method × parameter;
- `VERSION`.

The seeds come from `genSeeds(design, iseed = 20261204)`.
