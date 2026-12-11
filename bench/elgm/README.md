# ELGM benchmarks

Run these before claiming speed or accuracy for `jaba_elgm()`. Run them from the package root, one at a time; each uses 6 cores.

| Script | What it measures | Output |
|---|---|---|
| `timing.R` | Seconds per stage of `jaba_elgm()` on the 2PL (d = 16), and log p(y) | `timing.csv` |
| `grids.R` | Outer grids against a reference on three models: log p(y), mean and SD errors, points, seconds | `grids.csv` |

`common.R` builds the models:

| Model | d | Inner layer | Reference |
|---|---|---|---|
| eight schools | 2 | none (θ in closed form) | brute-force (μ, τ) grid for the means; product grid k = 15 for the SDs |
| GLMM (logistic, 25 groups) | 7 | Laplace | product grid k = 5 (78,125 points), cross-checked by importance sampling |
| 2PL (3000 persons, 8 items) | 16 | adaptive Gauss–Hermite (10 points) | importance sampling |

The importance-sampling reference uses 10,000 draws of a multivariate t (df 6) at the mode, scaled by the Hessian. Its log p(y) has a delta-method SE. On the GLMM it agrees with the product grid k = 5 within 0.0045 (SE 0.006).

In `grids.csv`:
- `mean_err_sd` is the largest error of a posterior mean, in reference SDs.
- `sd_err_rel` is the largest relative error of a posterior SD.

## Results (2026-12-05, commit 9a0bd9b)

### Timing: 2PL, d = 16, sparse level 3, 6 cores

8.05 s in total, log p(y) −13668.5248. `timing.csv` holds the run with the importance-sampling check. Before the check, the total was 7.6 s and `elgm_checks` took 0.4 s.

| Stage | Seconds |
|---|---|
| grid points (`grid_normalize`) | 3.6 |
| adaptive ML (2 rounds and the 2q check) | 1.6 |
| re-centred objective (`recentred_ff`) | 1.1 |
| `elgm_checks` (200 importance-sampling draws) | 1.1 |
| `outer_mode` | 0.15 |

### Grids

| Model | Grid | Points | Seconds | log p(y) error | Mean error (SD) | SD error |
|---|---|---|---|---|---|---|
| eight schools | product 3 | 9 | 0.10 | −0.069 | 0.013 | 8.9% |
| eight schools | product 7 | 49 | 0.12 | −0.010 | 0.006 | 1.4% |
| eight schools | k = 1 | 1 | 0.03 | −0.193 | 0.039 | 16% |
| eight schools | CCD (prototype) | 18 | 0.13 | −0.084 | 0.030 | 17% |
| GLMM | product 3 | 2,187 | 0.60 | −0.011 | 0.009 | 4.2% |
| GLMM | sparse 3 | 120 | 0.27 | −0.055 | 0.023 | 9.6% |
| GLMM | k = 1 | 1 | 0.11 | −0.088 | 0.192 | 7.0% |
| GLMM | CCD (prototype) | 46 | 0.22 | −0.025 | 0.096 | 4.0% |
| 2PL | sparse 4 | 6,545 | 43 | 0.000 | 0.030 | 7.6% |
| 2PL | sparse 3 | 561 | 4.2 | −0.059 | 0.017 | 7.6% |
| 2PL | k = 1 | 1 | 0.40 | −0.057 | 0.181 | 5.5% |
| 2PL | CCD (prototype) | 130 | 1.7 | +0.036 | 0.116 | 14% |

For the 2PL, a second importance-sampling run (40,000 draws, ESS 23,000, another seed) gives the same SDs within 1 to 2%. Its log p(y) is −13668.46 (SE 0.004).

## Findings

1. **The CCD is not used.** The reviewer suggested a central composite design for d between 6 and 20, as in INLA (Rue, Martino & Chopin, 2009). `grids.R` has a prototype with INLA's skewness correction: separate scales on each side of every axis, found at z = ±2.
   - It is exact for a Gaussian posterior: log p(y), mean and covariance to 1e−15 for d = 2 to 20.
   - It is worse than the sparse grid on the 2PL: a mean error of 0.12 SD against 0.017.
   - The cause: matching second moments with points on one sphere puts them at radius f0·√d, which is 4.4 SD for d = 16. There, the 2PL log posterior is off the quadratic by up to ±2.5. The sphere carries 83% of the weight, so one point's weight can be wrong by a factor of e^1.5.
2. **At d = 16 the sparse grid has small but real errors.**
   - log p(y) is 0.06 too low at level 3, the same as k = 1.
   - SDs are up to 5 to 8% too small, at both level 3 and level 4.
   - Means are good (0.02 to 0.03 SD).
3. **The coarser-grid check understated the error, so it was replaced.** For the 2PL, level 3 against level 2 differed by 0.0035, but the error of level 3 is 0.06. Both levels share most of their error.
   - `$checks` now estimates log p(y) by importance sampling: 200 draws at the mode, an equal mixture of a Gaussian and a t(6), in antithetic pairs. It also reports the Pareto k (`pareto_k()`, the same as `loo::psis()`).
   - Proposals compared (RMSE of log p(y) over 5 seeds, 200 draws):

     | Proposal | eight schools | GLMM | 2PL |
     |---|---|---|---|
     | t(6) | 0.019 | 0.048 | 0.053 |
     | Gaussian, antithetic | 0.073 | 0.020 | 0.020 |
     | mixture, antithetic (used) | 0.045 | 0.025 | 0.050 |

   - The Gaussian-only proposal was rejected. On eight schools, log τ has an exponential tail towards τ → 0. The Gaussian estimate was 0.1 too low (5 SE), and its Pareto k of 0.47 did not flag this. With the mixture, the Pareto k is 0.74, above the threshold of 0.57 for 200 draws, so the check says it is unreliable there.
   - With 200 draws the check catches errors of about 0.15 or more. The 0.06 of the 2PL needs more draws (`check_draws`).
4. **Importance sampling with a t proposal works well for the 2PL.** It has ESS 5,600 out of 10,000 draws, and it took 55 s against 4.2 s for sparse level 3.
5. **The SD error at d = 16 belongs to the grid itself**, not to the scaling or the inner layer.
   - A finite-difference Hessian of the re-centred log posterior agrees with the AD Hessian within 0.1% in the implied SDs.
   - The one-step and full inner Newton solves agree to 4 decimals, even 8 SD from the mode.
   - The posterior's SDs are slightly larger than the Gaussian's (b[3]: 0.1068 against 0.1049), but the sparse grid gives smaller ones (0.1026).
   - Randomized quasi-Monte Carlo importance sampling (Halton with a random shift), at the sparse grid's budget, was not better overall. On the 2PL its log p(y) and SDs were better but its means worse; on the GLMM with 120 points it was worse on every measure. It was not adopted.
   - Instead, `quantiles = "sir"` now takes the means, SDs and quantiles from the importance sampler of `$checks` (10,000 draws, on `cores`).

     | Model | SD error | Mean error (SD) | Time |
     |---|---|---|---|
     | 2PL | 2.8% | 0.027 | 62 s on 6 cores (ESS 7,270) |
     | GLMM | 2.5% | 0.008 | 1.9 s |

     The sparse grid's SD errors are 7.6% (2PL) and 9.6% (GLMM).
   - Before this change, `jaba_draws(method = "sir")` evaluated its proposals serially (about 45 minutes for the 2PL), and `quantiles = "sir"` changed only the quantiles.
6. **Grid rules and the defaults (doc2 E5, E55; `rules.R`, `rules_eight.csv`, `rules_glmm_2pl.csv`).** Each grid is compared with a reference: product k = 15 (eight schools; means against brute-force integration), product k = 5 (GLMM), importance sampling with 10,000 draws (2PL). Errors are the largest SD error (relative) and the largest mean error (in posterior SDs).

   | Model (d) | Grid | Points | SD error | Mean error (SD) |
   |---|---|---|---|---|
   | eight schools (2) | product 3 (old default) | 9 | 8.9% | 0.013 |
   | | product 5 (new default) | 25 | 3.1% | 0.007 |
   | | product 7 | 49 | 1.4% | 0.006 |
   | | sparse GHe 3 | 13 | 15.8% | 0.033 |
   | | sparse nHe 4 | 17 | 13.6% | 0.129 |
   | GLMM (7) | product 3 | 2,187 | 4.2% | 0.009 |
   | | sparse GHe 3 (old default) | 113 | 9.6% | 0.023 |
   | | sparse GHe 4 | 589 | 5.7% | 0.034 |
   | | sparse nHe 3 | 99 | 6.2% | 0.021 |
   | | sparse nHe 4 (new default) | 407 | 4.8% | 0.073 |
   | | sparse nHe 5 | 1,317 | 3.4% | 0.020 |
   | 2PL (16) | sparse GHe 3 (old default) | 545 | 7.6% | 0.017 |
   | | sparse nHe 3 | 513 | 6.2% | 0.024 |
   | | sparse nHe 4 (new default) | 5,057 | 4.3% | 0.023 |

   - Sparse grids are poor at d = 2 (negative weights matter most there), so d ≤ 3 uses the product grid with k = 5.
   - The nested Genz-Keister rule (nHe) beats Gauss-Hermite (GHe) at the same level and about the same number of points. Level 4 is the first level past the rate class of Laplace (levels 2 and 3 are in it).
   - nHe level 4 on the 2PL: log p(y) within 0.0008 of importance sampling (SE 0.009), against 0.06 for GHe level 3; 97 s against 15 s on one core.
   - New defaults of `jaba_elgm()`: product k = 5 for d ≤ 3, product k = 3 for d ≤ 6, sparse nHe level 4 for d ≥ 7 (level 3 when level 4 has more than 10,000 points, d ≥ 20).
