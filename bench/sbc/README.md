# Simulation-based calibration of `cond_gibbs()`

Simulation-based calibration (SBC; Talts, Betancourt, Simpson, Vehtari & Gelman, 2018) of the samplers behind
`cond_gibbs()`. Three studies, 500 replications each, run on 2026-12-24 with jaba 0.10.0 (commit `6309b46`).

| Study | Call | Model | Replications | Draws per replication | Smallest p-value | Verdict |
|---|---|---|---|---|---|---|
| `gibbs_lca` | `cond_gibbs(cm, n_iter = 20000, n_burn = 1000, monitor = c("w", "p"))` | latent class, 2 classes, 100 persons, 6 items | 500 | 99 (thinned from 20000) | 0.07603 | no miscalibration found |
| `gibbs_2pl_gibbs` | `cond_gibbs(cm, n_iter = 5000, n_burn = 1000)` | 2PL, 100 persons, 5 items | 500 | 99 (thinned from 5000) | 0.09311 | no miscalibration found |
| `gibbs_2pl_collapse` | `cond_gibbs(cm, n_iter = 5000, n_burn = 1000, collapse = TRUE)` | the same 2PL | 500 | 99 (thinned from 5000) | 0.1056 | no miscalibration found |

All other arguments are the defaults (one chain, `rng = "stream"`, `mh = "newton"`, `moves = TRUE`).

The Gibbs code has not changed since then. The first six replications of each study were run again with the current
version (commit `a7a96a3`) and the same seeds: all 114 ranks are identical.

## What is tested

`cond_gibbs()` picks an update for every block of the model. The three studies cover these updates:

- `gibbs_lca`: `dirichlet` (class weights), `beta` (item probabilities) and `discrete` (class of each person, by
  enumeration). All three are exact conditional draws.
- `gibbs_2pl_gibbs`: `normal` blocks given Pólya–Gamma variables. `a` is truncated at 0, `b` and `theta` are not.
  The default group moves (`moves = TRUE`) are on.
- `gibbs_2pl_collapse`: the sampler in `R/gibbs_grid.R`. `theta` is summed out on a Gauss–Hermite grid (21 nodes
  here) and `(a, b)` are drawn from the marginal posterior by an independence proposal, a random walk, and data
  augmentation sweeps. The grid is an approximation of the integral over `theta`; the sampler is meant to be exact
  for the posterior on that grid.

Not covered: the `mh` blocks (random-walk and Newton proposals for non-conjugate blocks), `gamma`, `invgamma`,
`mvnormal`, `wishart`, `invwishart`, the probit (Albert–Chib) augmentation, ordinal models, and `chains > 1`.
The Geweke tests in `tests/testthat` cover several of these, but most of them run only with `JABA_COND_LONG=true`.

## Design

One replication:

1. Draw the parameters from the prior and simulate data from the model.
2. Run the sampler from its default starting values.
3. Thin the kept draws to L = 99 (see below).
4. For each scalar quantity, the rank is the number of the 99 draws below the true value (0 to 99).

If the sampler draws from the posterior, each rank is uniform on 0, ..., 99.

**Models and priors.**

```r
# latent class model, K = 2, N = 100, J = 6
w ~ dirichlet(rep(1, K))
p ~ beta(1, 1, dim = c(J, K))
cls ~ categorical(w, dim = N) |> enumerate()
y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)

# 2PL, N = 100, J = 5
a ~ normal(1, 0.5, dim = J, lower = 0)
b ~ normal(0, 1.5, dim = J)
theta ~ normal(0, 1, dim = N) |> quadrature()
y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
```

All priors are proper. `|> quadrature()` is ignored by the plain Gibbs sampler (it samples `theta`) and used by
`collapse = TRUE`.

**Label switching.** The latent class posterior is the same when the two class labels are swapped, so ranks of
`w[1]` or `p[1, 1]` mean nothing. Every quantity of this study is label-invariant. Each draw, and the true
value, is relabelled so that "small" is the class with the smaller weight:

- `w_small`: the smaller class weight;
- `p1_small`, `p1_large`: the probability of item 1 in the smaller and in the larger class;
- `pbar_small`, `pbar_large`: the mean item probability in each class;
- `loglik`: the log-likelihood with the classes summed out.

No ordering constraint is put on the sampler itself. A chain that stays in one labelling and a chain that
switches give the same distribution for these quantities.

**Quantities of the 2PL studies.**

- `gibbs_2pl_gibbs`: `a[1]`, `a[2]`, `b[1]`, `b[2]`, `theta[1]`, `theta_sd` (the SD of the 100 abilities) and
  `loglik`, the complete-data log-likelihood `log p(y | a, b, theta)`.
- `gibbs_2pl_collapse`: `a[1]`, `a[2]`, `b[1]`, `b[2]`, `b_mean` (the mean difficulty) and `loglik`, the marginal
  log-likelihood `log p(y | a, b)`. It is computed in the script on a fixed grid of 201 points, not with the
  package's quadrature.

**Thinning.** The integrated autocorrelation time tau of every quantity is estimated from the kept draws (Geyer's
initial monotone sequence; `sbc_tau()` in `sbc_common.R`). The chain is thinned with a fixed spacing of
`n_iter / 99`, counted back from the last draw. The spacing has to be at least 2 times the largest tau. If it is
not, the replication is run again with 4 times the iterations, once. This happened in 4 replications of
`gibbs_lca` and 23 of `gibbs_2pl_collapse`. After that the spacing was at least 2 tau in all 1500 replications
(median spacing / tau: 7.79, 4.89 and 3.65).

**Tests and figures.** The 100 possible ranks are put in 20 bins of 5. The table gives the chi-square test of
uniform bin counts (19 degrees of freedom) for each quantity. The histograms show the 99% binomial band of one
bin. The ECDF plots show the ECDF of the ranks minus the uniform ECDF with a 95% simultaneous band (found by
simulation, as in Säilynoja, Bürkner & Vehtari, 2022). A study has 6 or 7 quantities, so at least one p-value
below 0.05 is expected in about one study out of four even when the sampler is exact. The rule set before the
runs: look for a cause when a p-value is below 0.05 divided by the number of quantities, or when an ECDF leaves
its band.

**Seeds.** Replication `i` uses `set.seed(20261224 + i)` for the prior draw, the data and the sampler.

## Results

Printed by the scripts (`results/*_table.csv`). `mean_rank` is the mean rank divided by 99, `max_ecdf_diff` the
largest distance between the ECDF and the uniform ECDF, `cover50` and `cover90` the shares of ranks in the
central 50 and 90 of the 100 rank values.

### `gibbs_lca`

```
   quantity   n chisq df p_value mean_rank max_ecdf_diff outside_ecdf_band cover50 cover90
    w_small 500 22.16 19 0.27637    0.5217         0.058             FALSE   0.510   0.900
   p1_small 500 20.96 19 0.33902    0.4691         0.058             FALSE   0.486   0.888
   p1_large 500 19.60 19 0.41900    0.4954         0.028             FALSE   0.482   0.906
 pbar_small 500 23.20 19 0.22865    0.4840         0.046             FALSE   0.456   0.898
 pbar_large 500 28.40 19 0.07603    0.4977         0.020             FALSE   0.510   0.878
     loglik 500 12.48 19 0.86410    0.5009         0.026             FALSE   0.492   0.888
```

![](fig/gibbs_lca_hist.png)
![](fig/gibbs_lca_ecdf.png)

### `gibbs_2pl_gibbs`

```
 quantity   n chisq df p_value mean_rank max_ecdf_diff outside_ecdf_band cover50 cover90
     a[1] 500 24.32 19 0.18416    0.5177         0.042             FALSE   0.510   0.916
     a[2] 500 27.52 19 0.09311    0.4994         0.030             FALSE   0.496   0.906
     b[1] 500 20.80 19 0.34796    0.5017         0.024             FALSE   0.500   0.908
     b[2] 500 18.56 19 0.48537    0.4923         0.032             FALSE   0.518   0.910
 theta[1] 500 18.56 19 0.48537    0.4877         0.036             FALSE   0.476   0.886
 theta_sd 500 19.60 19 0.41900    0.5175         0.038             FALSE   0.484   0.894
   loglik 500 11.84 19 0.89235    0.5064         0.026             FALSE   0.492   0.896
```

![](fig/gibbs_2pl_gibbs_hist.png)
![](fig/gibbs_2pl_gibbs_ecdf.png)

### `gibbs_2pl_collapse`

```
 quantity   n chisq df p_value mean_rank max_ecdf_diff outside_ecdf_band cover50 cover90
     a[1] 500 20.08 19  0.3898    0.5194         0.046             FALSE   0.500   0.900
     a[2] 500 14.40 19  0.7599    0.4991         0.016             FALSE   0.502   0.904
     b[1] 500 21.92 19  0.2883    0.5001         0.020             FALSE   0.476   0.910
     b[2] 500 23.20 19  0.2286    0.4879         0.038             FALSE   0.516   0.920
   b_mean 500 26.96 19  0.1056    0.4961         0.022             FALSE   0.502   0.902
   loglik 500 15.68 19  0.6785    0.5237         0.052             FALSE   0.472   0.906
```

In all 500 replications the proposal was re-centred in the burn-in (`adapted = TRUE`). The acceptance rate of
the independence proposal after the burn-in was between 0.131 and 0.529 (median 0.360).

![](fig/gibbs_2pl_collapse_hist.png)
![](fig/gibbs_2pl_collapse_ecdf.png)

## What this shows and what it does not

- Shown: in these two small models the ranks of 19 quantities are consistent with uniform ranks. No p-value is
  below 0.05, no ECDF leaves its band, and no replication failed.
- The size of error this can find is limited. `sbc_selftest.R` runs the same test on a model with a
  known posterior, 400 simulated studies of 500 replications per case (run once, in jaba.rtmb's `bench/sbc`):

  | Posterior draws | Share of studies with p < 0.05 |
  |---|---|
  | exact | 0.0625 |
  | exact, autocorrelated chain thinned by the rule above (100 studies) | 0.0500 |
  | SD 5% too small | 0.1100 |
  | SD 10% too small | 0.4000 |
  | SD 20% too small | 0.9825 |
  | SD 10% too large | 0.2550 |
  | SD 20% too large | 0.8875 |
  | mean off by 0.1 posterior SD | 0.1725 |
  | mean off by 0.2 posterior SD | 0.7600 |
  | mean off by 0.3 posterior SD | 0.9950 |

  So a posterior SD that is wrong by 20%, or a mean that is off by 0.3 SD, would almost surely have been found.
  An SD wrong by 10% could have passed. With 500 replications the standard error of `cover50` is 0.022, of
  `cover90` 0.013 and of `mean_rank` 0.013.
- The 21-node grid of `collapse = TRUE` is an approximation, but its error is too small to see here.
- Not shown: anything about other block types (see "What is tested"), larger models, more classes, or models in
  which the chain mixes badly. SBC checks the sampler on data drawn from the prior; it does not say how long a
  chain has to be for a given data set.
- The retry rule makes the chain length depend on the estimated tau. This is the usual practice, but it is a form
  of selection.

## Files

| File | Content |
|---|---|
| `sbc_common.R` | helpers: tau, thinning, ranks, chi-square test, ECDF band, figures (base R only; the same file is in the other packages) |
| `sbc_gibbs_lca.R` | the latent class study |
| `sbc_gibbs_2pl.R` | the two 2PL studies (`gibbs` or `collapse` as first argument) |
| `sbc_selftest.R` | the helpers on a model with a known posterior |
| `results/<study>.rds` | written by the scripts, not kept in the repository: the contents of the CSV files, the settings and the session information |
| `results/<study>_ranks.csv`, `_info.csv`, `_table.csv`, `.log` | the same as text, and the time of every replication |
| `fig/<study>_hist.png`, `_ecdf.png` | the figures above |

## Running it again

From the package root, with jaba and jaba.ir installed:

```sh
Rscript bench/sbc/sbc_gibbs_lca.R 500 6
Rscript bench/sbc/sbc_gibbs_2pl.R gibbs 500 6
Rscript bench/sbc/sbc_gibbs_2pl.R collapse 500 6
```

The arguments are the number of replications and the number of cores (`parallel::mclapply`, so not on Windows).
Each replication uses one thread (`cond_threads(1)`).

Wall time of the runs reported here, on 5 cores of a 10-core Apple M-series machine (macOS, arm64, R 4.5) that
other jobs were using at the same time: `gibbs_lca` 29.2 minutes, `gibbs_2pl_gibbs` 16.0 minutes,
`gibbs_2pl_collapse` 7.1 minutes. The median time of one replication was 16.1, 9.1 and 3.7 seconds.

`bench` is in `.Rbuildignore`, so this folder is not part of the built package.
