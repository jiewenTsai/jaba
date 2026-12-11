# TPPCM three-layer ELGM prototype

Standalone prototypes for task #57: a TPPCM with random item parameters fitted by ELGM.
Three layers:

- θ: adaptive Gauss–Hermite quadrature, re-placed at each outer node.
- Item parameters ψ (6 per item): structured Laplace (Louis Hessian, adjoint gradient).
- Hyperparameters h (6): AGHQ or sparse grid, with a PC prior on σ.

These scripts are experiments, not package code. Nothing here is called by jaba.

## Files

- `proto_elgm7.R`: the ELGM prototype, version 7. Adds two corrections:
  - Importance-sampling correction of the ψ-layer Laplace (lab log E19, E21, E23, E24).
  - An outer layer for skewed log σ posteriors: asymmetric AGHQ scales (E20) and outer importance sampling with a two-piece Student-t proposal (E22).
- `mcmc_bench3.R`: the NUTS reference (tmbstan, `laplace = FALSE`) on the same data and prior.

## Running

Every run uses single-threaded BLAS. Results go under `PROTO_DIR`:

- `el7/elgm7_<TAG>.rds` from `proto_elgm7.R`.
- `el/mcmc_<TAG>.rds` from `mcmc_bench3.R`.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PROTO_DIR=/path/to/out \
  N=1000 J=30 Q=5 GRIDS=sparse:4 CORES=5 ISMODE=shift ISFIT=1 TAG=big_full \
  Rscript proto_elgm7.R
```

### Data and grid

| Variable | Default | Meaning |
|---|---|---|
| `N`, `J` | 200, 5 | Persons and items |
| `SA`, `SB` | 0.3, 0.5 | True σ of log a and of b |
| `Q` | 10 | θ quadrature points |
| `GRIDS` | | Outer grids, for example `sparse:4` or `product:3` |
| `CORES` | 1 | Workers |
| `TAG` | | Output tag |
| `LOAD=<tag>` | | Reads `PROTO_DIR/el/elgm6_<tag>.rds` (mode, Hessian, ψ̂) and skips the mode stage |

### ψ-layer importance sampling

| Variable | Default | Meaning |
|---|---|---|
| `ISMODE` | `full` | `full`, `block` or `shift` |
| `NIS` | 400 | Draws for the full proposal |
| `NISB` | 200 | Draws per block |
| `ISSEED` | | Seed for the fixed draws |
| `ISDIAG` | 1 | Runs IS at the mode and at ±1 SD per dimension (13 points) and fits a quadratic c(h) |
| `ISFIT=1` | | Adds the fitted c(h) at every grid node |
| `ISGRID=1` | | Runs IS at every grid node instead |

### Outer layer for skewed posteriors

| Variable | Default | Meaning |
|---|---|---|
| `ASYM="3:3,3:5"` | | Asymmetric AGHQ with σ± scales. `ASYM_TOL` (default 1.15) marks skewed directions |
| `OIS=<draws>` | | Outer importance sampling. Needs `ASYM` |
| `OIS_DF` | 4 | Proposal degrees of freedom |
| `OIS_INFL` | 1.2 | Proposal scale inflation |
| `OIS_SEED` | 11 | Proposal seed |

## Earlier versions

The full working folder, with versions 1–6, mode caches, MCMC references and logs, is kept untracked in `lab-log/proto_2026-12-07/`.
