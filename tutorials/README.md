# Tutorials

Start with the [quick start](quickstart.md) ([中文](quickstart-zh.md)): regression, lmer and glmer
models, Rasch, 2PL and latent classes in the embedded syntax, `jaba_model()` and `jaba()`.

## Comparison tutorials

Each tutorial fits one model twice: with a specialized package and with jaba, from a model
in jaba's embedded syntax (`jaba_model()`). It compares the estimates, the standard errors and the time, and shows which layer each
unknown goes in.

| Tutorial | Other package | Model | Estimator there |
|---|---|---|---|
| [compare-tppcm.md](compare-tppcm.md) | tppcm (on TAM) | two-parameter partial credit model | MML, EM over fixed nodes |
| [compare-birtRcpp.md](compare-birtRcpp.md) | birtRcpp | responses and response times (van der Linden, 2007) | MML by ECM in C++ |
| [compare-birt.md](compare-birt.md) | birt | the same model, from the JAGS code birt writes | MML by per-person AGHQ in RTMB |
| [compare-kits.md](compare-kits.md) | kits | partial credit model; two cohorts in one model | CML |
| [compare-gdina.md](compare-gdina.md) | GDINA | DINA, higher-order DINA (attributes as `dbern` nodes), LCDM | MML, EM over the 2^K profiles |
| [compare-mixtures.md](compare-mixtures.md) | mclust, lcmm | latent profile analysis; growth mixture model | EM; ML with analytic random effects |
| [compare-mplus.md](compare-mplus.md) | Mplus 8.8 | 25 User's Guide examples (regression, CFA, IRT, growth, mixtures, multilevel, missing data) and what jaba cannot do | ML, EM, numerical integration |

## Three-layer models

- [tppcm-random-items.md](tppcm-random-items.md): the TPPCM with random item parameters.
  `theta` by adaptive quadrature, item parameters by Laplace, their means and SDs by ML or
  ELGM. Compares the two Laplace engines (`laplace_engine = "louis"` and `"tmb"`).

The `.qmd` files are the sources; render one with `quarto render compare-tppcm.qmd`. They need
the other packages installed (`TAM`, `CDM`, `tppcm`, `birtRcpp`, `birt`, `kits`, `GDINA`, `mclust`, `lcmm`). Times are
from one run on one machine and only their relative sizes are meaningful.
