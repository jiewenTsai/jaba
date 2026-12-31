# jaba

> **One graph, multiple psychometric estimation engines — zero Python or Stan required on install.**

`jaba` is the meta-package for the **jaba** probabilistic modeling ecosystem (modeled on `tidyverse` and `cmdstanr`). Loading `library(jaba)` attaches the core modeling graph and inference engines in one call:

| Package | Role | External Runtime Required? |
|---|---|---|
| **`jaba`** | Ecosystem loader, `jaba_sitrep()`, lazy installers (`install_pyjaba()`, `install_nuts()`) | None |
| **`jaba.graph`** | Shared model DSL (`jaba_model()`, `jaba_graph()`, `jaba_data()`, `\|> latent()`, `\|> manifest()`), diagnostics & S3 generics | None (pure R) |
| **`jaba.rcpp`** | Native C++/Rcpp `ecm()` (Gauss-Hermite + SQUAREM) and universal `gibbs()` (Pólya-Gamma / Albert-Chib / conjugate / MH) | None (ready out of the box) |
| **`jaba.torch`** | `variational()` in PyTorch: the posterior as an optimisation problem | Optional — run `install_pyjaba()` |
| **`jaba.nuts`** | Writes the graph as a Stan program (`stan_code()`) and samples it with nutpie or CmdStan: `nuts()` | Optional — run `install_nuts()` |
| **`pyjaba`** | Standalone Python/PyTorch engine; models are declared with `pj.Model` | Python (`torch`, `numpy`, `scipy`) |

## Install

```r
# install.packages("remotes")
remotes::install_github(c("jiewenTsai/jaba.graph", "jiewenTsai/jaba.rcpp", "jiewenTsai/jaba.torch", "jiewenTsai/jaba.nuts", "jiewenTsai/jaba"))
library(jaba)
jaba_sitrep()        # what works on this computer

install_pyjaba()     # once, for variational(): Python with PyTorch, in a folder of its own
install_nuts()       # once, for nuts(): it asks before it installs
```

`jaba.rcpp` is compiled. Windows needs [Rtools](https://cran.r-project.org/bin/windows/Rtools/), macOS the command line tools
(`xcode-select --install` in a terminal). `ecm()` and `gibbs()` need nothing else.

## Quick Start

```r
library(jaba)

# Convert a wide N x J response matrix to long format
d <- jaba_data(Y_matrix)

# Define the model once
m <- jaba_model({
  a     ~ lognormal(0, 0.5, dim = J)
  b     ~ normal(0, 2, dim = J)
  theta ~ normal(0, 1, dim = N) |> latent()
  eta   <- a[item] * (theta[person] - b[item])
  y     ~ bernoulli(logit = eta) |> manifest()
})
g <- jaba_graph(m, d)

# 1. Works immediately with zero Python / Stan (native C++ via jaba.rcpp)
fit_ecm   <- fit(g, ecm())
fit_gibbs <- fit(g, gibbs())

# 2. Optional: enable PyTorch 3-layer & neural IRT/CDM inference
# install_pyjaba()
fit_vi   <- fit(g, variational())
fit_mode <- fit(g, variational(parameters = "point"))

# 3. Optional: NUTS with Stan
# install_nuts()
fit_nuts <- fit(g, nuts())
cat(stan_code(g))
```

## License

GPL (>= 3) — Copyright (c) Jie-Wen Tsai
