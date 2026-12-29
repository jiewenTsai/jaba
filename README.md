# jaba

> **One graph, multiple psychometric estimation engines — zero Python or Stan required on install.**

`jaba` is the meta-package for the **jaba** probabilistic modeling ecosystem (modeled on `tidyverse` and `cmdstanr`). Loading `library(jaba)` attaches the core modeling graph and inference engines in one call:

| Package | Role | External Runtime Required? |
|---|---|---|
| **`jaba`** | Ecosystem loader, `jaba_sitrep()`, lazy installers (`install_pyjaba()`, `install_tmbstan()`) | None |
| **`jaba.graph`** | Shared model DSL (`jaba_model()`, `jaba_graph()`, `jaba_data()`, `\|> latent()`, `\|> manifest()`), diagnostics & S3 generics | None (pure R) |
| **`jaba.rcpp`** | Native C++/Rcpp `ecm()` (Gauss-Hermite + SQUAREM) and universal `gibbs()` (Pólya-Gamma / Albert-Chib / conjugate / MH) | None (ready out of the box) |
| **`jaba.torch`** | Persistent PyTorch 3-layer `cvb()` (AGHQ + sparse Hessian / Louis-GGN + PSIS) and unified `iwvi()` / `gvaq()` / `amvi()` | Optional — run `install_pyjaba()` |
| **`jaba.nuts`** | RTMB + `tmbstan` HMC/NUTS (`nuts(laplace = FALSE \| TRUE)`) | Optional — run `install_tmbstan()` |
| **`pyjaba`** | Standalone Python/PyTorch engine sharing the exact same DSL & SSOT core | Python (`torch`, `numpy`, `scipy`) |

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
fit_cvb  <- fit(g, cvb())
fit_iwvi <- fit(g, iwvi(K = 16, rule = "mc"))

# 3. Optional: enable RTMB + Stan NUTS
# install_tmbstan()
fit_nuts <- fit(g, nuts(laplace = TRUE))
```

## License

GPL (>= 3) — Copyright (c) Jie-Wen Tsai
