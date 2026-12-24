# SBC of cond_gibbs() on a 2PL model, two samplers on the same model and prior:
#   Rscript bench/sbc/sbc_gibbs_2pl.R gibbs    [n_rep = 500] [cores = 6]   Polya-Gamma Gibbs (default)
#   Rscript bench/sbc/sbc_gibbs_2pl.R collapse [n_rep = 500] [cores = 6]   collapse = TRUE (R/gibbs_grid.R)
# "gibbs": a, b, theta are normal blocks given Polya-Gamma variables (a truncated at 0); theta is sampled.
# "collapse": theta is summed out on a Gauss-Hermite grid and (a, b) are sampled from the marginal
# posterior by independence / random-walk Metropolis-Hastings and data augmentation sweeps.
suppressPackageStartupMessages({library(jaba.ir); library(jaba)})
cond_threads(1)   # one thread per replication; the replications run in parallel
here <- local({a <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else "bench/sbc"})
source(file.path(here, "sbc_common.R"))
args <- commandArgs(TRUE)
variant <- if (length(args) >= 1) match.arg(args[1], c("gibbs", "collapse")) else "gibbs"
n_rep <- if (length(args) >= 2) as.integer(args[2]) else 500L
cores <- if (length(args) >= 3) as.integer(args[3]) else 6L
name <- if (length(args) >= 4) args[4] else paste0("gibbs_2pl_", variant)

set <- list(variant = variant, N = 100L, J = 5L, n_iter = 5000L, n_burn = 1000L, retry_mult = 4L, seed0 = 20261224L,
  call = if (variant == "gibbs") "cond_gibbs(cm, n_iter = 5000, n_burn = 1000)" else
    "cond_gibbs(cm, n_iter = 5000, n_burn = 1000, collapse = TRUE)")
model <- jaba.ir::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})
N <- set$N
J <- set$J
person <- rep(seq_len(N), times = J)
item <- rep(seq_len(J), each = N)

# normal(m, s) truncated to (0, Inf), by rejection
rtnorm0 <- function(n, m, s) {
  x <- numeric(0)
  while (length(x) < n) {
    z <- stats::rnorm(4 * n, m, s)
    x <- c(x, z[z > 0])
  }
  x[seq_len(n)]
}
# complete-data log-likelihood log p(y | a, b, theta)
loglik_full <- function(a, b, theta, y) {
  eta <- a[item] * (theta[person] - b[item])
  sum(y * eta - log1p(exp(eta)))
}
# marginal log-likelihood log p(y | a, b), theta ~ N(0, 1) integrated on a fine fixed grid
# (201 equally spaced points on [-8, 8]; independent of the package's quadrature)
grid_t <- seq(-8, 8, length.out = 201)
grid_lw <- stats::dnorm(grid_t, log = TRUE) + log(grid_t[2] - grid_t[1])
loglik_marg <- function(a, b, ymat) {
  eta <- outer(grid_t, b, "-") * rep(a, each = length(grid_t))      # nodes x J
  lp1 <- -log1p(exp(-eta))
  lp0 <- -log1p(exp(eta))
  ll <- ymat %*% t(lp1) + (1 - ymat) %*% t(lp0)                     # N x nodes
  ll <- sweep(ll, 2, grid_lw, "+")
  m <- apply(ll, 1, max)
  sum(m + log(rowSums(exp(ll - m))))
}

one <- function(i, seed) {
  set.seed(seed)
  a <- rtnorm0(J, 1, 0.5)
  b <- stats::rnorm(J, 0, 1.5)
  theta <- stats::rnorm(N)
  y <- stats::rbinom(N * J, 1, stats::plogis(a[item] * (theta[person] - b[item])))
  ymat <- matrix(y, N, J)
  cm <- cond_model(model, list(y = y, person = person, item = item, N = N, J = J))
  ia <- paste0("a[", seq_len(J), "]")
  ib <- paste0("b[", seq_len(J), "]")
  it <- paste0("theta[", seq_len(N), "]")
  for (mult in c(1L, set$retry_mult)) {
    if (variant == "gibbs") {
      fit <- cond_gibbs(cm, n_iter = set$n_iter * mult, n_burn = set$n_burn)
      d <- fit$draws
      q <- cbind(d[, c("a[1]", "a[2]", "b[1]", "b[2]", "theta[1]")], theta_sd = apply(d[, it], 1, stats::sd),
        loglik = vapply(seq_len(nrow(d)), function(r) loglik_full(d[r, ia], d[r, ib], d[r, it], y), numeric(1)))
      truth <- c(a[1], a[2], b[1], b[2], theta[1], stats::sd(theta), loglik_full(a, b, theta, y))
      th <- sbc_thin(q)
      qk <- q[th$keep, , drop = FALSE]
    } else {
      fit <- cond_gibbs(cm, n_iter = set$n_iter * mult, n_burn = set$n_burn, collapse = TRUE)
      d <- fit$draws
      # tau from the parameters; the marginal log-likelihood is computed for the thinned draws only
      th <- sbc_thin(d[, c(ia, ib)])
      dk <- d[th$keep, , drop = FALSE]
      qk <- cbind(dk[, c("a[1]", "a[2]", "b[1]", "b[2]")], b_mean = rowMeans(dk[, ib]),
        loglik = vapply(seq_len(nrow(dk)), function(r) loglik_marg(dk[r, ia], dk[r, ib], ymat), numeric(1)))
      truth <- c(a[1], a[2], b[1], b[2], mean(b), loglik_marg(a, b, ymat))
    }
    if (th$ok) break
  }
  info <- list(n_iter = set$n_iter * mult, spacing = th$spacing, tau_max = th$tau_max, ratio = th$ratio, ok = th$ok)
  if (variant == "collapse") info <- c(info, list(accept = fit$accept, accept_rw = fit$accept_rw, adapted = isTRUE(fit$adapted),
    n_nodes = fit$n_nodes[1]))
  list(ranks = sbc_rank(qk, truth), info = info)
}

dir.create(file.path(here, "results"), showWarnings = FALSE)
log <- file.path(here, "results", paste0(name, ".log"))
unlink(log)
t0 <- proc.time()[["elapsed"]]
res <- sbc_run(one, n_rep, set$seed0, cores, log)
sbc_finish(res, name, here, sprintf("jaba cond_gibbs(%s), 2PL", if (variant == "gibbs") "" else "collapse = TRUE"), set,
  proc.time()[["elapsed"]] - t0)
