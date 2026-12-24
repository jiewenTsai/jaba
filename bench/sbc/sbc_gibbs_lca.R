# SBC of the Gibbs sampler cond_gibbs() on a two-class latent class model.
#   Rscript bench/sbc/sbc_gibbs_lca.R [n_rep = 500] [cores = 6]
# Blocks: w dirichlet (conjugate), p beta (conjugate), cls discrete (enumerated).
# The posterior is symmetric in the class labels, so every quantity is label-invariant:
# each draw (and the truth) is relabelled so that "small" is the class with the smaller weight.
suppressPackageStartupMessages({library(jaba.ir); library(jaba)})
cond_threads(1)   # one thread per replication; the replications run in parallel
here <- local({a <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else "bench/sbc"})
source(file.path(here, "sbc_common.R"))
args <- commandArgs(TRUE)
n_rep <- if (length(args) >= 1) as.integer(args[1]) else 500L
cores <- if (length(args) >= 2) as.integer(args[2]) else 6L
name <- if (length(args) >= 3) args[3] else "gibbs_lca"

set <- list(N = 100L, J = 6L, K = 2L, n_iter = 20000L, n_burn = 1000L, retry_mult = 4L, seed0 = 20261224L,
  call = "cond_gibbs(cm, n_iter = 20000, n_burn = 1000, monitor = c(\"w\", \"p\"))")
model <- jaba.ir::jaba_model({
  w ~ dirichlet(rep(1, K))
  p ~ beta(1, 1, dim = c(J, K))
  cls ~ categorical(w, dim = N) |> enumerate()
  y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)
})
person <- rep(seq_len(set$N), times = set$J)
item <- rep(seq_len(set$J), each = set$N)

# label-invariant scalar quantities of (w, p) and the data (ymat: N x J)
quantities <- function(w, p, ymat) {
  o <- order(w)
  l1 <- log(w[1]) + ymat %*% log(p[, 1]) + (1 - ymat) %*% log1p(-p[, 1])
  l2 <- log(w[2]) + ymat %*% log(p[, 2]) + (1 - ymat) %*% log1p(-p[, 2])
  c(w_small = unname(w[o[1]]), p1_small = p[1, o[1]], p1_large = p[1, o[2]], pbar_small = mean(p[, o[1]]),
    pbar_large = mean(p[, o[2]]), loglik = sum(pmax(l1, l2) + log1p(exp(-abs(l1 - l2)))))
}

one <- function(i, seed) {
  set.seed(seed)
  # prior draw, then data
  g <- stats::rgamma(set$K, 1)
  w <- g / sum(g)
  p <- matrix(stats::rbeta(set$J * set$K, 1, 1), set$J, set$K)
  cls <- sample.int(set$K, set$N, replace = TRUE, prob = w)
  y <- stats::rbinom(set$N * set$J, 1, p[cbind(item, cls[person])])
  ymat <- matrix(y, set$N, set$J)
  truth <- quantities(w, p, ymat)
  cm <- cond_model(model, list(y = y, person = person, item = item, N = set$N, J = set$J, K = set$K))
  for (mult in c(1L, set$retry_mult)) {
    fit <- cond_gibbs(cm, n_iter = set$n_iter * mult, n_burn = set$n_burn, monitor = c("w", "p"))
    d <- fit$draws
    q <- t(apply(d, 1, function(r) quantities(r[1:2], matrix(r[-(1:2)], set$J, set$K), ymat)))
    th <- sbc_thin(q)
    if (th$ok) break
  }
  list(ranks = sbc_rank(q[th$keep, , drop = FALSE], truth),
    info = list(n_iter = set$n_iter * mult, spacing = th$spacing, tau_max = th$tau_max, ratio = th$ratio, ok = th$ok,
      w_small_true = truth[["w_small"]]))
}

dir.create(file.path(here, "results"), showWarnings = FALSE)
log <- file.path(here, "results", paste0(name, ".log"))
unlink(log)
t0 <- proc.time()[["elapsed"]]
res <- sbc_run(one, n_rep, set$seed0, cores, log)
sbc_finish(res, name, here, "jaba cond_gibbs(), latent class model (K = 2)", set, proc.time()[["elapsed"]] - t0)
