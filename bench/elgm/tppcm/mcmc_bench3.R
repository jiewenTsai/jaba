# MCMC 基準：同一份資料（proto_elgm3.R 的 TPPCM，N × J），聯合模式全部用 NUTS 抽（tmbstan，laplace = FALSE）
# 先驗和 ELGM 原型相同：θ ~ N(0, 1)；la ~ N(h1, e^{h2})，b_l ~ N(h_{2+l}, e^{h6})；h 的平均 N(0, 30)；
# σ 用 PC prior，在 log σ 尺度含 Jacobian（和 hyper_nlp() 相同）
library(RTMB)
n <- as.integer(Sys.getenv("N", "1000"))
n_item <- as.integer(Sys.getenv("J", "30"))
iter <- as.integer(Sys.getenv("ITER", "400"))
chains <- as.integer(Sys.getenv("CHAINS", "1"))
tic <- function() proc.time()[["elapsed"]]
proto_dir <- Sys.getenv("PROTO_DIR", "proto_out")
set.seed(1)
n_step <- 3
n_cat <- n_step + 1
true_sa <- as.numeric(Sys.getenv("SA", "0.3"))
true_sb <- as.numeric(Sys.getenv("SB", "0.5"))
a0 <- matrix(exp(rnorm(n_item * n_step, 0, true_sa)), n_item, n_step)
b0 <- matrix(rnorm(n_item * n_step, rep(c(-1, 0, 1), each = n_item), true_sb), n_item, n_step)
th0 <- rnorm(n)
tppcm_lp <- function(th, a, b) {
  eta <- sapply(seq_len(n_step), \(l) a[l] * (th - b[l]))
  cum <- cbind(0, t(apply(matrix(eta, ncol = n_step), 1, cumsum)))
  cum - apply(cum, 1, max) - log(rowSums(exp(cum - apply(cum, 1, max))))
}
y_wide <- matrix(NA_integer_, n, n_item)
for (i in seq_len(n_item)) {
  lp <- tppcm_lp(th0, a0[i, ], b0[i, ])
  y_wide[, i] <- apply(exp(lp), 1, \(pr) sample.int(n_cat, 1, prob = pr))
}
# 每個類別的指標矩陣（n × J），給向量化的概似用
ind <- lapply(1:n_cat, \(kk) (y_wide == kk) * 1)
u_pc <- 3
lambda_pc <- -log(0.01) / u_pc
nc <- Sys.getenv("NC", "0") == "1"
nll <- function(p) {
  getAll(p)
  # NC = 1：non-centered（la = h1 + σ_a η_a，b = μ_b + σ_b η_b），參考答案用；預設 centered（照模式直接寫）
  if (nc) {
    la <- h[1] + exp(h[2]) * eta_a
    b <- matrix(h[3:5], n_item, 3, byrow = TRUE) + exp(h[6]) * eta_b
  }
  a <- exp(la)
  th_m <- matrix(theta, n, n_item)
  b_m <- function(l) matrix(b[, l], n, n_item, byrow = TRUE)
  a_m <- function(l) matrix(a[, l], n, n_item, byrow = TRUE)
  c1 <- a_m(1) * (th_m - b_m(1))
  c2 <- c1 + a_m(2) * (th_m - b_m(2))
  c3 <- c2 + a_m(3) * (th_m - b_m(3))
  lse <- log(1 + exp(c1) + exp(c2) + exp(c3))
  ll <- sum(ind[[2]] * c1 + ind[[3]] * c2 + ind[[4]] * c3) - sum(lse)
  lp_th <- sum(dnorm(theta, 0, 1, log = TRUE))
  lp_z <- if (nc) {
    sum(dnorm(eta_a, log = TRUE)) + sum(dnorm(eta_b, log = TRUE))
  } else {
    sum(dnorm(la, h[1], exp(h[2]), log = TRUE)) +
      sum(dnorm(b, matrix(h[3:5], n_item, 3, byrow = TRUE), exp(h[6]), log = TRUE))
  }
  s <- h[c(2, 6)]
  lp_h <- sum(dnorm(h[c(1, 3, 4, 5)], 0, 10 * u_pc, log = TRUE)) + sum(log(lambda_pc) - lambda_pc * exp(s) + s)
  -(ll + lp_th + lp_z + lp_h)
}
h_start <- c(0, log(true_sa), -1, 0, 1, log(true_sb))
pars <- if (nc) {
  list(theta = numeric(n), eta_a = (log(a0) - h_start[1]) / true_sa,
    eta_b = (b0 - matrix(h_start[3:5], n_item, 3, byrow = TRUE)) / true_sb, h = h_start)
} else {
  list(theta = numeric(n), la = log(a0), b = b0, h = h_start)
}
t0 <- tic()
obj <- MakeADFun(nll, pars, silent = TRUE)
cat(sprintf("build %.1f s\n", tic() - t0))
t0 <- tic()
for (r in 1:200) g <- obj$gr(obj$par)
cat(sprintf("joint gradient %.2f ms\n", (tic() - t0) / 200 * 1000))
t0 <- tic()
seed <- as.integer(Sys.getenv("SEED", "1"))
fit <- tmbstan::tmbstan(obj, chains = chains, iter = iter, warmup = iter / 2, seed = seed, refresh = 0, cores = chains)
t_all <- tic() - t0
sp <- rstan::get_sampler_params(fit, inc_warmup = TRUE)
td <- unlist(lapply(sp, \(m) m[, "treedepth__"]))
nl <- unlist(lapply(sp, \(m) m[, "n_leapfrog__"]))
sm <- rstan::summary(fit)$summary
h_rows <- grep("^h\\[", rownames(sm))
cat(sprintf("tmbstan %d chain(s) x %d iter: %.1f s wall; leapfrog per iter mean %.1f, treedepth mean %.2f\n",
  chains, iter, t_all, mean(nl), mean(td)))
cat("h mean:", signif(sm[h_rows, "mean"], 5), "\n")
cat("h sd:  ", signif(sm[h_rows, "sd"], 4), "\n")
cat("h n_eff:", round(sm[h_rows, "n_eff"]), " Rhat:", round(sm[h_rows, "Rhat"], 3), "\n")
st <- rstan::get_elapsed_time(fit)
print(st)
cat("h mcse:", signif(sm[h_rows, "se_mean"], 3), "\n")
div <- sum(unlist(lapply(sp, \(m) m[-seq_len(iter / 2), "divergent__"])))
cat(sprintf("divergent transitions after warmup: %d\n", div))
dr <- as.matrix(fit)[, h_rows]
saveRDS(list(mean = sm[h_rows, "mean"], sd = sm[h_rows, "sd"], mcse = sm[h_rows, "se_mean"], n_eff = sm[h_rows, "n_eff"],
  rhat = sm[h_rows, "Rhat"], wall = t_all, elapsed = st, draws = dr, iter = iter, chains = chains, div = div),
  file.path(proto_dir, "el", sprintf("mcmc_%s.rds", Sys.getenv("TAG", "run"))))
