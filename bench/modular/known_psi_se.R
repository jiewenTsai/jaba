# V6 的 naive SE 偏大是 bug 還是共用資料的效果（doc3 §5）：把 ψ 固定在真值（第一步的尺度上）只跑第二步，
# 若 jaba 的第二步 SE 正確，實際 SD 應等於平均 SE
# 從套件根目錄執行：Rscript bench/modular/known_psi_se.R（5 核約 1 分鐘）
suppressMessages(pkgload::load_all(".", quiet = TRUE))
beta <- 0.4
lambda <- c(1, 0.8, 0.7, 1, 0.8, 0.7)
sig <- 0.6
s_eta2 <- sqrt(1 + beta^2)
# 第一步的尺度：eta2 的邊際 SD 定為 1，所以 eta2 的負荷乘上 s_eta2
lam1 <- c(lambda[1:3], lambda[4:6] * s_eta2)
m <- jaba_model({
  beta ~ normal(0, 10)
  loc ~ normal(0, 5)
  sc ~ half_normal(1)
  eta1 ~ normal(0, 1, dim = n) |> laplace()
  eta2 ~ normal(loc + beta * eta1, sc, dim = n) |> laplace()
  y ~ normal(lam[ind] * (f1[ind] * eta1[person] + f2[ind] * eta2[person]), sg)
})
one <- function(seed, n = 500) {
  set.seed(seed)
  eta1 <- rnorm(n)
  eta2 <- beta * eta1 + rnorm(n)
  load1 <- c(lambda[1:3], 0, 0, 0)
  load2 <- c(0, 0, 0, lambda[4:6])
  y_wide <- outer(eta1, load1) + outer(eta2, load2) + matrix(rnorm(n * 6, 0, sig), n)
  dat <- list(y = as.vector(y_wide), person = rep(seq_len(n), 6), ind = rep(1:6, each = n),
    f1 = c(1, 1, 1, 0, 0, 0), f2 = c(0, 0, 0, 1, 1, 1), n = n, lam = lam1, sg = sig)
  fit <- suppressMessages(jaba(m, data = dat, method = "ml"))
  c(est = fit$par[["beta"]], se = sqrt(diag(vcov(fit)))[["beta"]])
}
res <- do.call(rbind, parallel::mclapply(1:300, one, mc.cores = 5))
cat(sprintf("target %.4f  mean %.4f  emp SD %.4f  mean SE %.4f  ratio %.3f  (MC SE of ratio about %.3f)\n",
  beta / s_eta2, mean(res[, "est"]), sd(res[, "est"]), mean(res[, "se"]), mean(res[, "se"]) / sd(res[, "est"]),
  1 / sqrt(2 * 299)))
