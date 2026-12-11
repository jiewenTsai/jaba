# doc3 §5：兩步估計的 beta 落在第一步的尺度上。全部負荷自由時第一步定 eta 的邊際 SD = 1（beta 約 0.4 / sqrt(1.16)）；
# 用 fix() 固定標記指標的負荷時回到原單位（實測 n = 2000：0.410，SE 0.028）。從套件根目錄執行
suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(3)
n <- 2000
lambda <- c(1, 0.8, 0.7, 1, 0.8, 0.7)
eta1 <- rnorm(n)
eta2 <- 0.4 * eta1 + rnorm(n)
load1 <- c(lambda[1:3], 0, 0, 0)
load2 <- c(0, 0, 0, lambda[4:6])
y_wide <- outer(eta1, load1) + outer(eta2, load2) + matrix(rnorm(n * 6, 0, 0.6), n)
dat <- list(y = as.vector(y_wide), person = rep(seq_len(n), 6), ind = rep(1:6, each = n),
  f1 = c(1, 1, 1, 0, 0, 0), f2 = c(0, 0, 0, 1, 1, 1), n = n, n_ind = 6)
m_std <- jaba_model({
  nu ~ normal(0, 10, dim = n_ind) |> cut(se = "sandwich")
  lambda ~ normal(0, 10, dim = n_ind) |> cut()
  sigma ~ half_normal(10, dim = n_ind) |> cut()
  beta ~ normal(0, 10)
  eta1 ~ normal(0, 1, dim = n) |> laplace()
  eta2 ~ normal(beta * eta1, 1, dim = n) |> laplace()
  y ~ normal(nu[ind] + lambda[ind] * (f1[ind] * eta1[person] + f2[ind] * eta2[person]), sigma[ind])
})
m_marker <- jaba_model({
  nu ~ normal(0, 10, dim = n_ind) |> cut(se = "sandwich")
  lambda ~ normal(0, 10, dim = n_ind) |> fix(c(1, NA, NA, 1, NA, NA)) |> cut()
  sigma ~ half_normal(10, dim = n_ind) |> cut()
  beta ~ normal(0, 10)
  s1 ~ half_normal(5)
  s2 ~ half_normal(5)
  eta1 ~ normal(0, s1, dim = n) |> laplace()
  eta2 ~ normal(beta * eta1, s2, dim = n) |> laplace()
  y ~ normal(nu[ind] + lambda[ind] * (f1[ind] * eta1[person] + f2[ind] * eta2[person]), sigma[ind])
})
for (m in list(standardized = m_std, marker = m_marker)) {
  fit <- suppressMessages(jaba(m, data = dat, method = "ml"))
  print(round(fit$par, 4))
  print(round(sqrt(diag(vcov(fit))), 4))
}
