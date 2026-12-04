# Ex6.17 三層成長模式的 SEM 寫法：beta0_k、beta1_k（第 3 層）與 beta0_j、beta1_j（第 2 層）是潛在變數。
# 和 Ex6.16a 是同一個模式；全部隨機效果用 Laplace
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.17")
l2 <- cluster_index(d$level2id)
l3 <- cluster_index(d$level3id)
J <- max(l2)
K <- max(l3)
dk <- as.numeric(cluster_value(d$d_k, l3) == max(d$d_k))
# 每個人屬於哪個第 3 層叢集
k_of_j <- as.integer(tapply(l3, l2, \(v) v[1]))

code <- nimbleCode({
  # 第 3 層：beta0_k ~ 1 d_k；beta1_k ~ 1 d_k；兩者相關
  for (k in 1:K) {
    beta0_k[k] ~ dnorm(g00 + g01 * dk[k], sd = tau0_k)
    beta1_k[k] ~ dnorm(g10 + g11 * dk[k] + r_k * (beta0_k[k] - g00 - g01 * dk[k]), sd = tau1c_k)
  }
  # 第 2 層：beta0_j ~ 1@beta0_k；beta1_j ~ 1@beta1_k；兩者相關
  for (j in 1:J) {
    beta0_j[j] ~ dnorm(beta0_k[kj[j]], sd = tau0_j)
    beta1_j[j] ~ dnorm(beta1_k[kj[j]] + r_j * (beta0_j[j] - beta0_k[kj[j]]), sd = tau1c_j)
  }
  # 第 1 層：y_i ~ 1@beta0_j time_i@beta1_j
  for (i in 1:N) {
    y[i] ~ dnorm(beta0_j[l2[i]] + beta1_j[l2[i]] * time[i], sd = s_y)
  }
})

dat <- list(y = d$y_i, time = d$time_i, dk = dk, l2 = l2, kj = k_of_j, N = nrow(d), J = J, K = K)
inits <- list(g00 = mean(d$y_i, na.rm = TRUE), s_y = 3.5, tau0_k = 1.5, tau1c_k = 0.3, r_k = 0, tau0_j = 3,
  tau1c_j = 0.2, r_j = 0)

fit <- timed_ml(code, dat, inits = inits,
  latent = list(random = c("beta0_k", "beta1_k", "beta0_j", "beta1_j", "y")))
print(fit)
est <- flat_values(fit)
est["var_b0k"] <- est["tau0_k"]^2
est["cov_b01k"] <- est["r_k"] * est["tau0_k"]^2
est["var_b1k"] <- est["r_k"]^2 * est["tau0_k"]^2 + est["tau1c_k"]^2
est["var_b0j"] <- est["tau0_j"]^2
est["cov_b01j"] <- est["r_j"] * est["tau0_j"]^2
est["var_b1j"] <- est["r_j"]^2 * est["tau0_j"]^2 + est["tau1c_j"]^2
est["var_e"] <- est["s_y"]^2

blimp <- parse_blimp_out("6.17")
map <- list(g00 = "beta0_k::Intercept", g01 = "beta0_k::d_k.1", var_b0k = "beta0_k::Residual Var.",
  g10 = "beta1_k::Intercept", g11 = "beta1_k::d_k.1", var_b1k = "beta1_k::Residual Var.",
  cov_b01k = "Cov(beta0_k,beta1_k)", var_b0j = "beta0_j::Residual Var.", var_b1j = "beta1_j::Residual Var.",
  cov_b01j = "Cov(beta0_j,beta1_j)", var_e = "y_i::Residual Var.")
cmp <- compare_blimp(est, blimp, map)
write_results("ex6_17", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d$y_i)))
