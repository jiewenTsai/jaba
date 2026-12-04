# Ex6.13 有調節的 1-1-1 中介：叢集層的 w_j（總平均數置中）預測 mmean_j 與 a 路徑 alpha_j。
# 其餘同 Ex6.12；w_j 有缺失，由自己的常態模式積分掉
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.13")
cl <- cluster_index(d$level2id)
J <- max(cl)

code <- nimbleCode({
  for (j in 1:J) {
    w[j] ~ dnorm(mu_w, sd = s_w)
    xmean[j] ~ dnorm(mu_x, sd = sd_xm)
    mmean[j] ~ dnorm(mu_m + g_mw * (w[j] - mu_w), sd = sd_mm)
    ymean[j] ~ dnorm(mu_y, sd = sd_ym)
    tau[j] ~ dnorm(mu_tau, sd = sd_tau)
    # alpha 與 beta 相關：beta | alpha 的條件迴歸
    alpha[j] ~ dnorm(mu_alpha + product * (w[j] - mu_w), sd = sd_alpha)
    beta[j] ~ dnorm(mu_beta + k_ab * (alpha[j] - mu_alpha - product * (w[j] - mu_w)), sd = sd_betac)
  }
  for (i in 1:N) {
    x[i] ~ dnorm(xmean[cl[i]], sd = s_x)
    m[i] ~ dnorm(mmean[cl[i]] + alpha[cl[i]] * (x[i] - xmean[cl[i]]), sd = s_m)
    y[i] ~ dnorm(ymean[cl[i]] + beta[cl[i]] * (m[i] - mmean[cl[i]]) + tau[cl[i]] * (x[i] - xmean[cl[i]]), sd = s_y)
  }
})

w <- cluster_value(d$w_j, cl)
dat <- list(w = w, y = d$y_i, m = d$m_i, x = d$x_i, cl = cl, N = nrow(d), J = J)
inits <- list(mu_x = mean(d$x_i, na.rm = TRUE), mu_m = mean(d$m_i, na.rm = TRUE), mu_y = mean(d$y_i, na.rm = TRUE),
  sd_xm = 1, sd_mm = 1, sd_ym = 0.3, sd_tau = 0.05, sd_alpha = 0.3, sd_betac = 0.05, k_ab = 0,
  s_x = sd(d$x_i, na.rm = TRUE), s_m = sd(d$m_i, na.rm = TRUE), s_y = sd(d$y_i, na.rm = TRUE),
  mu_alpha = 0.5, mu_beta = 0, mu_tau = 0, mu_w = mean(w, na.rm = TRUE),
  s_w = sd(w, na.rm = TRUE))

# 自動分層會把 ymean、tau、alpha 放進求積、其餘放 Laplace，同一叢集被拆成兩種方法，求積的重新置中失敗
# （convergence 1，梯度 1e11；見 notes）。全部放 Laplace
fit <- timed_ml(code, dat, inits = inits,
  latent = list(random = c("w", "xmean", "mmean", "ymean", "tau", "alpha", "beta", "x", "m", "y")))
print(fit)
est <- flat_values(fit)
est["var_alpha"] <- est["sd_alpha"]^2
est["cov_ab"] <- est["k_ab"] * est["sd_alpha"]^2
est["var_beta"] <- est["k_ab"]^2 * est["sd_alpha"]^2 + est["sd_betac"]^2
est["var_tau"] <- est["sd_tau"]^2
est["var_xmean"] <- est["sd_xm"]^2
est["var_mmean"] <- est["sd_mm"]^2
est["var_ymean"] <- est["sd_ym"]^2
est["var_ex"] <- est["s_x"]^2
est["var_em"] <- est["s_m"]^2
est["var_ey"] <- est["s_y"]^2
# 平均間接效果：E(alpha_j beta_j) = mu_alpha mu_beta + Cov(alpha, beta)
est["ab_med"] <- est["mu_alpha"] * est["mu_beta"] + est["cov_ab"]
# w 的 ±1 SD 處的條件間接效果
est["w_stddev"] <- est["s_w"]
est["ab_low"] <- (est["mu_alpha"] - est["product"] * est["s_w"]) * est["mu_beta"] + est["cov_ab"]
est["ab_high"] <- (est["mu_alpha"] + est["product"] * est["s_w"]) * est["mu_beta"] + est["cov_ab"]
est["var_w"] <- est["s_w"]^2

blimp <- parse_blimp_out("6.13")
map <- list(mu_alpha = "alpha_j::Intercept", var_alpha = "alpha_j::Residual Var.", mu_beta = "beta_j::Intercept",
  var_beta = "beta_j::Residual Var.", mu_tau = "tau_j::Intercept", var_tau = "tau_j::Residual Var.",
  mu_m = "mmean_j::Intercept", var_mmean = "mmean_j::Residual Var.", mu_x = "xmean_j::Intercept",
  var_xmean = "xmean_j::Residual Var.", mu_y = "ymean_j::Intercept", var_ymean = "ymean_j::Residual Var.",
  cov_ab = "Cov(alpha_j,beta_j)", var_ex = "x_i::Residual Var.", var_em = "m_i::Residual Var.",
  var_ey = "y_i::Residual Var.", product = "alpha_j::w_j", g_mw = "mmean_j::w_j", mu_w = "w_j::Intercept",
  var_w = "w_j::Residual Var.", w_stddev = "w_stddev", ab_low = "ab_low", ab_med = "ab_med", ab_high = "ab_high")
cmp <- compare_blimp(est, blimp, map)
write_results("ex6_13", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d[c("y_i", "m_i", "x_i")])) + sum(is.na(w)))
