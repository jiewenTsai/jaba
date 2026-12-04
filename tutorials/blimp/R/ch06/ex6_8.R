# Ex6.8 位置–尺度模式：叢集的對數殘差變異數 logvar_j 有自己的迴歸（d_j），也和 beta0_j、beta1_j 相關；
# 第 1 層的對數變異數另外隨 x1 的組內離差變動
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.8")
cl <- cluster_index(d$level2id)
J <- max(cl)
x3 <- cluster_value(d$x3_j, cl)
dj <- cluster_value(d$d_j, cl)

code <- nimbleCode({
  for (j in 1:J) {
    x3[j] ~ dnorm(mu_x3 + g31 * (dj[j] - d_bar), sd = s_x3)
    m1[j] <- mu_x1 + g13 * (x3[j] - mu_x3) + g14 * (dj[j] - d_bar) + u_x1[j]
    u_x1[j] ~ dnorm(0, sd = tau_x1)
    u_x2[j] ~ dnorm(0, sd = tau_x2)
    # 三個相關的叢集效果，寫成條件迴歸的鏈：b0；b1 | b0；w | b0, b1
    b0[j] ~ dnorm(0, sd = tau0)
    b1[j] ~ dnorm(k10 * b0[j], sd = tau1c)
    w[j] ~ dnorm(k20 * b0[j] + k21 * b1[j], sd = tau2c)
    beta0[j] <- gamma00 + gamma01 * (x3[j] - mu_x3) + gamma02 * (dj[j] - d_bar) + b0[j]
    beta1[j] <- gamma10 + b1[j]
    logvar[j] <- omega0 + omega1 * (dj[j] - d_bar) + w[j]
  }
  for (i in 1:N) {
    x1[i] ~ dnorm(m1[cl[i]], sd = s_x1)
    x2[i] ~ dnorm(mu_x2 + g21 * (x1[i] - m1[cl[i]]) + g22 * (m1[cl[i]] - mu_x1) + g23 * (x3[cl[i]] - mu_x3) +
      g24 * (dj[cl[i]] - d_bar) + u_x2[cl[i]], sd = s_x2)
    y[i] ~ dnorm(beta0[cl[i]] + beta1[cl[i]] * (x1[i] - m1[cl[i]]) + b2 * (x2[i] - mu_x2),
      sd = exp(0.5 * (logvar[cl[i]] + lambda1 * (x1[i] - m1[cl[i]]))))
  }
})

dat <- list(y = d$y_i, x1 = d$x1_i, x2 = d$x2_i, x3 = x3, dj = dj, cl = cl, N = nrow(d), J = J,
  d_bar = mean(dj))
inits <- list(mu_x3 = mean(x3, na.rm = TRUE), s_x3 = sd(x3, na.rm = TRUE), mu_x1 = mean(d$x1_i, na.rm = TRUE),
  s_x1 = sd(d$x1_i, na.rm = TRUE), mu_x2 = mean(d$x2_i, na.rm = TRUE), s_x2 = sd(d$x2_i, na.rm = TRUE),
  gamma00 = mean(d$y_i, na.rm = TRUE), omega0 = log(0.36), tau2c = 0.3, tau0 = 0.5, tau1c = 0.1, tau_x1 = 0.5,
  tau_x2 = 0.5, k10 = 0, k20 = 0, k21 = 0, lambda1 = 0)

fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
# 三個叢集效果的共變矩陣：L = [[1,0,0],[k10,1,0],[k20 + k21 k10, k21, 1]]，Sigma = L D L'
lmat <- matrix(c(1, est["k10"], est["k20"] + est["k21"] * est["k10"], 0, 1, est["k21"], 0, 0, 1), 3, 3)
sig <- lmat %*% diag(c(est["tau0"], est["tau1c"], est["tau2c"])^2) %*% t(lmat)
est["var_b0"] <- sig[1, 1]
est["var_b1"] <- sig[2, 2]
est["var_w"] <- sig[3, 3]
est["cov_b01"] <- sig[1, 2]
est["cov_b0w"] <- sig[1, 3]
est["cov_b1w"] <- sig[2, 3]
est["cor_b01"] <- sig[1, 2] / sqrt(sig[1, 1] * sig[2, 2])

blimp <- parse_blimp_out("6.8")
map <- list(gamma00 = "beta0_j::Intercept", gamma01 = "beta0_j::x3_j", gamma02 = "beta0_j::d_j",
  var_b0 = "beta0_j::Residual Var.", gamma10 = "beta1_j::Intercept", var_b1 = "beta1_j::Residual Var.",
  b2 = "y_i::x2_i", omega0 = "logvar_j::Intercept", omega1 = "logvar_j::d_j", var_w = "logvar_j::Residual Var.",
  lambda1 = "var(y_i)::x1_i", cov_b01 = "Cov(beta0_j,beta1_j)", cov_b0w = "Cov(beta0_j,logvar_j)",
  cov_b1w = "Cov(beta1_j,logvar_j)", cor_b01 = "Cor(beta0_j,beta1_j)")
cmp <- compare_blimp(est, blimp, map)
write_results("ex6_8", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d[c("y_i", "x1_i", "x2_i")])) + sum(is.na(x3)))
