# Ex6.10 潛在脈絡效果：x_i 以潛在叢集平均數 mu_xj 分成組內與組間兩部分，
# y = b00 + b0_j + (beta_w + b1_j)(x - mu_xj) + beta_b (mu_xj - mu_x) + e；contextual = beta_b - beta_w
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.10")
cl <- cluster_index(d$level2id)
J <- max(cl)

code <- nimbleCode({
  for (j in 1:J) {
    u_x[j] ~ dnorm(0, sd = tau_x)
    mx[j] <- mu_x + u_x[j]
    b0[j] ~ dnorm(0, sd = tau0)
    b1[j] ~ dnorm(k10 * b0[j], sd = tau1c)
  }
  for (i in 1:N) {
    x[i] ~ dnorm(mx[cl[i]], sd = s_x)
    y[i] ~ dnorm(b00 + b0[cl[i]] + (beta_w + b1[cl[i]]) * (x[i] - mx[cl[i]]) + beta_b * (mx[cl[i]] - mu_x),
      sd = s_y)
  }
  contextual <- beta_b - beta_w
})

dat <- list(y = d$y_i, x = d$x_i, cl = cl, N = nrow(d), J = J)
inits <- list(mu_x = mean(d$x_i, na.rm = TRUE), s_x = sd(d$x_i, na.rm = TRUE), tau_x = 1,
  b00 = mean(d$y_i, na.rm = TRUE), s_y = sd(d$y_i, na.rm = TRUE), tau0 = 0.5, tau1c = 0.05, k10 = 0)

fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
est["var_b0"] <- est["tau0"]^2
est["cov_b01"] <- est["k10"] * est["tau0"]^2
est["var_b1"] <- est["k10"]^2 * est["tau0"]^2 + est["tau1c"]^2
est["var_e"] <- est["s_y"]^2
est["contextual"] <- est["beta_b"] - est["beta_w"]
est["var_x_l1"] <- est["s_x"]^2
est["var_x_l2"] <- est["tau_x"]^2

blimp <- parse_blimp_out("6.10")
map <- list(b00 = "y_i::Intercept", beta_w = "y_i::x_i", beta_b = "y_i::x_i.mean[level2id]",
  contextual = "contextual", var_b0 = "y_i::L2 : Var(Intercept)", cov_b01 = "y_i::L2 : Cov(x_i,Intercept)",
  var_b1 = "y_i::L2 : Var(x_i)", var_e = "y_i::Residual Var.", mu_x = "x_i::Grand Mean",
  var_x_l1 = "x_i::Residual Var.", var_x_l2 = "Level 2:Residual Var.")
cmp <- compare_blimp(est, blimp, map)
# 預測變數模式的兩個 Residual Var. 同名：第 2 層的那一列另外取
b2 <- blimp[blimp$block == "x_i" & blimp$parameter == "Residual Var.", ]
cmp[cmp$parameter == "var_x_l2", c("blimp", "blimp_sd")] <- b2[2, c("estimate", "sd")]
cmp$diff_sd <- (cmp$jaba - cmp$blimp) / cmp$blimp_sd
write_results("ex6_10", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d[c("y_i", "x_i")])))
