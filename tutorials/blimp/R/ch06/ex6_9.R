# Ex6.9 隨機效果預測第 2 層結果 y2_j：Ex6.4 的多層 SEM 加上 y2_j ~ beta0_j beta1_j x3_j（distal outcome）
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.9")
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
    # 第 2 層模式：beta0_j ~ 1 x3_j d_j；beta1_j ~ 1；兩者相關（beta1 | beta0 的條件迴歸）
    beta0[j] ~ dnorm(gamma00 + gamma01 * (x3[j] - mu_x3) + gamma02 * (dj[j] - d_bar), sd = tau0)
    beta1[j] ~ dnorm(gamma10 + k10 * (beta0[j] - gamma00 - gamma01 * (x3[j] - mu_x3) -
      gamma02 * (dj[j] - d_bar)), sd = tau1c)
    # 第 2 層結果：叢集的截距與斜率當預測變數
    y2[j] ~ dnorm(c0 + c1 * beta0[j] + c2 * beta1[j] + c3 * (x3[j] - mu_x3), sd = s_y2)
  }
  for (i in 1:N) {
    x1[i] ~ dnorm(m1[cl[i]], sd = s_x1)
    x2[i] ~ dnorm(mu_x2 + g21 * (x1[i] - m1[cl[i]]) + g22 * (m1[cl[i]] - mu_x1) + g23 * (x3[cl[i]] - mu_x3) +
      g24 * (dj[cl[i]] - d_bar) + u_x2[cl[i]], sd = s_x2)
    # 第 1 層模式：y_i ~ 1@beta0_j x1_i@beta1_j x2_i
    y[i] ~ dnorm(beta0[cl[i]] + beta1[cl[i]] * (x1[i] - m1[cl[i]]) + b2 * (x2[i] - mu_x2), sd = s_y)
  }
})

y2 <- cluster_value(d$y2_j, cl)
dat <- list(y2 = y2, y = d$y_i, x1 = d$x1_i, x2 = d$x2_i, x3 = x3, dj = dj, cl = cl, N = nrow(d), J = J,
  d_bar = mean(dj))
inits <- list(mu_x3 = mean(x3, na.rm = TRUE), s_x3 = sd(x3, na.rm = TRUE), mu_x1 = mean(d$x1_i, na.rm = TRUE),
  s_x1 = sd(d$x1_i, na.rm = TRUE), mu_x2 = mean(d$x2_i, na.rm = TRUE), s_x2 = sd(d$x2_i, na.rm = TRUE),
  gamma00 = mean(d$y_i, na.rm = TRUE), s_y = sd(d$y_i, na.rm = TRUE), tau0 = 0.5, tau1c = 0.1, tau_x1 = 0.5,
  tau_x2 = 0.5, k10 = 0, c0 = mean(y2), s_y2 = sd(y2))

fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
est["var_beta0"] <- est["tau0"]^2
est["var_beta1"] <- est["k10"]^2 * est["tau0"]^2 + est["tau1c"]^2
est["cov_beta01"] <- est["k10"] * est["tau0"]^2
est["cor_beta01"] <- est["cov_beta01"] / sqrt(est["var_beta0"] * est["var_beta1"])
est["var_e"] <- est["s_y"]^2
est["var_y2"] <- est["s_y2"]^2
# Ex6.9a（RANDOMEFFECT）用的是隨機效果的離差 b0_j、b1_j：截距與 x3 的係數換算過去（a 沒有 d_j 項，只是近似）
est["c0_a"] <- est["c0"] + est["c1"] * est["gamma00"] + est["c2"] * est["gamma10"]
est["c3_a"] <- est["c3"] + est["c1"] * est["gamma01"]

blimp <- parse_blimp_out("6.9", 2)
map <- list(gamma00 = "beta0_j::Intercept", gamma01 = "beta0_j::x3_j", gamma02 = "beta0_j::d_j",
  var_beta0 = "beta0_j::Residual Var.", gamma10 = "beta1_j::Intercept", var_beta1 = "beta1_j::Residual Var.",
  cov_beta01 = "Cov(beta0_j,beta1_j)", cor_beta01 = "Cor(beta0_j,beta1_j)", b2 = "y_i::x2_i",
  var_e = "y_i::Residual Var.")
map <- c(map, list(c0 = "y2_j::Intercept", c1 = "y2_j::beta0_j", c2 = "y2_j::beta1_j", c3 = "y2_j::x3_j",
  var_y2 = "y2_j::Residual Var."))
cmp <- compare_blimp(est, blimp, map)
cmp$blimp_script <- "6.9b"
map_a <- list(c0_a = "y2_j::Intercept", c1 = "y2_j::beta0_j", c2 = "y2_j::beta1_j", c3_a = "y2_j::x3_j",
  var_y2 = "y2_j::Residual Var.")
cmp_a <- compare_blimp(est, parse_blimp_out("6.9", 1), map_a)
cmp_a$blimp_script <- "6.9a"
cmp <- rbind(cmp_a, cmp)
write_results("ex6_9", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d[c("y_i", "x1_i", "x2_i")])) + sum(is.na(x3)) + sum(is.na(y2)))
