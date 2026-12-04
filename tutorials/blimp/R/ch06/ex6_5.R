# Ex6.5 隨機效果共變矩陣的先驗：Blimp 用 prior1、prior2（預設）、prior3 與 phantom 分離寫法各跑一次。
# ML 不用先驗，所以 jaba 只估一次，再和四個 Blimp 結果並排
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.5")
cl <- cluster_index(d$level2id)
J <- max(cl)

code <- nimbleCode({
  for (j in 1:J) {
    m1[j] <- mu_x1 + u_x1[j]
    u_x1[j] ~ dnorm(0, sd = tau_x1)
    u_x2[j] ~ dnorm(0, sd = tau_x2)
    b0[j] ~ dnorm(0, sd = tau0)
    b1[j] ~ dnorm(k10 * b0[j], sd = tau1c)
  }
  for (i in 1:N) {
    x1[i] ~ dnorm(m1[cl[i]], sd = s_x1)
    x2[i] ~ dnorm(mu_x2 + g21 * (x1[i] - m1[cl[i]]) + g22 * (m1[cl[i]] - mu_x1) + u_x2[cl[i]], sd = s_x2)
    y[i] ~ dnorm(b00 + b0[cl[i]] + (b10 + b1[cl[i]]) * (x1[i] - m1[cl[i]]) + b2 * (x2[i] - mu_x2), sd = s_y)
  }
})

dat <- list(y = d$y_i, x1 = d$x1_i, x2 = d$x2_i, cl = cl, N = nrow(d), J = J)
inits <- list(mu_x1 = mean(d$x1_i, na.rm = TRUE), s_x1 = sd(d$x1_i, na.rm = TRUE),
  mu_x2 = mean(d$x2_i, na.rm = TRUE), s_x2 = sd(d$x2_i, na.rm = TRUE), b00 = mean(d$y_i, na.rm = TRUE),
  s_y = sd(d$y_i, na.rm = TRUE), tau0 = 0.5, tau1c = 0.1, tau_x1 = 0.5, tau_x2 = 0.5, k10 = 0)

fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
est["var_b0"] <- est["tau0"]^2
est["cov_b01"] <- est["k10"] * est["tau0"]^2
est["var_b1"] <- est["k10"]^2 * est["tau0"]^2 + est["tau1c"]^2
est["cor_b01"] <- est["cov_b01"] / sqrt(est["var_b0"] * est["var_b1"])
est["var_e"] <- est["s_y"]^2

map_std <- list(b00 = "y_i::Intercept", b10 = "y_i::x1_i", b2 = "y_i::x2_i", var_b0 = "y_i::L2 : Var(Intercept)",
  cov_b01 = "y_i::L2 : Cov(x1_i,Intercept)", var_b1 = "y_i::L2 : Var(x1_i)", cor_b01 = "y_i::L2 : Cor(x1_i,Intercept)",
  var_e = "y_i::Residual Var.")
map_sep <- list(b00 = "beta0_j::Intercept", b10 = "beta1_j::Intercept", b2 = "y_i::x2_i",
  var_b0 = "beta0_j::Residual Var.", var_b1 = "beta1_j::Residual Var.", var_e = "y_i::Residual Var.")
# 輸出檔依檔名排序：a = prior2（預設）、b = prior1、c = prior3、d = 分離寫法（phantom）
labels <- c("prior2 (default)", "prior1", "prior3", "separation (phantom)")
cmp <- do.call(rbind, lapply(1:4, \(k) {
  out <- compare_blimp(est, parse_blimp_out("6.5", k), if (k == 4) map_sep else map_std)
  out$blimp_prior <- labels[k]
  out
}))
write_results("ex6_5", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d[c("y_i", "x1_i", "x2_i")])))
