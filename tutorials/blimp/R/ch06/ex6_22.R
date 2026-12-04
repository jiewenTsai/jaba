# Ex6.22 AR(1) 動態 SEM（DSEM）：100 人各 50 個時間點。y 對自己的前一期（減去個人平均 ymean_j）的
# 自我迴歸係數 phi_j 與 x 的組內效果 beta_j 都隨人變動。
# 6.22a 同質殘差；6.22b 每人的對數殘差變異數 logvar_j 也隨人變動；6.22c 人層的 w1_j、w2_j 預測各隨機效果。
# 資料沒有缺失。第 1 期沒有前一期：jaba 以第 1 期為條件（只把它當前一期用），Blimp 則把 y_0 當潛在值處理
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.22")
d <- d[order(d$level2id, d$time), ]
cl <- cluster_index(d$level2id)
J <- max(cl)
ylag <- stats::ave(d$y_i, cl, FUN = \(v) c(NA, v[-length(v)]))
w1 <- cluster_value(d$w1_j, cl)
w2 <- cluster_value(d$w2_j, cl)
keep <- !is.na(ylag)

code_a <- nimbleCode({
  for (j in 1:J) {
    xmean[j] ~ dnorm(mu_x, sd = sd_xm)
    ymean[j] ~ dnorm(mu_y, sd = sd_ym)
    phi[j] ~ dnorm(mu_phi, sd = sd_phi)
    beta[j] ~ dnorm(mu_beta, sd = sd_beta)
  }
  for (i in 1:N) {
    x[i] ~ dnorm(xmean[cl[i]], sd = s_x)
  }
  for (t in 1:M) {
    y[t] ~ dnorm(ymean[cy[t]] + phi[cy[t]] * (ylag[t] - ymean[cy[t]]) + beta[cy[t]] * (xy[t] - xmean[cy[t]]),
      sd = s_y)
  }
})

# 6.22b：每人的殘差變異數 var(y) = exp(logvar_j)
code_b <- nimbleCode({
  for (j in 1:J) {
    xmean[j] ~ dnorm(mu_x, sd = sd_xm)
    ymean[j] ~ dnorm(mu_y, sd = sd_ym)
    phi[j] ~ dnorm(mu_phi, sd = sd_phi)
    beta[j] ~ dnorm(mu_beta, sd = sd_beta)
    logvar[j] ~ dnorm(mu_lv, sd = sd_lv)
  }
  for (i in 1:N) {
    x[i] ~ dnorm(xmean[cl[i]], sd = s_x)
  }
  for (t in 1:M) {
    y[t] ~ dnorm(ymean[cy[t]] + phi[cy[t]] * (ylag[t] - ymean[cy[t]]) + beta[cy[t]] * (xy[t] - xmean[cy[t]]),
      sd = exp(0.5 * logvar[cy[t]]))
  }
})

# 6.22c：人層的 w1、w2（與 xmean）預測各隨機效果
code_c <- nimbleCode({
  for (j in 1:J) {
    xmean[j] ~ dnorm(mu_x, sd = sd_xm)
    ymean[j] ~ dnorm(g_y0 + g_y1 * w1[j] + g_y2 * w2[j] + g_y3 * xmean[j], sd = sd_ym)
    phi[j] ~ dnorm(g_p0 + g_p1 * w1[j] + g_p2 * w2[j], sd = sd_phi)
    beta[j] ~ dnorm(g_b0 + g_b1 * w1[j] + g_b2 * w2[j], sd = sd_beta)
    logvar[j] ~ dnorm(g_v0 + g_v1 * w1[j] + g_v2 * w2[j], sd = sd_lv)
  }
  for (i in 1:N) {
    x[i] ~ dnorm(xmean[cl[i]], sd = s_x)
  }
  for (t in 1:M) {
    y[t] ~ dnorm(ymean[cy[t]] + phi[cy[t]] * (ylag[t] - ymean[cy[t]]) + beta[cy[t]] * (xy[t] - xmean[cy[t]]),
      sd = exp(0.5 * logvar[cy[t]]))
  }
})

dat <- list(x = d$x_i, cl = cl, N = nrow(d), y = d$y_i[keep], ylag = ylag[keep], xy = d$x_i[keep],
  cy = cl[keep], M = sum(keep), J = J)
inits <- list(mu_x = 0, sd_xm = 0.1, mu_y = 0, sd_ym = 0.5, mu_phi = 0.2, sd_phi = 0.1, mu_beta = 0.5,
  sd_beta = 0.5, s_x = 1, s_y = 1)
# 自動分層把 xmean 放進求積、其餘放 Laplace，求積的起點失敗（gh_rule 的 eigen 出錯，見 notes）。全部放 Laplace
lat_a <- c("xmean", "ymean", "phi", "beta")
fit_a <- timed_ml(code_a, dat, inits = inits, latent = list(random = lat_a))
print(fit_a)
inits_b <- c(inits[setdiff(names(inits), "s_y")], list(mu_lv = 0, sd_lv = 0.3))
fit_b <- timed_ml(code_b, dat, inits = inits_b, latent = list(random = c(lat_a, "logvar")))
print(fit_b)
dat_c <- c(dat, list(w1 = w1, w2 = w2))
inits_c <- list(mu_x = 0, sd_xm = 0.1, sd_ym = 0.5, sd_phi = 0.1, sd_beta = 0.5, s_x = 1, sd_lv = 0.3, g_p0 = 0.2,
  g_b0 = 0.5)
fit_c <- timed_ml(code_c, dat_c, inits = inits_c, latent = list(random = c(lat_a, "logvar")))
print(fit_c)

sq <- function(est, nm) {
  for (v in nm) est[paste0("var_", v)] <- est[v]^2
  est
}
ea <- sq(flat_values(fit_a), c("sd_xm", "sd_ym", "sd_phi", "sd_beta", "s_x", "s_y"))
eb <- sq(flat_values(fit_b), c("sd_xm", "sd_ym", "sd_phi", "sd_beta", "s_x", "sd_lv"))
ec <- sq(flat_values(fit_c), c("sd_xm", "sd_ym", "sd_phi", "sd_beta", "s_x", "sd_lv"))
eb["mean_resvar"] <- exp(eb["mu_lv"] + eb["sd_lv"]^2 / 2)

map_common <- list(mu_beta = "beta_j::Intercept", var_sd_beta = "beta_j::Residual Var.", mu_phi = "phi_j::Intercept",
  var_sd_phi = "phi_j::Residual Var.", mu_x = "xmean_j::Intercept", var_sd_xm = "xmean_j::Residual Var.",
  mu_y = "ymean_j::Intercept", var_sd_ym = "ymean_j::Residual Var.", var_s_x = "x_i::Residual Var.")
cmp_a <- compare_blimp(ea, parse_blimp_out("6.22", 1), c(map_common, list(var_s_y = "y_i::Residual Var.")))
cmp_a$model <- "6.22a"
cmp_b <- compare_blimp(eb, parse_blimp_out("6.22", 2), c(map_common, list(mu_lv = "logvar_j::Intercept",
  var_sd_lv = "logvar_j::Residual Var.", mean_resvar = "y_i::Mean Residual Var.")))
cmp_b$model <- "6.22b"
map_c <- list(g_b0 = "beta_j::Intercept", g_b1 = "beta_j::w1_j", g_b2 = "beta_j::w2_j",
  var_sd_beta = "beta_j::Residual Var.", g_p0 = "phi_j::Intercept", g_p1 = "phi_j::w1_j", g_p2 = "phi_j::w2_j",
  var_sd_phi = "phi_j::Residual Var.", mu_x = "xmean_j::Intercept", var_sd_xm = "xmean_j::Residual Var.",
  g_y0 = "ymean_j::Intercept", g_y1 = "ymean_j::w1_j", g_y2 = "ymean_j::w2_j", g_y3 = "ymean_j::xmean_j",
  var_sd_ym = "ymean_j::Residual Var.", g_v0 = "logvar_j::Intercept", g_v1 = "logvar_j::w1_j",
  g_v2 = "logvar_j::w2_j", var_sd_lv = "logvar_j::Residual Var.", var_s_x = "x_i::Residual Var.")
cmp_c <- compare_blimp(ec, parse_blimp_out("6.22", 3), map_c)
cmp_c$model <- "6.22c"
cmp <- rbind(cmp_a, cmp_b, cmp_c)
write_results("ex6_22", cmp, fit_a, n_obs = nrow(d), n_missing = 0,
  note_fit = sprintf(paste0("6.22a shown; 6.22b: -logLik %.3f, %.0f s, conv %d, grad %.2g; ",
    "6.22c: -logLik %.3f, %.0f s, conv %d, grad %.2g"), fit_b$nll, fit_b$sec_total, fit_b$convergence,
    fit_b$max_grad, fit_c$nll, fit_c$sec_total, fit_c$convergence, fit_c$max_grad))
