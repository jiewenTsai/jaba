# Ex6.23 VAR(1) 動態 SEM：x 與 y 各自對前一期的自己（phi）與對方（交叉延宕 beta）迴歸，
# 每人 8 個隨機效果（兩個平均數、四個斜率、兩個對數殘差變異數）；兩個平均數相關，兩個殘差相關。
# Blimp 的輸出檔在設定段落就結束（沒有估計值），這裡只報 jaba 的結果。第 1 期當作條件
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.23")
d <- d[order(d$level2id, d$time), ]
cl <- cluster_index(d$level2id)
J <- max(cl)
lag1 <- \(v) stats::ave(v, cl, FUN = \(z) c(NA, z[-length(z)]))
ylag <- lag1(d$y_i)
xlag <- lag1(d$x_i)
keep <- !is.na(ylag)

code <- nimbleCode({
  for (j in 1:J) {
    # xmean 與 ymean 相關：ymean | xmean 的條件迴歸
    xmean[j] ~ dnorm(mu_x, sd = sd_xm)
    ymean[j] ~ dnorm(mu_y + k_xy * (xmean[j] - mu_x), sd = sd_ymc)
    phi_y[j] ~ dnorm(mu_phi_y, sd = sd_phi_y)
    phi_x[j] ~ dnorm(mu_phi_x, sd = sd_phi_x)
    beta_y[j] ~ dnorm(mu_beta_y, sd = sd_beta_y)
    beta_x[j] ~ dnorm(mu_beta_x, sd = sd_beta_x)
    lv_x[j] ~ dnorm(mu_lv_x, sd = sd_lv_x)
    lv_y[j] ~ dnorm(mu_lv_y, sd = sd_lv_y)
  }
  for (t in 1:M) {
    mx[t] <- xmean[c[t]] + phi_x[c[t]] * (xlag[t] - xmean[c[t]]) + beta_y[c[t]] * (ylag[t] - ymean[c[t]])
    my[t] <- ymean[c[t]] + phi_y[c[t]] * (ylag[t] - ymean[c[t]]) + beta_x[c[t]] * (xlag[t] - xmean[c[t]])
    sx[t] <- exp(0.5 * lv_x[c[t]])
    sy[t] <- exp(0.5 * lv_y[c[t]])
    # 殘差相關 r：y | x 的條件常態
    x[t] ~ dnorm(mx[t], sd = sx[t])
    y[t] ~ dnorm(my[t] + r * sy[t] / sx[t] * (x[t] - mx[t]), sd = sy[t] * sqrt(1 - r^2))
  }
  r ~ dunif(-1, 1)
})

dat <- list(x = d$x_i[keep], y = d$y_i[keep], xlag = xlag[keep], ylag = ylag[keep], c = cl[keep], M = sum(keep),
  J = J)
inits <- list(mu_x = 0, sd_xm = 0.3, mu_y = 0, sd_ymc = 0.5, k_xy = 0, mu_phi_y = 0.2, sd_phi_y = 0.1,
  mu_phi_x = 0.2, sd_phi_x = 0.1, mu_beta_y = 0, sd_beta_y = 0.1, mu_beta_x = 0, sd_beta_x = 0.1, mu_lv_x = 0,
  sd_lv_x = 0.3, mu_lv_y = 0, sd_lv_y = 0.3, r = 0)
lat <- c("xmean", "ymean", "phi_y", "phi_x", "beta_y", "beta_x", "lv_x", "lv_y")
fit <- timed_ml(code, dat, inits = inits, latent = list(random = lat))
print(fit)
est <- flat_values(fit)
sm <- summary(fit)
pars <- c("mu_x", "mu_y", "mu_phi_y", "mu_phi_x", "mu_beta_y", "mu_beta_x", "mu_lv_x", "mu_lv_y", "r",
  "sd_xm", "sd_ymc", "k_xy", "sd_phi_y", "sd_phi_x", "sd_beta_y", "sd_beta_x", "sd_lv_x", "sd_lv_y")
se <- setNames(sm$se_orig, sm$par_orig)
cmp <- data.frame(parameter = pars, jaba = unname(est[pars]), jaba_se = round(unname(se[pars]), 4),
  blimp = NA_real_, blimp_sd = NA_real_, diff_sd = NA_real_, note = "Blimp output has no estimates")
write_results("ex6_23", cmp, fit, n_obs = nrow(d), n_missing = 0)
