# Ex6.24 殘差動態 SEM（RDSEM）：y 的自我迴歸作用在「去掉趨勢與 x 效果後的殘差」上：
# y_t = ymean_j + beta2_j time + beta1_j (x_t - xmean_j) + phi_j res_{t-1}，
# res_{t-1} = y_{t-1} - [ymean_j + beta2_j (time - 1) + beta1_j (x_{t-1} - xmean_j)]，第 1 期 res = 0。
# Blimp 的輸出檔在設定段落就結束（沒有估計值），這裡只報 jaba 的結果
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.24")
d <- d[order(d$level2id, d$time), ]
cl <- cluster_index(d$level2id)
J <- max(cl)
lag1 <- \(v) stats::ave(v, cl, FUN = \(z) c(NA, z[-length(z)]))
first <- as.numeric(is.na(lag1(d$y_i)))
# 第 1 期的前一期值不用（乘上 0）：先填 0
ylag <- ifelse(first == 1, 0, lag1(d$y_i))
xlag <- ifelse(first == 1, 0, lag1(d$x_i))

code <- nimbleCode({
  for (j in 1:J) {
    ymean[j] ~ dnorm(mu_y, sd = sd_ym)
    xmean[j] ~ dnorm(mu_x, sd = sd_xm)
    phi[j] ~ dnorm(mu_phi, sd = sd_phi)
    beta1[j] ~ dnorm(mu_beta1, sd = sd_beta1)
    beta2[j] ~ dnorm(mu_beta2, sd = sd_beta2)
  }
  for (i in 1:N) {
    x[i] ~ dnorm(xmean[cl[i]], sd = s_x)
    lag_yhat[i] <- ymean[cl[i]] + (time[i] - 1) * beta2[cl[i]] + (xlag[i] - xmean[cl[i]]) * beta1[cl[i]]
    lag_yres[i] <- (1 - first[i]) * (ylag[i] - lag_yhat[i])
    y[i] ~ dnorm(ymean[cl[i]] + phi[cl[i]] * lag_yres[i] + beta1[cl[i]] * (x[i] - xmean[cl[i]]) +
      beta2[cl[i]] * time[i], sd = s_y)
  }
})

dat <- list(y = d$y_i, x = d$x_i, ylag = ylag, xlag = xlag, first = first, time = d$time, cl = cl, N = nrow(d),
  J = J)
inits <- list(mu_y = mean(d$y_i), sd_ym = 0.5, mu_x = 0, sd_xm = 0.3, mu_phi = 0.2, sd_phi = 0.1, mu_beta1 = 0.5,
  sd_beta1 = 0.3, mu_beta2 = 0, sd_beta2 = 0.05, s_x = 1, s_y = 1)
fit <- timed_ml(code, dat, inits = inits,
  latent = list(random = c("ymean", "xmean", "phi", "beta1", "beta2")))
print(fit)
est <- flat_values(fit)
sm <- summary(fit)
se <- setNames(sm$se_orig, sm$par_orig)
pars <- c("mu_y", "mu_x", "mu_phi", "mu_beta1", "mu_beta2", "sd_ym", "sd_xm", "sd_phi", "sd_beta1", "sd_beta2",
  "s_x", "s_y")
cmp <- data.frame(parameter = pars, jaba = unname(est[pars]), jaba_se = round(unname(se[pars]), 4),
  blimp = NA_real_, blimp_sd = NA_real_, diff_sd = NA_real_, note = "Blimp output has no estimates")
write_results("ex6_24", cmp, fit, n_obs = nrow(d), n_missing = 0)
