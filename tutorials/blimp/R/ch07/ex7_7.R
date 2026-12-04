# Ex 7.7 Hedeker–Gibbons random coefficient pattern mixture model
# 兩層成長模型；dropout 型態 m_j（群組層）當預測變數，與 time、d_j 的所有交互作用都估計，
# 再以 dropout 比例加權成邊際係數
source("tutorials/blimp/R/ch07/ex7_common.R")

d <- read_blimp("7.7")
d$cl <- as.integer(factor(d$level2id))
cl_dat <- d[!duplicated(d$cl), ]
cl_dat <- cl_dat[order(cl_dat$cl), ]
# y 的 NA 沒有其他節點依賴它（型態混合模型裡缺失只透過 m_j 表達）：只放觀察到的列
dy <- d[!is.na(d$y_i), ]

code_hg <- nimbleCode({
  for (j in 1:J) {
    # 群組層：dropout 型態與處理組（Blimp：m_j ~ 1；d_j ~ m_j，probit）
    m[j] ~ dbern(phi(mu_m))
    dj[j] ~ dbern(phi(h0 + h1 * m[j]))
    # 隨機截距與時間斜率（相關），非中心化
    z[j, 1] ~ dnorm(0, sd = 1)
    z[j, 2] ~ dnorm(0, sd = 1)
    u0[j] <- s0 * z[j, 1]
    u1[j] <- s1 * (rho * z[j, 1] + sqrt(1 - rho^2) * z[j, 2])
  }
  for (i in 1:N) {
    y[i] ~ dnorm(b0 + b1 * time[i] + b2 * dj[cl[i]] + b3 * time[i] * dj[cl[i]] +
      m[cl[i]] * (c0 + c1 * time[i] + c2 * dj[cl[i]] + c3 * time[i] * dj[cl[i]]) +
      u0[cl[i]] + u1[cl[i]] * time[i], sd = s_e)
  }
  rho ~ dunif(-1, 1)
})

dat <- list(y = dy$y_i, time = dy$time_i, cl = dy$cl, m = cl_dat$m_j, dj = cl_dat$d_j, N = nrow(dy), J = nrow(cl_dat))
inits <- list(b0 = 5, s0 = 0.6, s1 = 0.15, rho = 0.2, s_e = 0.8, mu_m = -0.7)
# 線性常態模型：Laplace 是精確的積分
fit <- jaba_ml(code_hg, dat, latent = list(random = "z"), inits = inits)
print(fit)

est <- flat_values(fit)
est["var_u0"] <- est["s0"]^2
est["var_u1"] <- est["s1"]^2
est["cov_u"] <- est["rho"] * est["s0"] * est["s1"]
est["var_e"] <- est["s_e"]^2
est["p_mis"] <- pnorm(est["mu_m"])
for (k in 0:3) {
  est[paste0("beta", k)] <- est[paste0("b", k)] + est["p_mis"] * est[paste0("c", k)]
}
map <- list(b0 = "y_i::Intercept", b1 = "y_i::time_i", b2 = "y_i::d_j", b3 = "y_i::(time_i*d_j)",
  c0 = "y_i::m_j", c1 = "y_i::(m_j*time_i)", c2 = "y_i::(m_j*d_j)", c3 = "y_i::(m_j*time_i*d_j)",
  var_u0 = "y_i::L2 : Var(Intercept)", cov_u = "y_i::L2 : Cov(time_i,Intercept)", var_u1 = "y_i::L2 : Var(time_i)",
  var_e = "y_i::Residual Var.", mu_m = "m_j::Intercept", h0 = "d_j::Intercept", h1 = "d_j::m_j",
  p_mis = "p_mis", beta0 = "beta0", beta1 = "beta1", beta2 = "beta2", beta3 = "beta3")
tab <- compare_blimp(est, parse_blimp_out("7.7"), map)
tab$note <- ifelse(grepl("^beta|p_mis", tab$parameter), "derived (PARAMETERS)",
  ifelse(grepl("^c[0-3]$", tab$parameter), "dropout minus completer difference", ""))

t0 <- proc.time()[["elapsed"]]
fb <- tryCatch(jaba_elgm(code_hg, dat, latent = list(random = "z"), inits = inits), error = function(e) e)
sec_b <- proc.time()[["elapsed"]] - t0
if (!inherits(fb, "error")) {
  med <- bayes_medians(fb)
  med["var_u0"] <- med["s0"]^2
  med["var_u1"] <- med["s1"]^2
  med["var_e"] <- med["s_e"]^2
  tab$bayes_median <- unname(med[tab$parameter])
} else {
  message("ELGM failed: ", conditionMessage(fb))
}
fr <- fit_row(fit, nrow(d), sum(is.na(d$y_i)))
write_results(tab, fr, "7_7")
cat("ELGM seconds:", sec_b, "\n")
