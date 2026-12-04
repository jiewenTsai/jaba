# Ex 7.8 Selection model for a two-level regression
# focal model：隨機截距與 x1 的隨機斜率；x1 以潛在群組平均置中，x2、x3、d 以總平均置中。
# missingness model：probit，含 y 本身、x1 的組內部分，以及群組的隨機截距（Blimp 在多層模型自動加）。
# 不完整的 x1、x2（第一層）與 x3（第二層）各有自己的模型（群組平均是潛在變數）
source("tutorials/blimp/R/ch07/ex7_common.R")

d <- read_blimp("7.8")
d$cl <- as.integer(factor(d$level2id))
cl <- d[!duplicated(d$cl), ]
cl <- cl[order(cl$cl), ]
ymis <- as.integer(is.na(d$y_i))

code_ml <- nimbleCode({
  for (j in 1:J) {
    # 第二層：x3 的模型，x1、x2 的潛在群組平均（以 d 與 x3 預測；cm2 也以 cm1 預測）
    x3[j] ~ dnorm(mu3 + k_d * (dj[j] - md), sd = s3)
    cm1[j] ~ dnorm(mu1 + a_d * (dj[j] - md) + a_3 * (x3[j] - mu3), sd = t1)
    cm2[j] ~ dnorm(mu2 + b_1 * (cm1[j] - mu1) + b_d * (dj[j] - md) + b_3 * (x3[j] - mu3), sd = t2)
    # y 的隨機截距與 x1 斜率（相關），非中心化；missingness model 的隨機截距
    z[j, 1] ~ dnorm(0, sd = 1)
    z[j, 2] ~ dnorm(0, sd = 1)
    u0[j] <- s_u0 * z[j, 1]
    u1[j] <- s_u1 * (rho * z[j, 1] + sqrt(1 - rho^2) * z[j, 2])
    v[j] ~ dnorm(0, sd = s_v)
  }
  for (i in 1:N) {
    # 第一層：x1、x2 的組內模型
    x1[i] ~ dnorm(cm1[cl[i]], sd = s1w)
    x2[i] ~ dnorm(cm2[cl[i]] + w_21 * (x1[i] - cm1[cl[i]]), sd = s2w)
    # focal model
    y[i] ~ dnorm(b0 + u0[cl[i]] + (b1 + u1[cl[i]]) * (x1[i] - cm1[cl[i]]) + b2 * (x2[i] - mu2) +
      b3 * (x3[cl[i]] - mu3) + b4 * (dj[cl[i]] - md), sd = s_e)
    # missingness model（probit）
    ymis[i] ~ dbern(phi(g0 + v[cl[i]] + g1 * y[i] + g2 * (x1[i] - cm1[cl[i]])))
  }
  rho ~ dunif(-1, 1)
})

dat <- list(y = d$y_i, x1 = d$x1_i, x2 = d$x2_i, x3 = cl$x3_j, dj = cl$d_j, md = mean(cl$d_j), ymis = ymis,
  cl = d$cl, N = nrow(d), J = nrow(cl))
inits <- list(mu1 = 4, mu2 = 5.4, mu3 = 2.8, s3 = 1, t1 = 1, t2 = 1.3, s1w = 1, s2w = 1.7, b0 = 4.2, s_u0 = 0.8,
  s_u1 = 0.15, rho = 0, s_v = 0.7, s_e = 0.6, g0 = -1.6)
# 每群組的潛在量很多（cm1、cm2、u0、u1、v，加上缺失的 x、y）：全部用 Laplace
lat <- list(random = c("z", "v", "cm1", "cm2", "x1", "x2", "x3", "y"))
fit <- jaba_ml(code_ml, dat, latent = lat, inits = inits)
print(fit)

est <- flat_values(fit)
est["var_u0"] <- est["s_u0"]^2
est["var_u1"] <- est["s_u1"]^2
est["cov_u"] <- est["rho"] * est["s_u0"] * est["s_u1"]
est["var_e"] <- est["s_e"]^2
est["var_v"] <- est["s_v"]^2
map <- list(b0 = "y_i::Intercept", b1 = "y_i::x1_i", b2 = "y_i::x2_i", b3 = "y_i::x3_j", b4 = "y_i::d_j",
  var_u0 = "y_i::L2 : Var(Intercept)", cov_u = "y_i::L2 : Cov(x1_i,Intercept)", var_u1 = "y_i::L2 : Var(x1_i)",
  var_e = "y_i::Residual Var.", g0 = "ymis_i::Intercept", g1 = "ymis_i::y_i", g2 = "ymis_i::x1_i",
  var_v = "ymis_i::L2 : Var(Intercept)", mu1 = "x1_i::Grand Mean", mu2 = "x2_i::Grand Mean", mu3 = "x3_j::Grand Mean")
tab <- compare_blimp(est, parse_blimp_out("7.8"), map)
se <- summary(fit)
tab$jaba_se <- unname(se$se_orig[match(tab$parameter, se$par_orig)])
tab$note <- ifelse(tab$parameter == "g1", "MNAR selection parameter",
  ifelse(tab$parameter %in% c("mu1", "mu2", "mu3"), "grand mean of the predictor model", ""))
fr <- fit_row(fit, nrow(d), sum(ymis))
write_results(tab, fr, "7_8")
