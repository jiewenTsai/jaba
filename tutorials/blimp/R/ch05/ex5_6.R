# Blimp UG 5.6：零膨脹計數結果的中介（兩部分模式：probit 的「是否為正」+ 正值的負二項）
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.6")
# Blimp 的 TRANSFORM：y = ycnt，但 ycnt == 0 時設為缺失；ybin = (ycnt > 0)
y <- ifelse(d$ycnt == 0, NA, d$ycnt)
ybin <- ifelse(d$ycnt == 0, 0, 1)
# y 與 ybin 的缺失值都沒有下游：只寫觀察到的值
ky <- which(!is.na(y))
kb <- which(!is.na(ybin))
dat <- list(m = d$m, x = d$x, y_obs = y[ky], ky = ky, Ny = length(ky),
  ybin_obs = ybin[kb], kb = kb, Nb = length(kb), N = nrow(d))

code <- nimbleCode({
  for (i in 1:N) {
    m[i] ~ dnorm(m_icept + alpha * x[i], sd = s_m)
  }
  # 計數部分：與 Blimp 相同，是對正值計數（其餘視為缺失）的一般負二項，不做截斷
  for (k in 1:Ny) {
    log_mu[k] <- y_icept + beta * m[ky[k]] + tau * x[ky[k]]
    y_obs[k] ~ dnegbin(r / (r + exp(log_mu[k])), r)
  }
  # 二元部分：probit
  for (k in 1:Nb) {
    ybin_obs[k] ~ dbern(phi(g0 + g_x * x[kb[k]] + g_m * m[kb[k]]))
  }
  r ~ dunif(0, 1000)
})

t0 <- tic()
fit <- jaba_ml(code, dat, inits = list(r = 1, y_icept = 1, m_icept = 17, s_m = 4))
sec <- tic() - t0
print(fit)
ab_at <- function(p, xv) p$alpha * (p$beta * exp(p$y_icept + p$beta * (p$m_icept + p$alpha * xv) + p$tau * xv))
ab_at0 <- function(p, xv) p$alpha * (p$beta * exp(p$y_icept + p$beta * p$alpha * xv + p$tau * xv))
ml <- ml_table(fit, \(p) c(s_m2 = p$s_m^2, inv_r = 1 / p$r, ab_at_x0 = ab_at(p, 0), ab_at_x1 = ab_at(p, 1),
  ab_at_x0_micept0 = ab_at0(p, 0), ab_at_x1_micept0 = ab_at0(p, 1)))

# 貝氏（ELGM）：看非線性的間接效果在後驗中位數下是否接近 Blimp
t1 <- tic()
bfit <- jaba(code, dat, method = "bayes", inits = list(r = 1, y_icept = 1, m_icept = 17, s_m = 4))
sec_b <- tic() - t1
abg <- function(g, xv, mi = TRUE) {
  g("alpha") * g("beta") * exp(g("y_icept") + g("beta") * ((if (mi) g("m_icept") else 0) + g("alpha") * xv) +
    g("tau") * xv)
}
bq <- bayes_medians(bfit, c("m_icept", "alpha", "y_icept", "beta", "tau", "g0", "g_x", "g_m"), list(
  s_m2 = \(g) g("s_m")^2, inv_r = \(g) 1 / g("r"),
  ab_at_x0 = \(g) abg(g, 0), ab_at_x1 = \(g) abg(g, 1),
  ab_at_x0_micept0 = \(g) abg(g, 0, FALSE), ab_at_x1_micept0 = \(g) abg(g, 1, FALSE)))

blimp <- parse_blimp_out("5.6")
cf <- "Coefficients"
gp <- "GENERATED PARAMETERS"
spec <- list(
  m_icept = bp("m", "Intercept"), alpha = bp("m", "x", cf), s_m2 = bp("m", "Residual Var."),
  y_icept = bp("y", "Intercept", cf), beta = bp("y", "m", cf), tau = bp("y", "x", cf),
  inv_r = bp("y", "Dispersion Parameter"),
  g0 = bp("ybin", "Intercept", cf), g_x = bp("ybin", "x", cf), g_m = bp("ybin", "m", cf),
  ab_at_x0 = bp(NULL, "ab_at_x0", part = gp), ab_at_x1 = bp(NULL, "ab_at_x1", part = gp),
  ab_at_x0_micept0 = bp(NULL, "ab_at_x0", part = gp), ab_at_x1_micept0 = bp(NULL, "ab_at_x1", part = gp))
compare_and_write("5.6", ml, blimp, spec, bayes = bq, note = c(inv_r = "Blimp dispersion = 1 / NB size r",
  ab_at_x0 = "formula as written in the script", ab_at_x1 = "formula as written in the script",
  ab_at_x0_micept0 = "same formula with m_icept = 0", ab_at_x1_micept0 = "same formula with m_icept = 0"))
write_fit(fit, "5.6", n_obs = nrow(d), n_missing = sum(is.na(d[, c("ycnt", "m", "x")])), sec = sec,
  extra = list(seconds_bayes = sec_b))
