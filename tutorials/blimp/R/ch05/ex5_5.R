# Blimp UG 5.5：計數結果的中介（負二項）
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.5")
# y 的缺失值沒有下游，只寫觀察到的 y；m 的缺失值有下游（y），成為潛在變數
ky <- which(!is.na(d$y))
dat <- list(m = d$m, x = d$x, y_obs = d$y[ky], ky = ky, N = nrow(d), Ny = length(ky))

code <- nimbleCode({
  for (i in 1:N) {
    m[i] ~ dnorm(m_icept + alpha * x[i], sd = s_m)
  }
  for (k in 1:Ny) {
    # 負二項：平均 mu，大小（size）r；prob = r / (r + mu)
    log_mu[k] <- y_icept + beta * m[ky[k]] + tau * x[ky[k]]
    y_obs[k] ~ dnegbin(r / (r + exp(log_mu[k])), r)
  }
  r ~ dunif(0, 1000)
})

t0 <- tic()
fit <- jaba_ml(code, dat, inits = list(r = 2, y_icept = 1, m_icept = 17, s_m = 4))
sec <- tic() - t0
print(fit)
ab_at <- function(p, xv) p$alpha * (p$beta * exp(p$y_icept + p$beta * (p$m_icept + p$alpha * xv) + p$tau * xv))
# Blimp 的 ab_at_x0、ab_at_x1 數值等於把 m_icept 當成 0 代入（見 notes）；兩種都算
ab_at0 <- function(p, xv) p$alpha * (p$beta * exp(p$y_icept + p$beta * p$alpha * xv + p$tau * xv))
ml <- ml_table(fit, \(p) c(s_m2 = p$s_m^2, ab_at_x0 = ab_at(p, 0), ab_at_x1 = ab_at(p, 1),
  ab_at_x0_micept0 = ab_at0(p, 0), ab_at_x1_micept0 = ab_at0(p, 1), inv_r = 1 / p$r))

blimp <- parse_blimp_out("5.5")
cf <- "Coefficients"
gp <- "GENERATED PARAMETERS"
spec <- list(
  m_icept = bp("m", "Intercept"), alpha = bp("m", "x", cf), s_m2 = bp("m", "Residual Var."),
  y_icept = bp("y", "Intercept", cf), beta = bp("y", "m", cf), tau = bp("y", "x", cf),
  inv_r = bp("y", "Dispersion Parameter"),
  ab_at_x0 = bp(NULL, "ab_at_x0", part = gp), ab_at_x1 = bp(NULL, "ab_at_x1", part = gp),
  ab_at_x0_micept0 = bp(NULL, "ab_at_x0", part = gp), ab_at_x1_micept0 = bp(NULL, "ab_at_x1", part = gp))
compare_and_write("5.5", ml, blimp, spec, note = c(inv_r = "Blimp dispersion = 1 / NB size r",
  ab_at_x0 = "formula as written in the script", ab_at_x1 = "formula as written in the script",
  ab_at_x0_micept0 = "same formula with m_icept = 0", ab_at_x1_micept0 = "same formula with m_icept = 0"))
write_fit(fit, "5.5", n_obs = nrow(d), n_missing = sum(is.na(d[, c("y", "m", "x")])), sec = sec)
