# Blimp UG 5.1：單一中介模式，間接效果 = alpha * beta
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.1")
dat <- list(y = d$y, m = d$m, x = d$x, N = nrow(d))

code <- nimbleCode({
  for (i in 1:N) {
    # x 不完整：給它自己的模式（Blimp 的 predictor model），缺失值成為潛在變數
    x[i] ~ dnorm(mu_x, sd = s_x)
    m[i] ~ dnorm(i_m + alpha * x[i], sd = s_m)
    y[i] ~ dnorm(i_y + beta * m[i] + tau * x[i], sd = s_y)
  }
})

t0 <- tic()
fit <- jaba_ml(code, dat)
sec <- tic() - t0
print(fit)
ml <- ml_table(fit, \(p) c(s_m2 = p$s_m^2, s_y2 = p$s_y^2, s_x2 = p$s_x^2, indirect = p$alpha * p$beta))

# 貝氏（ELGM）：參數多於 6 個時 jaba 用稀疏格點，分位數與衍生量由 SIR 抽樣算
t1 <- tic()
bfit <- jaba(code, dat, method = "bayes")
sec_b <- tic() - t1
bq <- bayes_medians(bfit, c("i_m", "alpha", "i_y", "beta", "tau", "mu_x"), list(
  s_m2 = \(g) g("s_m")^2, s_y2 = \(g) g("s_y")^2, s_x2 = \(g) g("s_x")^2,
  indirect = \(g) g("alpha") * g("beta")))

blimp <- parse_blimp_out("5.1")
spec <- list(
  i_m = bp("m", "Intercept"), alpha = bp("m", "x", "Coefficients"), s_m2 = bp("m", "Residual Var."),
  i_y = bp("y", "Intercept"), beta = bp("y", "m", "Coefficients"), tau = bp("y", "x", "Coefficients"),
  s_y2 = bp("y", "Residual Var."), mu_x = bp("x", "Grand Mean"), s_x2 = bp("x", "Residual Var."),
  indirect = bp(NULL, "indirect", part = "GENERATED PARAMETERS"))
compare_and_write("5.1", ml, blimp, spec, bayes = bq)
write_fit(fit, "5.1", n_obs = nrow(d), n_missing = sum(is.na(d[, c("y", "m", "x")])), sec = sec,
  extra = list(seconds_bayes = sec_b))
