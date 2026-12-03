# Seeds（BUGS Vol. I）：logistic 隨機截距。外層 5 個參數（α0、α1、α2、α12、log τ）
# 三種貝氏外層互相比較：EB（AGHQ k = 1）、AGHQ k = 3（ELGM）、tmbstan（NUTS，b 也抽樣，當作黃金標準）
library(jaba)
code <- nimbleCode({
  alpha0 ~ dnorm(0.0, 1.0E-6)
  alpha1 ~ dnorm(0.0, 1.0E-6)
  alpha2 ~ dnorm(0.0, 1.0E-6)
  alpha12 ~ dnorm(0.0, 1.0E-6)
  tau ~ dgamma(1.0E-3, 1.0E-3)
  for (i in 1:N) {
    b[i] ~ dnorm(0.0, tau)
    logit(p[i]) <- alpha0 + alpha1 * x1[i] + alpha2 * x2[i] + alpha12 * x1[i] * x2[i] + b[i]
    r[i] ~ dbin(p[i], n[i])
  }
})
seeds <- list(
  r = c(10, 23, 23, 26, 17, 5, 53, 55, 32, 46, 10, 8, 10, 8, 23, 0, 3, 22, 15, 32, 3),
  n = c(39, 62, 81, 51, 39, 6, 74, 72, 51, 79, 13, 16, 30, 28, 45, 4, 12, 41, 30, 51, 7),
  x1 = c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
  x2 = c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
)
mod <- jaba(code, data = seeds[c("r")], constants = c(list(N = 21), seeds[c("n", "x1", "x2")]),
  inits = list(alpha0 = 0, alpha1 = 0, alpha2 = 0, alpha12 = 0, tau = 1, b = rep(0, 21)),
  fixed = c("alpha0", "alpha1", "alpha2", "alpha12", "tau"), random = "b", log_par = "tau", bayes = TRUE)
mod
fit_eb <- jaba_elgm(mod, k = 1)
fit_eb
fit_aghq <- jaba_elgm(mod, k = 3)
fit_aghq
fit_stan <- jaba_mcmc(mod, method = "stan", chains = 4, iter = 4000, laplace = FALSE, refresh = 0)
fit_stan
cmp <- data.frame(par = fit_stan$summary$par, stan_mean = fit_stan$summary$mean, stan_sd = fit_stan$summary$sd,
  aghq_mean = fit_aghq$summary$mean, aghq_sd = fit_aghq$summary$sd,
  eb_mean = fit_eb$summary$mean, eb_sd = fit_eb$summary$sd)
print(cmp, digits = 3)
