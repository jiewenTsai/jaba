# 2PL：θ 用 SR 格點積掉，題目參數 ML；對照 mirt
library(jaba)
y <- as.matrix(mirt::expand.table(mirt::LSAT7))
code <- nimbleCode({
  for (j in 1:J) {
    a[j] ~ dlnorm(0, sdlog = 1)
    b[j] ~ dnorm(0, sd = 2)
  }
  for (p in 1:P) {
    theta[p] ~ dnorm(0, sd = 1)
    for (j in 1:J) {
      y[p, j] ~ dbern(ilogit(a[j] * (theta[p] - b[j])))
    }
  }
})
mod <- jaba_model(code, data = list(y = y), constants = list(P = nrow(y), J = ncol(y)),
  inits = list(a = rep(1, 5), b = rep(0, 5), theta = rep(0, nrow(y))),
  fixed = c("a", "b"), sr = "theta", log_par = "a", sr_grid = seq(-7, 7, 0.1))
mod
fit <- jaba_ml(mod)
fit
jaba_values(fit)
