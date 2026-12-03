# 潛在類別：原文寫法 cls[i] ~ dcat(alpha[1:K])、lp[cls[i], j]；marginalize 精確加總
library(jaba)
set.seed(1)
n <- 500
lp_true <- rbind(c(-2, -2, -1, -2), c(0, 1, 0, 0), c(2, 2, 1, 2))
cls_true <- sample(1:3, n, TRUE, c(0.5, 0.3, 0.2))
y <- matrix(rbinom(n * 4, 1, plogis(lp_true[cls_true, ])), n)
code <- nimbleCode({
  for (k in 1:K) {
    for (j in 1:J) lp[k, j] ~ dnorm(0, sd = 10)
  }
  for (g in 1:2) a_logit[g] ~ dnorm(0, sd = 10)
  ea[1] <- exp(a_logit[1])
  ea[2] <- exp(a_logit[2])
  ea[3] <- 1
  for (k in 1:K) alpha[k] <- ea[k] / (ea[1] + ea[2] + ea[3])
  for (i in 1:N) {
    cls[i] ~ dcat(alpha[1:K])
    for (j in 1:J) {
      y[i, j] ~ dbern(ilogit(lp[cls[i], j]))
    }
  }
})
mod <- jaba_model(code, data = list(y = y), constants = list(N = n, J = 4, K = 3),
  inits = list(lp = lp_true * 0.5, a_logit = c(0, 0), cls = rep(1, n)),
  fixed = c("lp", "a_logit"), marginalize = "cls")
fit <- jaba_ml(mod)
fit
head(post_class(fit))
