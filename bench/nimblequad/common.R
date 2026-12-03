# jaba 對 nimbleQuad 的共用設定：三個模式的 BUGS 程式碼與資料（兩邊用同一份）
suppressPackageStartupMessages(library(nimble))

lsat7_y <- as.matrix(mirt::expand.table(mirt::LSAT7))

code_2pl <- nimbleCode({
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
data_2pl <- list(y = lsat7_y)
const_2pl <- list(P = nrow(lsat7_y), J = ncol(lsat7_y))
inits_2pl <- list(a = rep(1, 5), b = rep(0, 5), theta = rep(0, nrow(lsat7_y)))

code_seeds <- nimbleCode({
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
data_seeds <- seeds["r"]
const_seeds <- c(list(N = 21), seeds[c("n", "x1", "x2")])
inits_seeds <- list(alpha0 = 0, alpha1 = 0, alpha2 = 0, alpha12 = 0, tau = 1, b = rep(0, 21))

set.seed(1)
n_lca <- 500
lp_true <- rbind(c(-2, -2, -1, -2), c(0, 1, 0, 0), c(2, 2, 1, 2))
cls_true <- sample(1:3, n_lca, TRUE, c(0.5, 0.3, 0.2))
y_lca <- matrix(rbinom(n_lca * 4, 1, plogis(lp_true[cls_true, ])), n_lca)
code_lca <- nimbleCode({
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
data_lca <- list(y = y_lca)
const_lca <- list(N = n_lca, J = 4, K = 3)
inits_lca <- list(lp = lp_true * 0.5, a_logit = c(0, 0), cls = rep(1, n_lca))

elapsed <- function() proc.time()[["elapsed"]]
