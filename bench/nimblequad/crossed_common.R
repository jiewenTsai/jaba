# 題目隨機的 2PL（人 × 題目交叉）：theta[p] ~ N(0, 1)，b[j] ~ N(mu_b, sigma_b)，a[j] 固定
suppressPackageStartupMessages(library(nimble))
code_crossed <- nimbleCode({
  mu_b ~ dnorm(0, sd = 10)
  sigma_b ~ dunif(0, 10)
  for (j in 1:J) {
    a[j] ~ dlnorm(0, sdlog = 1)
    b[j] ~ dnorm(mu_b, sd = sigma_b)
  }
  for (p in 1:P) {
    theta[p] ~ dnorm(0, sd = 1)
    for (j in 1:J) {
      y[p, j] ~ dbern(ilogit(a[j] * (theta[p] - b[j])))
    }
  }
})
n_person <- 500
n_item <- 20
truth <- list(mu_b = 0, sigma_b = 1)
sim_crossed <- function(seed) {
  set.seed(seed)
  a_true <- exp(rnorm(n_item, 0, 0.25))
  b_true <- rnorm(n_item, truth$mu_b, truth$sigma_b)
  theta_true <- rnorm(n_person)
  eta <- outer(theta_true, b_true, "-") * rep(a_true, each = n_person)
  y <- matrix(rbinom(n_person * n_item, 1, plogis(eta)), n_person)
  list(y = y, a = a_true, b = b_true)
}
inits_crossed <- list(a = rep(1, n_item), b = rep(0, n_item), mu_b = 0, sigma_b = 1, theta = rep(0, n_person))
const_crossed <- list(P = n_person, J = n_item)
elapsed <- function() proc.time()[["elapsed"]]
