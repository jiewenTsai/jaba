# PX 型潛在動差診斷（casewise.R 的 latent_moments；Schilling & Bock, 2005；E56）

test_that("2PL latent moments approach 0 and 1 as the points increase", {
  code <- quote({
    for (j in 1:J) {
      a[j] ~ dlnorm(0, 1)
      b[j] ~ dnorm(0, sd = 2)
    }
    for (i in 1:N) {
      theta[i] ~ dnorm(0, 1)
      for (j in 1:J) {
        logit(p[i, j]) <- a[j] * (theta[i] - b[j])
        y[i, j] ~ dbern(p[i, j])
      }
    }
  })
  set.seed(2)
  n <- 300
  n_item <- 6
  a0 <- exp(rnorm(n_item, 0.5, 0.2))
  b0 <- rnorm(n_item)
  th <- rnorm(n)
  y <- matrix(rbinom(n * n_item, 1, plogis(outer(th, b0, "-") * rep(a0, each = n))), n)
  moments <- function(q) {
    md <- jaba(code, data = list(y = y), constants = list(N = n, J = n_item),
      inits = list(a = rep(1, n_item), b = rep(0, n_item)), fixed = c("a", "b"), sr = "theta", log_par = "a",
      sr_adaptive = q)
    fit <- suppressMessages(jaba_ml(md))
    jaba_casewise(fit, q = q)$latent_moments
  }
  # 實測：q = 2 偏離 0.04 與 −0.10，q = 21 是 4e-7 與 8e-7
  lm2 <- moments(2)
  lm21 <- moments(21)
  expect_equal(lm21$var, "theta")
  expect_lt(abs(lm21$mean_eap), 1e-5)
  expect_lt(abs(lm21$total_var - 1), 1e-5)
  expect_gt(abs(lm2$total_var - 1), 0.05)
})
