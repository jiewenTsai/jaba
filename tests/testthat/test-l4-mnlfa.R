test_that("MNLFA (moderated 2PL with anchor item) matches the mnlfa package", {
  skip_if_not_installed("mnlfa")
  data(data.mnlfa01, package = "mnlfa", envir = environment())
  dat <- data.mnlfa01
  y <- as.matrix(dat[, grep("I[0-9]", colnames(dat))])
  J <- ncol(y)
  code <- nimbleCode({
    a1[1] <- 0
    b1[1] <- 0
    b2[1] <- 0
    for (i in 1:N) {
      z[i] ~ dnorm(0, sd = 1)
      th[i] <- g[1] * female[i] + g[2] * age[i] + exp(d1 * female[i]) * z[i]
      for (j in 1:J) {
        y[i, j] ~ dbern(ilogit((a0[j] + a1[j] * female[i]) * th[i] + b0[j] + b1[j] * female[i] + b2[j] * age[i]))
      }
    }
  })
  md <- jaba(code, constants = list(N = nrow(y), J = J, female = dat$female, age = dat$age), data = list(y = y),
    inits = list(g = c(0, 0), d1 = 0, a0 = rep(1, J), a1 = c(NA, rep(0, J - 1)), b0 = rep(0, J),
      b1 = c(NA, rep(0, J - 1)), b2 = c(NA, rep(0, J - 1))),
    fixed = c("g", "d1", "a0", "a1", "b0", "b1", "b2"), sr = "z")
  fit <- jaba_ml(md)
  v <- jaba_values(fit)
  # 參考值：mnlfa 0.3-4，formula_int/slo 逐題（第 1 題無調節），theta = seq(-6, 6, len = 121)，
  # maxit 400、conv 1e-6，162 秒（2026-12-03）。mnlfa 的截距是 -b0
  expect_lt(max(abs(-fit$nll - (-7028.218))), 2e-3)
  expect_lt(max(abs(c(v$g, v$d1) - (c(-0.040388697, -0.016093553, 0.004241746)))), 2e-3)
  expect_lt(max(abs(v$a0[1:3] - (c(0.92435398, 1.05918545, 1.10845557)))), 2e-3)
  expect_lt(max(abs(v$b0[1:3] - (-c(-1.44625047, -1.15158452, -0.75407212)))), 2e-3)
  expect_lt(max(abs(v$a1[2:3] - (c(0.25234944, -0.39839377)))), 2e-3)
})
