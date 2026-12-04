test_that("dinterval censoring (left, interval, right) matches survreg", {
  skip_if_not_installed("survival")
  set.seed(3)
  n <- 300
  x <- rnorm(n)
  ystar <- 1 + 0.5 * x + rnorm(n, 0, 0.8)
  cuts <- c(0, 1.5)
  # nimble 的定義：0 若 y <= cut[1]，k 若 cut[k] < y <= cut[k + 1]
  cl <- findInterval(ystar, cuts, left.open = TRUE)
  yo <- ifelse(cl == 1 & seq_len(n) %% 2 == 1, ystar, NA)
  code <- nimbleCode({
    for (i in 1:N) {
      y[i] ~ dnorm(a + b * x[i], sd = s)
      cc[i] ~ dinterval(y[i], cuts[1:2])
    }
  })
  md <- jaba(code, constants = list(N = n, x = x, cuts = cuts), data = list(y = yo, cc = cl),
    inits = list(a = 0, b = 0, s = 1), fixed = c("a", "b", "s"), log_par = "s")
  fit <- jaba_ml(md)
  lo <- ifelse(!is.na(yo), yo, c(NA, 0, 1.5)[cl + 1])
  hi <- ifelse(!is.na(yo), yo, c(0, 1.5, NA)[cl + 1])
  ref <- survival::survreg(survival::Surv(lo, hi, type = "interval2") ~ x, dist = "gaussian")
  expect_equal(-fit$nll, ref$loglik[2], tolerance = 1e-6)
  expect_equal(unname(c(fit$par[1:2], exp(fit$par[3]))), unname(c(coef(ref), ref$scale)), tolerance = 1e-4)
})
