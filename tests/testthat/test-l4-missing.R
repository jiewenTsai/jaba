test_that("a partly missing covariate in random or sr is integrated out (matches lavaan FIML)", {
  skip_if_not_installed("lavaan")
  set.seed(1)
  n <- 200
  x <- rnorm(n)
  y <- 1 + 0.5 * x + rnorm(n)
  x[1:10] <- NA
  y[11:15] <- NA
  code <- nimbleCode({
    for (i in 1:N) {
      x[i] ~ dnorm(mx, sd = sx)
      y[i] ~ dnorm(b0 + b1 * x[i], sd = s)
    }
  })
  ref <- lavaan::sem("y ~ x", data = data.frame(y = y, x = x), missing = "ml", fixed.x = FALSE)
  ll_ref <- as.numeric(lavaan::fitMeasures(ref, "logl"))
  for (layer in c("random", "sr")) {
    args <- list(code, constants = list(N = n), data = list(y = y, x = x),
      inits = list(b0 = 0, b1 = 0, s = 1, mx = 0, sx = 1), fixed = c("b0", "b1", "s", "mx", "sx"),
      log_par = c("s", "sx"))
    args[[layer]] <- "x"
    md <- do.call(jaba, args, quote = TRUE)
    expect_equal(length(md$obj$env$parameters$x), 10)
    fit <- jaba_ml(md)
    expect_equal(-fit$nll, ll_ref, tolerance = 1e-4)
  }
})

test_that("zero-inflated Poisson via marginalize on a single dbern node equals the closed form", {
  set.seed(4)
  n <- 150
  x <- rnorm(n)
  zero <- rbinom(n, 1, plogis(-1 + 0.5 * x))
  y <- rpois(n, exp(0.5 + 0.3 * x)) * (1 - zero)
  code <- nimbleCode({
    for (i in 1:N) {
      z0[i] ~ dbern(ilogit(g[1] + g[2] * x[i]))
      y[i] ~ dpois(exp(b[1] + b[2] * x[i]) * (1 - z0[i]))
    }
  })
  md <- jaba(code, constants = list(N = n, x = x), data = list(y = y), inits = list(g = c(0, 0), b = c(0, 0)),
    fixed = c("g", "b"), marginalize = "z0")
  par <- c(-0.8, 0.4, 0.6, 0.2)
  pz <- plogis(par[1] + par[2] * x)
  lam <- exp(par[3] + par[4] * x)
  ref <- sum(log(ifelse(y == 0, pz + (1 - pz) * exp(-lam), (1 - pz) * dpois(y, lam))))
  expect_equal(-md$obj$fn(par), ref, tolerance = 1e-10)
  expect_true(all(is.finite(md$obj$gr(par))))
})

test_that("a vector with some elements fixed by a declaration and the rest estimated", {
  code <- nimbleCode({
    m[1] <- 0
    for (i in 1:N) {
      y[i] ~ dnorm(m[g[i]], sd = 1)
    }
  })
  g <- rep(1:2, 5)
  y <- rnorm(10, c(0, 2)[g])
  md <- jaba(code, constants = list(N = 10, g = g), data = list(y = y), inits = list(m = c(NA, 1)), fixed = "m")
  expect_equal(length(md$obj$par), 1)
  expect_equal(-md$obj$fn(1.5), sum(dnorm(y, c(0, 1.5)[g], 1, log = TRUE)), tolerance = 1e-10)
})
