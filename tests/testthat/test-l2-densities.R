# 每個分配的翻譯對照 nimble 未編譯的 calculate()（獨立實作）：bayes = TRUE、沒有內層時 -fn 就是 nimble 的 logProb 總和
nimble_gap <- function(code, data, inits, fixed, constants = list()) {
  md <- jaba_model(code, data = data, constants = constants, inits = inits, fixed = fixed, bayes = TRUE)
  m <- suppressMessages(nimble::nimbleModel(code, data = data, constants = constants, inits = inits, check = FALSE))
  -md$obj$fn(md$obj$par) - m$calculate()
}

test_that("univariate densities match nimble's calculate()", {
  set.seed(1)
  x <- rgamma(10, 2, 1)
  counts <- rpois(10, 3)
  cases <- list(
    list(nimble::nimbleCode({ s ~ dexp(1); for (i in 1:10) y[i] ~ dgamma(2, s) }), list(y = x), list(s = 1.3), "s"),
    list(nimble::nimbleCode({ s ~ dexp(1); for (i in 1:10) y[i] ~ dgamma(2, scale = s) }), list(y = x), list(s = 1.3), "s"),
    list(nimble::nimbleCode({ s ~ dexp(1); for (i in 1:10) y[i] ~ dinvgamma(2, scale = s) }), list(y = x), list(s = 1.3), "s"),
    list(nimble::nimbleCode({ s ~ dexp(1); for (i in 1:10) y[i] ~ dinvgamma(2, rate = s) }), list(y = x), list(s = 1.3), "s"),
    list(nimble::nimbleCode({ m ~ dnorm(0, 0.01); for (i in 1:10) y[i] ~ dnorm(m, 4) }), list(y = x), list(m = 1), "m"),
    list(nimble::nimbleCode({ m ~ dnorm(0, 0.01); for (i in 1:10) y[i] ~ dlnorm(m, 4) }), list(y = x), list(m = 0.2), "m"),
    list(nimble::nimbleCode({ s ~ dexp(1); for (i in 1:10) y[i] ~ dweib(1.7, s) }), list(y = x), list(s = 0.6), "s"),
    list(nimble::nimbleCode({ m ~ dnorm(0, 1); for (i in 1:10) y[i] ~ dt(m, 2, 4) }), list(y = x), list(m = 0.5), "m"),
    list(nimble::nimbleCode({ m ~ dnorm(0, 1); for (i in 1:10) y[i] ~ dlogis(m, 2) }), list(y = x), list(m = 0.5), "m"),
    list(nimble::nimbleCode({ p ~ dbeta(1, 1); for (i in 1:10) y[i] ~ dnegbin(p, 3) }), list(y = counts), list(p = 0.4), "p"),
    list(nimble::nimbleCode({ r ~ dgamma(1, 1); for (i in 1:10) y[i] ~ dexp(r) }), list(y = x), list(r = 0.7), "r"),
    list(nimble::nimbleCode({ l ~ dunif(0, 10); for (i in 1:10) y[i] ~ dpois(l) }), list(y = counts), list(l = 2.5), "l"),
    list(nimble::nimbleCode({ p ~ dbeta(2, 3); for (i in 1:10) y[i] ~ dbin(p, 5) }), list(y = rbinom(10, 5, 0.3)), list(p = 0.3), "p")
  )
  for (cs in cases) {
    expect_equal(nimble_gap(cs[[1]], cs[[2]], cs[[3]], cs[[4]]), 0, tolerance = 1e-8)
  }
})

test_that("an sr grid outside the prior support is refused", {
  code <- nimble::nimbleCode({
    for (i in 1:N) {
      th[i] ~ dunif(0, 1)
      y[i] ~ dbin(th[i], 5)
    }
    mu ~ dnorm(0, 1)
  })
  expect_error(jaba_model(code, data = list(y = c(1, 3, 4)), constants = list(N = 3), inits = list(mu = 0),
    fixed = "mu", sr = "th"), "outside the support")
})
