# Wald 可信度旗標（wald_check.R；doc1 §7.6）

test_that("an exactly quadratic -logLik gives ratio 1 and no flag", {
  code_n <- quote({
    a ~ dnorm(0, sd = 10)
    b ~ dnorm(0, sd = 10)
    for (i in 1:N) {
      y[i] ~ dnorm(a + b * x[i], sd = 1)
    }
  })
  x <- c(-2, -1, 0, 1, 2, 3)
  y <- c(-1.2, 0.3, 0.9, 2.2, 2.8, 4.1)
  md <- jaba(code_n, data = list(y = y, x = x), constants = list(N = 6), inits = list(a = 0, b = 0),
    fixed = c("a", "b"))
  fit <- jaba_ml(md)
  sm <- expect_no_warning(summary(fit))
  expect_equal(unname(attr(sm, "wald_ratio")), matrix(1, 2, 2), tolerance = 1e-6)
})

test_that("a skewed binomial likelihood on the logit scale is flagged (Wald too narrow)", {
  # y = 1 of 20：η̂ = log(1/19)，SE = 1.026；η̂ − 2 SE 處 −logLik 只上升 1.16（二次近似是 2），r = 0.58
  code_b <- quote({
    eta ~ dnorm(0, sd = 10)
    p <- ilogit(eta)
    y ~ dbin(p, n)
  })
  md <- jaba(code_b, data = list(y = 1, n = 20), inits = list(eta = 0), fixed = "eta")
  fit <- jaba_ml(md)
  expect_warning(sm <- summary(fit), "rises much less than the quadratic approximation says for eta")
  r <- attr(sm, "wald_ratio")
  expect_equal(r[1, "minus2se"], 0.58, tolerance = 0.01)
  expect_gt(r[1, "plus2se"], 1)
})
