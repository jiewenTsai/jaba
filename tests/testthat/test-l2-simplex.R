test_that("a ddirch probability vector in fixed is estimated on the simplex", {
  set.seed(2)
  code <- nimbleCode({
    p[1:3] ~ ddirch(a[1:3])
    for (i in 1:N) {
      z[i] ~ dcat(p[1:3])
    }
  })
  z <- sample(1:3, 200, TRUE, c(0.2, 0.3, 0.5))
  md <- jaba(code, constants = list(N = 200, a = rep(1, 3)), data = list(z = z), inits = list(p = rep(1 / 3, 3)),
    fixed = "p")
  expect_equal(length(md$obj$par), 2)
  fit <- jaba_ml(md)
  expect_equal(jaba_values(fit)$p, as.vector(table(z)) / 200, tolerance = 1e-6)
  expect_equal(summary(fit)$par, c("alr(p[1])", "alr(p[2])"))
  # bayes = TRUE: log posterior on the alr scale = log Dirichlet + log multinomial + sum(log p)
  mb <- jaba(code, constants = list(N = 200, a = c(2, 3, 4)), data = list(z = z), inits = list(p = rep(1 / 3, 3)),
    fixed = "p", bayes = TRUE)
  th <- c(-0.4, 0.2)
  p <- c(exp(th), 1) / sum(c(exp(th), 1))
  ref <- lgamma(9) - sum(lgamma(c(2, 3, 4))) + sum((c(2, 3, 4) - 1) * log(p)) + sum(log(p[z])) + sum(log(p))
  expect_equal(-mb$obj$fn(th), ref, tolerance = 1e-10)
  expect_equal(as.vector(mb$obj$gr(th)), numDeriv::grad(mb$obj$fn, th), tolerance = 1e-6)
})
