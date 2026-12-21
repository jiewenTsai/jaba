test_that("the 2PL with a normal prior on a is planned as three normal blocks", {
  cm <- cond_model(model_2pl, sim_2pl())
  p <- cond_plan(cm)
  expect_equal(vapply(p, `[[`, "", "update"), c(a = "normal", b = "normal", theta = "normal"))
  expect_equal(p$a$support, c(0, Inf))
})

test_that("a lognormal prior sends a to MH and probit children stay normal", {
  cm <- cond_model(model_probit_ln, sim_2pl())
  p <- cond_plan(cm)
  expect_equal(vapply(p, `[[`, "", "update"), c(a = "mh", b = "normal", theta = "normal"))
  expect_equal(p$b$children[[1]]$type, "probit")
})

test_that("a block in a denominator is not affine and goes to MH", {
  m <- jaba.ir::jaba_model({
    s ~ normal(1, 0.3, dim = J, lower = 0)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] / s[item], observed = TRUE)
  })
  p <- cond_plan(cond_model(m, sim_2pl()))
  expect_equal(p$s$update, "mh")
  expect_equal(p$theta$update, "normal")
})

test_that("a precision with a gamma prior is planned as a gamma block", {
  p <- cond_plan(cond_model(model_prec, sim_2pl()))
  expect_equal(vapply(p, `[[`, "", "update"),
    c(b = "normal", phi = "gamma", beta = "normal", tau = "gamma", theta = "normal"))
})

test_that("a gamma prior goes to MH when the block is an sd or also in the mean", {
  m_sd <- jaba.ir::jaba_model({
    s ~ gamma(3, 2, dim = J)
    log_t ~ normal(0.5, s[item], observed = TRUE)
  })
  m_mean <- jaba.ir::jaba_model({
    tau ~ gamma(3, 2, dim = J)
    log_t ~ normal(tau[item], 1 / sqrt(tau[item]), observed = TRUE)
  })
  expect_equal(cond_plan(cond_model(m_sd, sim_2pl()))$s$update, "mh")
  expect_equal(cond_plan(cond_model(m_mean, sim_2pl()))$tau$update, "mh")
})
