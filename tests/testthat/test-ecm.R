test_that("ECM for the 2PL (ML) is monotone and reaches the optim maximum", {
  cm <- cond_model(model_2pl, sim_2pl(N = 300, J = 5, seed = 5))
  fit <- cond_ecm(cm, prior = "ml", n_nodes = 21, tol = 1e-9)
  chk <- cond_check_ecm(fit)
  expect_true(fit$converged)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-2)
  expect_lt(chk$optim_gain, 1e-6)
  expect_lt(chk$optim_diff, 1e-3)
})

test_that("SQUAREM reaches the plain ECM solution in fewer ECM steps, and stays monotone", {
  cm <- cond_model(model_2pl, sim_2pl(N = 300, J = 5, seed = 5))
  plain <- cond_ecm(cm, prior = "ml", tol = 1e-10, max_iter = 3000, accelerate = FALSE)
  fast <- cond_ecm(cm, prior = "ml", tol = 1e-10, max_iter = 3000, accelerate = TRUE)
  expect_true(plain$converged)
  expect_true(fast$converged)
  expect_gt(min(diff(fast$objective)), -1e-8)
  expect_equal(utils::tail(fast$objective, 1), utils::tail(plain$objective, 1), tolerance = 1e-7)
  expect_equal(fast$values$a, plain$values$a, tolerance = 1e-3)
  expect_equal(fast$values$b, plain$values$b, tolerance = 1e-3)
  expect_lt(fast$n_steps, plain$n_steps / 2)
  expect_gt(fast$n_accepted, 0)
})

test_that("SQUAREM with an MH block and a truncated support stays in the support", {
  cm <- cond_model(model_probit_ln, sim_2pl(N = 100, J = 4))
  fit <- cond_ecm(cm, prior = "map", tol = 1e-8, max_iter = 300, accelerate = TRUE)
  expect_gt(min(diff(fit$objective)), -1e-8)
  expect_true(all(fit$values$a > 0))
})

test_that("ECM with an MH block (lognormal a, probit) is monotone", {
  cm <- cond_model(model_probit_ln, sim_2pl(N = 100, J = 4))
  fit <- cond_ecm(cm, prior = "map", tol = 1e-8, max_iter = 300)
  expect_gt(min(diff(fit$objective)), -1e-8)
})

test_that("2PL ML matches birtRcpp::ecm()", {
  skip_if_not_installed("birtRcpp")
  skip_on_cran()
  d <- sim_2pl(N = 300, J = 5, seed = 5)
  fit <- cond_ecm(cond_model(model_2pl, d), prior = "ml", n_nodes = 41, tol = 1e-11, max_iter = 3000)
  ref <- birtRcpp::ecm(birtRcpp::input_data(matrix(d$y, d$N, d$J)), model = "irt", prior = "ml",
    control = birtRcpp::ecm_control(nodes = 41, tol = 1e-12))
  expect_equal(utils::tail(fit$objective, 1), as.numeric(stats::logLik(ref)), tolerance = 1e-6)
})

test_that("ECM with gamma precision blocks (ML) reaches the optim maximum", {
  cm <- cond_model(model_prec_q, sim_2pl(N = 300, J = 5, seed = 5))
  fit <- cond_ecm(cm, prior = "ml", tol = 1e-10)
  chk <- cond_check_ecm(fit)
  expect_true(fit$converged)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-2)
  expect_lt(chk$optim_gain, 1e-6)
  expect_lt(chk$optim_diff, 1e-3)
})

test_that("ECM with a hierarchical precision (MAP, no quadrature) is monotone", {
  cm <- cond_model(model_prec, sim_2pl(N = 60, J = 5))
  fit <- cond_ecm(cm, prior = "map", tol = 1e-8, max_iter = 500)
  expect_gt(min(diff(fit$objective)), -1e-8)
  expect_true(all(fit$values$tau > 0) && fit$values$phi > 0)
  expect_gt(fit$iterations, 2)
})
