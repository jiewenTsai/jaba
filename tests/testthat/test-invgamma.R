# 變異數加逆 Gamma 先驗：規劃、條件分配、ECM、Geweke

test_that("a variance with an inverse gamma prior is planned as an invgamma block", {
  skip_if_not(has_inv_gamma, "jaba.ir has no inv_gamma()")
  p <- cond_plan(cond_model(model_var, sim_2pl()))
  expect_equal(vapply(p, `[[`, "", "update"),
    c(b = "normal", psi = "invgamma", beta = "normal", s2 = "invgamma", theta = "normal"))
})

test_that("an inverse gamma prior goes to MH when the block is an sd", {
  skip_if_not(has_inv_gamma, "jaba.ir has no inv_gamma()")
  m <- jaba.ir::jaba_model({
    s ~ inv_gamma(3, 2, dim = J)
    log_t ~ normal(0.5, s[item], observed = TRUE)
  })
  expect_equal(cond_plan(cond_model(m, sim_2pl()))$s$update, "mh")
})

test_that("invgamma conditionals match the declarations (constant difference)", {
  skip_if_not(has_inv_gamma, "jaba.ir has no inv_gamma()")
  set.seed(3)
  cm <- cond_model(model_var, sim_2pl())
  cm$values <- jaba.cond:::jitter_values(cm, cm$values)
  expect_lt(max(cond_check_conditionals(cm)), tol_constant_spread)
})

test_that("ECM with invgamma variance blocks (ML) reaches the optim maximum", {
  skip_if_not(has_inv_gamma, "jaba.ir has no inv_gamma()")
  d <- sim_2pl(N = 300, J = 5, seed = 5)
  fit <- cond_ecm(cond_model(model_var_q, d), prior = "ml", tol = 1e-10)
  chk <- cond_check_ecm(fit)
  expect_true(fit$converged)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-2)
  expect_lt(chk$optim_gain, 1e-6)
  expect_lt(chk$optim_diff, 1e-3)
  # 同一份資料寫成精確度，ML 解要是倒數
  fit_prec <- cond_ecm(cond_model(model_prec_q, d), prior = "ml", tol = 1e-10)
  expect_equal(fit$values$s2, 1 / fit_prec$values$tau, tolerance = 1e-5)
  expect_equal(utils::tail(fit$objective, 1), utils::tail(fit_prec$objective, 1), tolerance = 1e-8)
})

test_that("ECM with a hierarchical variance (MAP, no quadrature) is monotone", {
  skip_if_not(has_inv_gamma, "jaba.ir has no inv_gamma()")
  fit <- cond_ecm(cond_model(model_var, sim_2pl(N = 60, J = 5)), prior = "map", tol = 1e-8, max_iter = 500)
  expect_gt(min(diff(fit$objective)), -1e-8)
  expect_true(all(fit$values$s2 > 0) && fit$values$psi > 0)
  expect_gt(fit$iterations, 2)
})

# 慢，設 JABA_COND_LONG=true 才跑
test_that("Geweke: the invgamma sampler reproduces the prior", {
  skip_if_not(has_inv_gamma, "jaba.ir has no inv_gamma()")
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  set.seed(7)
  res <- cond_geweke(cond_model(model_var, sim_2pl(N = 4, J = 3)), n_iter = 20000, n_forward = 20000)
  expect_lt(max(abs(res$z)), z_max)
})
