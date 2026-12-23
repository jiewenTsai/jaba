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

test_that("ECM leaves a saddle point: NRM slopes that start at 0", {
  # 斜率全從 0 出發時正負對稱，ECM 每一步都保持對稱，停在斜率是 0 的鞍點還回報收斂
  d <- sim_poly(N = 400, J = 3, K = 3, type = "gpcm")
  d$zero <- matrix(c(0, NA, NA), 3, 3, byrow = TRUE)
  cm <- cond_model(model_nrm, d)
  stuck <- cond_ecm(cm, saddle = FALSE)
  expect_true(stuck$converged)
  expect_lt(max(abs(stuck$values$sl)), 1e-6)
  expect_null(stuck$left_saddle)
  fit <- cond_ecm(cm)
  expect_equal(fit$left_saddle, 1L)
  expect_true(fit$converged)
  expect_gt(tail(fit$objective, 1), tail(stuck$objective, 1) + 10)
  # 兩個鏡像的眾數一樣高，取斜率為正的：能力估計和總分同方向
  expect_true(all(as.numeric(fit$values$sl)[4:9] > 0.3))
  expect_gt(cor(as.numeric(fit$eap), as.numeric(tapply(d$y, d$person, sum))), 0.9)
  # 新的解是眾數：再檢查一次沒有往上彎的方向
  expect_null(ecm_downhill(fit))
  # ML 也一樣；cond_fit() 沒有自己的步驟與回呼時走同一條路
  ml <- cond_ecm(cm, prior = "ml")
  expect_equal(ml$left_saddle, 1L)
  expect_true(all(as.numeric(ml$values$sl)[4:9] > 0.3))
  expect_equal(cond_fit(cond_setup(cm, "ecm"))$values, fit$values)
  expect_lt(max(abs(cond_fit(cond_setup(cm, "ecm", saddle = FALSE))$values$sl)), 1e-6)
  # 從鏡像的眾數附近出發的人，留在那個眾數（那不是鞍點）
  init <- fit$values
  init$sl <- -init$sl
  mirror <- cond_ecm(cm, init = init)
  expect_equal(mirror$left_saddle, 0L)
  expect_true(all(as.numeric(mirror$values$sl)[4:9] < -0.3))
  expect_equal(tail(mirror$objective, 1), tail(fit$objective, 1), tolerance = 1e-6)
})

test_that("the saddle check leaves other fits alone", {
  cm <- cond_model(model_2pl, sim_2pl(N = 400, J = 8))
  off <- cond_ecm(cm, saddle = FALSE)
  on <- cond_ecm(cm)
  expect_equal(on$left_saddle, 0L)
  expect_identical(on$values, off$values)
  expect_identical(on$objective, off$objective)
  # 參數停在界上時不檢查（反向計分的題目，斜率在下界 0）
  d <- sim_2pl(N = 300, J = 6, seed = 3)
  d$y[d$item == 1] <- 1L - d$y[d$item == 1]
  bound <- cond_ecm(cond_model(model_2pl, d))
  expect_equal(bound$left_saddle, 0L)
  expect_lt(bound$values$a[1], 1e-8)
})

test_that("ECM leaves the saddle of a higher-order DINA model (higher-order slopes that start at 0)", {
  cm <- cond_model(model_hodina, sim_hodina())
  stuck <- cond_ecm(cm, saddle = FALSE)
  expect_lt(max(abs(stuck$values$lam)), 1e-6)
  fit <- cond_ecm(cm)
  expect_equal(fit$left_saddle, 1L)
  expect_true(all(fit$values$lam > 0.5))
  expect_gt(tail(fit$objective, 1), tail(stuck$objective, 1) + 10)
})
