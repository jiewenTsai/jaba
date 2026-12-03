test_that("SR equals direct midpoint-grid summation", {
  y <- lsat7_y()
  grid <- seq(-7, 7, 0.1)
  mod <- make_2pl(y, grid = grid)
  test_par <- mod$obj$par + 0.1
  a <- exp(test_par[names(test_par) == "a"])
  b <- test_par[names(test_par) == "b"]
  nll_sr <- mod$obj$fn(test_par)
  nll_grid <- -loglik_2pl_grid(y, a, b, grid)
  expect_equal(nll_sr, nll_grid, tolerance = 1e-10)
})

test_that("marginalize equals brute-force summation over classes", {
  dat <- lca_data()
  mod <- make_lca(dat)
  test_par <- mod$obj$par + 0.05
  lp <- matrix(test_par[names(test_par) == "lp"], 3, 4)
  a_logit <- test_par[names(test_par) == "a_logit"]
  expect_equal(mod$obj$fn(test_par), -loglik_lca_brute(dat$y, lp, a_logit), tolerance = 1e-10)
})

test_that("Laplace for theta is worse than SR (regression record, not a pass condition on size)", {
  y <- lsat7_y()
  fit_sr <- jaba_ml(make_2pl(y, "sr"))
  fit_lap <- jaba_ml(make_2pl(y, "random"))
  gap <- fit_lap$nll - fit_sr$nll
  # 方向固定：Laplace 對 θ 的近似讓 -logLik 變大；大小只作記錄
  expect_gt(gap, 1e-3)
})
