# Newton 減量（converge.R）：判停與點數比較的共同尺度

quad_obj <- function(a, m) {
  list(
    fn = function(x) 0.5 * sum((x - m) * (a %*% (x - m))),
    gr = function(x) as.numeric(a %*% (x - m)),
    he = function(x) a
  )
}

test_that("the Newton decrement is the distance to the optimum in joint SEs", {
  a <- matrix(c(4, 1, 1, 2), 2)
  m <- c(1, -1)
  x <- c(1.3, -0.8)
  ob <- quad_obj(a, m)
  nu <- newton_decrement(ob$gr(x), a)
  expect_equal(nu, sqrt(sum((x - m) * (a %*% (x - m)))))
  # 參數乘 1000 倍：梯度除以 1000、Hessian 除以 10⁶，ν 不變；max|g| 卻差 1000 倍
  s <- 1000
  nu_s <- newton_decrement(ob$gr(x) / s, a / s^2)
  expect_equal(nu_s, nu)
  expect_true(is.na(newton_decrement(c(1, 1), matrix(c(1, 2, 2, 1), 2))))
  expect_equal(newton_decrement(numeric(0), matrix(0, 0, 0)), 0)
})

test_that("newton_check() accepts a point at the optimum and polishes a point near it", {
  a <- matrix(c(4, 1, 1, 2), 2)
  m <- c(1, -1)
  ob <- quad_obj(a, m)
  at_opt <- newton_check(ob, m + 1e-8, ob$fn(m + 1e-8), free = c(TRUE, TRUE))
  expect_true(at_opt$accepted)
  expect_equal(at_opt$newton_steps, 0L)
  near <- c(1.2, -0.7)
  pol <- newton_check(ob, near, ob$fn(near), free = c(TRUE, TRUE))
  expect_true(pol$accepted)
  expect_equal(pol$newton_steps, 1L)
  expect_equal(pol$par, m, tolerance = 1e-10)
  # 停在界限上的參數不動
  fixed_one <- newton_check(ob, c(1.5, -0.7), ob$fn(c(1.5, -0.7)), free = c(FALSE, TRUE))
  expect_equal(fixed_one$par[1], 1.5)
})

test_that("newton_check() does not accept a saddle", {
  a <- matrix(c(1, 0, 0, -1), 2)
  ob <- quad_obj(a, c(0, 0))
  sad <- newton_check(ob, c(0.1, 0.1), ob$fn(c(0.1, 0.1)), free = c(TRUE, TRUE))
  expect_false(sad$accepted)
  expect_true(is.na(sad$nu))
})

test_that("outer_nlminb() retries a NaN gradient by treating it as a NaN objective", {
  # 目標函數處處有限，梯度在 |x| > 4 是 NaN（像內層求解失敗）：nlminb 直接報 "NA/NaN gradient evaluation"
  fn <- function(x) sum(log(cosh(x - 3)))
  gr <- function(x) if (any(abs(x) > 4)) rep(NaN, length(x)) else tanh(x - 3)
  expect_error(suppressWarnings(stats::nlminb(0, fn, gr)), "NaN gradient")
  opt <- outer_nlminb(c(-3, 1), fn, gr, -Inf, Inf)
  expect_true(opt$nan_guard)
  expect_equal(opt$convergence, 0L)
  expect_equal(opt$par, c(3, 3), tolerance = 1e-6)
  # 正常收斂的不走重跑
  expect_false(outer_nlminb(c(0, 0), fn, gr, -Inf, Inf)$nan_guard)
})

test_that("central_grad() matches the exact gradient of a cubic at small and large |u|", {
  # 中央差分對三次式的誤差是 h²（步長隨 |u| 放大），相對誤差約 1e-10
  f <- function(u) sum(u^3)
  u <- c(0.3, 1e8 + 0.1, -2)
  expect_equal(central_grad(f, u), 3 * u^2, tolerance = 1e-8)
})

test_that("cov_factor() gives A with A A' = H^-1 without inverting H", {
  h <- matrix(c(4, 1, 0.5, 1, 3, 0.2, 0.5, 0.2, 2), 3)
  a <- cov_factor(h)
  expect_equal(a %*% t(a), solve(h), tolerance = 1e-12)
  expect_null(cov_factor(matrix(c(1, 2, 2, 1), 2)))
})

test_that("hess_classify() tells a saddle, a flat direction and numerical noise apart", {
  # 正定：原樣
  h_pd <- diag(c(2, 3))
  expect_identical(hess_classify(h_pd, \(u) -sum(u^2), c(0, 0))$status, "pd")
  # 鞍點：log 後驗沿第 2 軸上升
  saddle_lp <- function(u) -(u[1]^2 - u[2]^2) / 2
  sad <- hess_classify(diag(c(1, -1)), saddle_lp, c(0, 0))
  expect_identical(sad$status, "saddle")
  expect_gt(saddle_lp(sad$escape), saddle_lp(c(0, 0)))
  # 平坦：只有 a − b 被決定，a + b 方向完全平；錯誤訊息點名 a 與 b，不點名 c
  flat_lp <- function(u) -((u[1] - u[2])^2 + u[3]^2) / 2
  h_flat <- matrix(c(1, -1, 0, -1, 1, 0, 0, 0, 1), 3)
  expect_error(hess_classify(h_flat, flat_lp, c(0, 0, 0), labels = c("a", "b", "c")),
    "flat at the mode along [+-]0.71 a [+-]0.71 b \\(")
  # 雜訊：真正的曲率是 diag(1, 4)，算出來的 Hessian 第 2 個對角是 -1e-9。換成量到的曲率 4
  noise_lp <- function(u) -(u[1]^2 + 4 * u[2]^2) / 2
  nz <- hess_classify(diag(c(1, -1e-9)), noise_lp, c(0, 0))
  expect_identical(nz$status, "noise")
  expect_equal(nz$n_fixed, 1L)
  expect_equal(nz$h, diag(c(1, 4)), tolerance = 1e-8)
  # 一個縮放單位走出定義域時步長減半
  bounded_lp <- function(u) if (abs(u[2]) > 1) NaN else -(u[1]^2 + 4 * u[2]^2) / 2
  nz_b <- hess_classify(diag(c(1, -1e-9)), bounded_lp, c(0, 0))
  expect_equal(nz_b$h, diag(c(1, 4)), tolerance = 1e-8)
})

test_that("jaba_elgm() names the parameters of a flat direction (a distribution without arguments parses)", {
  skip_if_not_installed("aghq")
  # 只有 a + b 被資料決定，先驗是 dflat()：以前在 mvQuad::rescale 停在 "no appropriate covariance matrix C"，
  # 更早在 parse 時就因為 dflat() 沒有引數而失敗
  code_flat <- quote({
    a ~ dflat()
    b ~ dflat()
    for (i in 1:N) {
      y[i] ~ dnorm(a + b, 1)
    }
  })
  y_flat <- c(0.37, 1.18, 0.16, 2.6, 1.33, 0.18, 1.49, 1.74, 1.58, 0.69)
  md <- jaba(code_flat, data = list(y = y_flat), constants = list(N = 10), inits = list(a = 0.3, b = 0.2),
    fixed = c("a", "b"), bayes = TRUE)
  expect_error(jaba_elgm(md, k = 3), "flat at the mode along [+-]0.71 a [+-]0.71 b \\(")
})

test_that("jaba_elgm() reports the distance to the mode in joint SEs", {
  skip_if_not_installed("aghq")
  code_pg <- quote({
    lambda ~ dgamma(2, 1)
    for (i in 1:N) {
      y[i] ~ dpois(lambda)
    }
  })
  y_cnt <- c(2, 5, 3, 0, 4, 6, 1, 3)
  md <- jaba(code_pg, data = list(y = y_cnt), constants = list(N = length(y_cnt)),
    inits = list(lambda = 3), fixed = "lambda", log_par = "lambda", bayes = TRUE)
  fit <- jaba_elgm(md, k = 3)
  expect_lt(fit$checks$newton_decrement, 1e-3)
})
