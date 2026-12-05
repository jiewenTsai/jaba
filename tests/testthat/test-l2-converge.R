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
