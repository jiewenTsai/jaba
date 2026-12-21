# Stroud 7 次球徑求積：3 維 27 點

test_that("stroud7() integrates Gaussian moments up to degree 7 exactly", {
  for (d in 3:5) {
    r <- jaba.cond:::stroud7(d)
    x <- r$nodes
    w <- r$weights
    expect_equal(sum(w), 1, tolerance = 1e-12)
    expect_equal(sum(w * x[, 1]^2), 1, tolerance = 1e-12)
    expect_equal(sum(w * x[, 1]^4), 3, tolerance = 1e-12)
    expect_equal(sum(w * x[, 1]^6), 15, tolerance = 1e-10)
    expect_equal(sum(w * x[, 1]^2 * x[, 2]^2), 1, tolerance = 1e-12)
    expect_equal(sum(w * x[, 1]^4 * x[, 2]^2), 3, tolerance = 1e-10)
    expect_equal(sum(w * x[, 1]^2 * x[, 2]^2 * x[, 3]^2), 1, tolerance = 1e-10)
    expect_equal(sum(w * x[, 1]^3 * x[, 2]), 0, tolerance = 1e-12)
  }
  expect_equal(nrow(jaba.cond:::stroud7(3)$nodes), 27L)
  expect_error(jaba.cond:::stroud7(2), "3- to 6-dimensional")
})

test_that("3-D 2PL: Stroud 7 ECM is close to a dense product grid", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  set.seed(11)
  N <- 400
  J <- 9
  R <- matrix(0.3, 3, 3)
  diag(R) <- 1
  th <- matrix(stats::rnorm(N * 3), N) %*% chol(R)
  fac <- rep(1:3, each = 3)
  a <- stats::runif(J, 0.8, 1.8)
  b <- stats::rnorm(J)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  y <- stats::rbinom(N * J, 1, stats::plogis(a[item] * th[cbind(person, fac[item])] - b[item]))
  d <- list(y = y, person = person, item = item, fac = fac, N = N, J = J, R = R, zero = numeric(3))
  cm <- cond_model(model_mirt_q, d)
  s7 <- cond_ecm(cm, prior = "ml", tol = 1e-8, n_nodes = "stroud7")
  g11 <- cond_ecm(cm, prior = "ml", tol = 1e-8, n_nodes = 11)
  expect_true(s7$converged)
  expect_lt(abs(tail(s7$objective, 1) - tail(g11$objective, 1)), 0.5)
  # 27 點、不做適應性置中：目標函數差 0.2，但平坦方向上的參數差到 0.36（5^3 格點只差 0.07）。
  # 所以它是粗略、快速的選項，不是預設
  expect_lt(max(abs(s7$values$a - g11$values$a)), 0.5)
  expect_lt(max(abs(s7$values$b - g11$values$b)), 0.5)
})
