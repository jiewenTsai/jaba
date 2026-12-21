# 多變量常態區塊的抽樣（C++ 的 .mvn_draw_prec() 與 R 版）

rand_prec <- function(D, s) {
  A <- matrix(sin(seq_len(D * D) * 1.7 + s), D) + diag(D)
  crossprod(A) + diag(0.3, D)
}

test_that("the C++ draw equals the R version with the same seed", {
  D <- 3
  n <- 50
  Q <- array(unlist(lapply(seq_len(n), \(i) rand_prec(D, i))), c(D, D, n))
  num <- matrix(cos(seq_len(n * D)), n, D)
  set.seed(1)
  a <- .mvn_draw_prec(Q, num)
  set.seed(1)
  b <- mvn_draw_units_r(Q, num)
  expect_equal(a, b, tolerance = 1e-12)
  # 一維、單一單位
  set.seed(2)
  a <- mvn_draw_units(array(2, c(1, 1, 1)), matrix(1, 1, 1))
  set.seed(2)
  expect_equal(a, mvn_draw_units_r(array(2, c(1, 1, 1)), matrix(1, 1, 1)), tolerance = 1e-12)
})

test_that("draws with a shared precision match the target mean and covariance", {
  D <- 3
  n <- 40000
  P <- rand_prec(D, 0)
  b <- c(1, -0.5, 2)
  set.seed(3)
  x <- mvn_draw_units(array(P, c(D, D, n)), matrix(b, n, D, byrow = TRUE))
  S <- solve(P)
  mu <- drop(S %*% b)
  se <- sqrt(diag(S) / n)
  expect_lt(max(abs(colMeans(x) - mu) / se), 5)
  expect_lt(max(abs(stats::cov(x) - S) / sqrt(outer(diag(S), diag(S)) / n)), 6)
})

test_that("draws with a per-unit precision match each unit's target", {
  # 每個單位不同的 Q_i：標準化 U_i (x_i - mu_i) 要是 iid N(0, I)
  D <- 3
  n <- 40000
  Q <- array(0, c(D, D, n))
  num <- matrix(0, n, D)
  for (i in seq_len(n)) {
    Q[, , i] <- rand_prec(D, i / 7)
    num[i, ] <- sin(i + 1:3)
  }
  set.seed(4)
  x <- mvn_draw_units(Q, num)
  z <- t(vapply(seq_len(n), \(i) {
    U <- chol(Q[, , i])
    drop(U %*% (x[i, ] - solve(Q[, , i], num[i, ])))
  }, numeric(D)))
  expect_lt(max(abs(colMeans(z))) * sqrt(n), 5)
  expect_lt(max(abs(stats::cov(z) - diag(D))) * sqrt(n), 6)
  # 三組不同的 Q，各 15000 個單位：組內樣本平均與共變數對目標
  m <- 15000
  Qs <- lapply(1:3, \(s) rand_prec(2, s))
  bs <- list(c(1, 0), c(-2, 1), c(0.5, 3))
  Q3 <- array(unlist(lapply(Qs, \(P) rep(P, m))), c(2, 2, 3 * m))
  num3 <- do.call(rbind, lapply(bs, \(b) matrix(b, m, 2, byrow = TRUE)))
  set.seed(5)
  x3 <- mvn_draw_units(Q3, num3)
  for (s in 1:3) {
    xs <- x3[(s - 1) * m + seq_len(m), ]
    S <- solve(Qs[[s]])
    expect_lt(max(abs(colMeans(xs) - drop(S %*% bs[[s]])) / sqrt(diag(S) / m)), 5)
    expect_lt(max(abs(stats::cov(xs) - S) / sqrt(outer(diag(S), diag(S)) / m)), 6)
  }
})

test_that("unusual shapes fall back to the R version", {
  set.seed(6)
  x <- mvn_draw_units(array(1, c(2, 2, 0)), matrix(0, 0, 2))
  expect_equal(nrow(x), 0L)
})
