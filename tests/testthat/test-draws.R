test_that("PG(n, z) draws have the mean n tanh(z / 2) / (2 z)", {
  set.seed(1)
  z <- c(0.01, 1, 3)
  for (n in c(1, 2)) {
    w <- replicate(4000, jaba.cond:::.draw_pg(rep(n, 3), z))
    expected <- n * tanh(z / 2) / (2 * z)
    se <- apply(w, 1, stats::sd) / sqrt(4000)
    expect_lt(max(abs(rowMeans(w) - expected) / se), z_max)
  }
})

test_that("truncated normal and Albert-Chib draws respect their bounds", {
  set.seed(2)
  x <- jaba.cond:::.draw_tgauss(rep(1, 500), rep(-3, 500), rep(0, 500), rep(Inf, 500))
  expect_true(all(x >= 0))
  z <- jaba.cond:::.draw_probit_z(rep(c(0, 1), 250), rep(0.5, 500))
  expect_true(all(z[c(TRUE, FALSE)] < 0))
  expect_true(all(z[c(FALSE, TRUE)] > 0))
})
