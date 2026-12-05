# jaba_elgm() 的免費診斷（elgm_checks.R：E45 尾巴探測、E47 順序敏感度）

gauss_optres <- function(h) {
  d <- nrow(h)
  list(ff = list(fn = function(u) -0.5 * sum(u * (h %*% u))), mode = rep(0, d), hessian = h)
}

test_that("on a Gaussian posterior the tail ratios are 1 and the grid order does not matter", {
  h <- matrix(c(2, 0.9, 0.3, 0.9, 1, 0.2, 0.3, 0.2, 0.5), 3)
  opt <- gauss_optres(h)
  tp <- tail_probe(opt, c("a", "b", "c"))
  expect_equal(unname(tp$ratio), matrix(1, 3, 4), tolerance = 1e-10)
  expect_length(tp$flagged, 0)
  fwd <- grid_normalize(opt, k = 3)$lognormconst
  expect_equal(order_check(opt, k = 3), fwd, tolerance = 1e-10)
})

test_that("eight schools: the tail probe flags log(tau) and not mu", {
  skip_if_not_installed("aghq")
  dat <- list(y = c(28, 8, -3, 7, -1, 1, 18, 12), s = c(15, 10, 16, 11, 9, 11, 10, 18), J = 8)
  code8 <- quote({
    for (j in 1:J) {
      theta[j] ~ dnorm(mu, sd = tau)
      y[j] ~ dnorm(theta[j], sd = s[j])
    }
    mu ~ dnorm(0, sd = 20)
    tau ~ dunif(0, 30)
  })
  fit <- suppressMessages(jaba_elgm(code8, dat, k = 3))
  ck <- fit$checks
  expect_equal(dim(ck$tail_ratio), c(2L, 4L))
  expect_true(any(grepl("tau", ck$tail_flagged)))
  expect_false(any(grepl("mu", ck$tail_flagged)))
  expect_true(is.finite(ck$order_change))
  out <- paste(utils::capture.output(print(fit)), collapse = "\n")
  expect_match(out, "eigenvalue ratio .* \\(square root")
  expect_match(out, "not Gaussian 2-3 SDs from the mode along .*tau")
  expect_match(out, "the grid differs by .* SE\\)")
})
