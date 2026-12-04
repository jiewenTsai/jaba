# 估計之後的推論：vcov()、delta method、Wald 檢定、單位權重、求積的記憶體粗估
# 參考值：lm()（迴歸的 ML 共變異 = lm 的乘上 (n - p) / n）、lme4::lmer(REML = FALSE)、複製群組的未加權配適

make_reg <- function() {
  set.seed(3)
  n <- 200
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1 + 0.5 * x1 + 0.3 * x2 + rnorm(n)
  list(y = y, x1 = x1, x2 = x2, n = n)
}

reg_code <- nimble::nimbleCode({
  for (i in 1:n) {
    y[i] ~ dnorm(b0 + b1 * x1[i] + b2 * x2[i], sd = s)
  }
})

test_that("vcov() equals the covariance attached to summary()", {
  dat <- make_reg()
  fit <- jaba_ml(reg_code, dat)
  v <- vcov(fit)
  expect_equal(attr(summary(fit), "cov"), v)
  expect_equal(rownames(v), names(coef(fit)))
  ref <- lm(y ~ x1 + x2, data = as.data.frame(dat[c("y", "x1", "x2")]))
  v_ml <- vcov(ref) * (dat$n - 3) / dat$n
  expect_equal(unname(v[1:3, 1:3]), unname(v_ml), tolerance = 1e-5)
})

test_that("jaba_delta() and jaba_wald() match the closed forms from lm", {
  dat <- make_reg()
  fit <- jaba_ml(reg_code, dat)
  ref <- lm(y ~ x1 + x2, data = as.data.frame(dat[c("y", "x1", "x2")]))
  v_ml <- (vcov(ref) * (dat$n - 3) / dat$n)[2:3, 2:3]
  b <- coef(ref)[2:3]
  d <- jaba_delta(fit, \(p) c(prod = p$b1 * p$b2, diff = p$b1 - p$b2))
  se_prod <- sqrt(as.numeric(c(b[2], b[1]) %*% v_ml %*% c(b[2], b[1])))
  se_diff <- sqrt(as.numeric(c(1, -1) %*% v_ml %*% c(1, -1)))
  expect_equal(d$term, c("prod", "diff"))
  expect_equal(d$se, c(se_prod, se_diff), tolerance = 1e-5)
  w <- jaba_wald(fit, \(p) c(p$b1, p$b2))
  w_ref <- as.numeric(b %*% solve(v_ml, b))
  expect_equal(unname(w$statistic), w_ref, tolerance = 1e-5)
  expect_equal(unname(w$parameter), 2)
  expect_error(jaba_wald(fit, \(p) c(p$b1, 2 * p$b1)), "singular")
})

make_two_level <- function() {
  set.seed(11)
  n_cl <- 25
  n_per <- 6
  cl <- rep(seq_len(n_cl), each = n_per)
  x <- rnorm(n_cl * n_per)
  u <- rnorm(n_cl, 0, 0.7)
  y <- 1 + 0.5 * x + u[cl] + rnorm(n_cl * n_per)
  list(y = y, x = x, cl = cl, N = length(y), J = n_cl)
}

ri_code <- nimble::nimbleCode({
  for (j in 1:J) {
    u[j] ~ dnorm(0, sd = s_u)
  }
  for (i in 1:N) {
    y[i] ~ dnorm(b0 + b1 * x[i] + u[cl[i]], sd = s)
  }
})

test_that("unit weights of 1 give the ML fit (lmer)", {
  skip_if_not_installed("lme4")
  dat <- make_two_level()
  fit <- jaba_ml(ri_code, dat, weights = rep(1, dat$J))
  ref <- lme4::lmer(y ~ x + (1 | cl), data = as.data.frame(dat[c("y", "x", "cl")]), REML = FALSE)
  expect_equal(fit$nll, -as.numeric(logLik(ref)), tolerance = 1e-6)
  est <- unlist(jaba_values(fit)[c("b0", "b1")])
  expect_equal(unname(est), unname(lme4::fixef(ref)), tolerance = 1e-5)
  expect_warning(logLik(fit), "pseudo")
})

test_that("integer unit weights equal duplicated clusters", {
  dat <- make_two_level()
  w <- rep(c(1, 2), length.out = dat$J)
  fit_w <- jaba_ml(ri_code, dat, weights = w)
  dup <- which(w == 2)
  rows <- c(seq_along(dat$y), which(dat$cl %in% dup))
  cl_dup <- c(dat$cl, dat$J + match(dat$cl[dat$cl %in% dup], dup))
  dat_d <- list(y = dat$y[rows], x = dat$x[rows], cl = cl_dup, N = length(rows), J = dat$J + length(dup))
  fit_d <- jaba_ml(ri_code, dat_d, weights = rep(1, dat_d$J))
  expect_equal(fit_w$nll, fit_d$nll, tolerance = 1e-6)
  expect_equal(unname(fit_w$par), unname(fit_d$par), tolerance = 1e-4)
  sm <- summary(fit_w)
  expect_true(all(is.finite(sm$se)))
  expect_equal(attr(sm, "cov"), vcov(fit_w))
  expect_error(jaba_ml(ri_code, dat, weights = rep(1, 3)), "one per unit")
})

test_that("the quadrature memory estimate counts grid evaluations and warns when it is large", {
  set.seed(4)
  n <- 50
  y <- matrix(rbinom(n * 5, 1, 0.5), n, 5)
  code <- nimble::nimbleCode({
    for (i in 1:N) {
      theta[i] ~ dnorm(0, sd = s)
      for (j in 1:J) {
        y[i, j] ~ dbern(ilogit(theta[i] - b[j]))
      }
    }
  })
  model <- jaba(code, list(y = y, N = n, J = 5))
  expect_equal(quad_memory_evals(model, 10), n * 5 * 10)
  expect_true(available_memory_gb() > 0)
  local_mocked_bindings(available_memory_gb = function() 1e-6)
  expect_warning(quad_memory_check(model, 10), "may need about")
})
