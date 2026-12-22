# 非對稱 Laplace 概似（分量迴歸）：Gibbs 用常態混合

m_ald <- jaba.ir::jaba_model({
  b0 ~ normal(0, 2)
  b1 ~ normal(0, 2)
  y ~ asymmetric_laplace(b0 + b1 * x, 0.5, 0.25, observed = TRUE)
})

test_that("the ALD mixture gives exact normal conditionals", {
  set.seed(1)
  d <- list(x = rnorm(40))
  d$y <- 1 + 0.5 * d$x + rnorm(40)
  cm <- cond_model(m_ald, d)
  plan <- cond_plan(cm)
  expect_identical(unname(vapply(plan, `[[`, "", "update")), c("normal", "normal"))
  expect_lt(max(cond_check_conditionals(cm, plan)), tol_constant_spread)
})

test_that("the mixture has the ALD as its marginal", {
  # 給定 v 的常態密度乘上 v 的指數密度，對 v 積分後要等於 dald 的密度
  for (tau in c(0.1, 0.5, 0.8)) for (r in c(-1.3, 0.4, 2)) {
    s <- 0.7
    shift <- (1 - 2 * tau) / (tau * (1 - tau))
    k2 <- 2 / (tau * (1 - tau))
    f <- integrate(\(v) dnorm(r, shift * v, sqrt(k2 * s * v)) * dexp(v, 1 / s), 0, Inf, rel.tol = 1e-10)$value
    expect_close(log(f), dist_entry("dald")$logd(r, list(mu = 0, sigma = s, tau = tau)), 1e-6)
  }
})

test_that("Gibbs matches numerical integration for a quantile regression", {
  skip_if_not_installed("coda")
  set.seed(2)
  d <- list(x = rnorm(40))
  d$y <- 1 + 0.5 * d$x + rnorm(40)
  lp <- function(b0, b1) {
    u <- (d$y - b0 - b1 * d$x) / 0.5
    sum(-u * (0.25 - (u < 0))) + dnorm(b0, 0, 2, log = TRUE) + dnorm(b1, 0, 2, log = TRUE)
  }
  g0 <- seq(-1.5, 2.5, length.out = 201)
  g1 <- seq(-1.5, 2.5, length.out = 201)
  W <- outer(g0, g1, Vectorize(lp))
  W <- exp(W - max(W))
  W <- W / sum(W)
  ref <- c(sum(W * g0), sum(t(W) * g1))
  set.seed(3)
  g <- cond_gibbs(cond_model(m_ald, d), n_iter = 20000, n_burn = 500)
  se <- apply(g$draws, 2, sd) / sqrt(coda::effectiveSize(g$draws))
  expect_lt(max(abs((colMeans(g$draws) - ref) / se)), z_max)
})

test_that("Geweke test with a latent ALD response", {
  skip_on_cran()
  m <- jaba.ir::jaba_model({
    cc ~ normal(0, 1)
    s ~ gamma(4, 8)
    theta ~ normal(0, 1, dim = N)
    zeta ~ asymmetric_laplace(cc * theta, s, 0.3, dim = N)
    y ~ normal(theta, 1, observed = TRUE)
    t ~ normal(zeta, 1, observed = TRUE)
  })
  set.seed(4)
  res <- cond_geweke(cond_model(m, list(N = 6, y = rnorm(6), t = rnorm(6))), n_iter = 20000, n_forward = 20000)
  expect_lt(max(abs(res$z)), z_max)
})

test_that("ECM warns that quadrature is inaccurate for an ALD likelihood", {
  set.seed(1)
  d <- list(x = rnorm(40))
  d$y <- d$x + rnorm(40)
  expect_warning(cond_ecm(cond_model(m_ald, d)), "kinks")
})
