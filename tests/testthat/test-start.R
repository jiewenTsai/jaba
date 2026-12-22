# CML 起始值（cond_start）與位置的參數擴展（location_relax）

group_data <- function(spread = 2, N = 600, J = 12L) sim_linked(N, J, spread)
sim_linked <- function(N, J, spread, G = 5L, seed = 5) {
  set.seed(seed)
  g <- rep(seq_len(G), length.out = N)
  th <- stats::rnorm(N, spread * (g - 3), 1)
  D <- matrix(stats::rnorm(J * 2, 0, 0.5), J) + spread * seq(-2, 2, length.out = J)
  keep <- outer(g, seq_len(J), \(g, j) abs((j - 1) / (J - 1) * (G - 1) + 1 - g) <= 1)
  Y <- sapply(seq_len(J), \(j) sapply(th, \(t) { z <- c(0, cumsum(t - D[j, ])); sample(1:3, 1, prob = exp(z - max(z))) }))
  at <- which(keep, arr.ind = TRUE)
  W <- matrix(NA, N, J)
  W[at] <- Y[at] - 1
  list(dat = list(y = Y[at], person = at[, 1], item = at[, 2], g = g, N = N, J = J, L = 2L, G = G,
    fixmu = replace(rep(NA, G), 3, 0)), wide = W, g = g)
}
m_groups <- jaba.ir::jaba_model({
  mu ~ normal(0, 10, dim = G) |> fix(fixmu)
  s2 ~ inv_gamma(1, 1, dim = G)
  d ~ normal(0, 10, dim = c(J, L))
  theta ~ normal(mu[g], sqrt(s2[g]), dim = N) |> quadrature()
  y ~ partial_credit(eta = theta[person], steps = d[item, ], observed = TRUE)
})

test_that("linked groups far apart converge to TAM's solution from default starting values", {
  skip_if_not_installed("TAM")
  s <- group_data()
  cm <- cond_model(m_groups, s$dat)
  fit <- cond_ecm(cm, prior = "ml")
  expect_true(fit$converged)
  expect_false(is.null(fit$expanded))
  expect_equal(fit$values$mu[3], 0)
  start <- cond_start(cm)
  expect_lt(max(abs(start$d - fit$values$d)), 0.3)
  # TAM 從這個解出發，要停在同一點
  mu1 <- fit$values$mu[1]
  ref <- TAM::tam.mml(s$wide, irtmodel = "PCM", group = s$g, verbose = FALSE,
    xsi.inits = cbind(1:24, as.vector(t(fit$values$d - mu1))), beta.inits = cbind(1:5, 1, fit$values$mu - mu1),
    variance.inits = fit$values$s2,
    control = list(nodes = seq(-8, 16, length.out = 121), maxiter = 5000, conv = 1e-7, convD = 1e-7))
  expect_close(utils::tail(fit$objective, 1), as.numeric(stats::logLik(ref)), 1e-2)
  expect_close(as.vector(t(fit$values$d - mu1)), ref$xsi$xsi, 1e-2)
})

test_that("the location expansion does not change the ML solution (2PL groups)", {
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 2, dim = G) |> fix(fixmu)
    a ~ normal(1, 0.5, dim = J, lower = 0)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(mu[g], 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  set.seed(9)
  N <- 400
  J <- 8L
  g <- rep(1:2, each = N / 2)
  th <- stats::rnorm(N, c(0, 0.8)[g])
  b <- seq(-1, 1.5, length.out = J)
  y <- as.numeric(stats::runif(N * J) < stats::plogis(rep(th, J) - rep(b, each = N)))
  cm <- cond_model(m, list(y = y, person = rep(1:N, J), item = rep(1:J, each = N), g = g, N = N, J = J, G = 2L, fixmu = c(0, NA)))
  expect_false(is.null(location_relax(cm, cond_plan(cm))))
  one <- cond_ecm(cm, prior = "ml", tol = 1e-10)
  two <- local({
    testthat::local_mocked_bindings(location_relax = function(...) NULL, .package = "jaba.cond")
    cond_ecm(cm, prior = "ml", tol = 1e-10)
  })
  expect_close(utils::tail(one$objective, 1), utils::tail(two$objective, 1), 1e-5)
  expect_close(one$values$b, two$values$b, 2e-3)
  expect_close(one$values$mu, two$values$mu, 2e-3)
})

test_that("models outside the scope keep their own starting values", {
  cm <- cond_model(model_2pl, sim_2pl(N = 60, J = 4))
  expect_identical(cond_start(cm), cm$values)
  expect_null(location_relax(cm, cond_plan(cm)))
})
