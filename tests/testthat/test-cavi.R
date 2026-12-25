test_that("cond_cavi matches exact Normal-Normal posterior and LRVB recovers exact covariance", {
  set.seed(101)
  n <- 80L
  x <- rnorm(n)
  y <- 1.2 + 0.8 * x + rnorm(n, 0, 1)
  m <- jaba.ir::jaba_model({
    b0 ~ normal(0, 5)
    b1 ~ normal(0, 5)
    y ~ normal(b0 + b1 * x, 1, observed = TRUE)
  })
  cm <- cond_model(m, list(x = x, y = y))
  fit <- cond_cavi(cm, lr_se = TRUE, tol = 1e-10)

  # Exact conjugate Bayesian linear regression posterior
  X <- cbind(1, x)
  Lambda <- diag(1 / 25, 2) + crossprod(X)
  Sigma_exact <- solve(Lambda)
  mu_exact <- as.numeric(Sigma_exact %*% crossprod(X, y))

  expect_true(fit$converged)
  expect_true(all(diff(fit$elbo) >= -1e-9))
  expect_equal(unname(coef(fit)[c("b0", "b1")]), mu_exact, tolerance = 1e-6)
  expect_equal(unname(vcov(fit, method = "lr")[c("b0", "b1"), c("b0", "b1")]), unname(Sigma_exact), tolerance = 1e-5)
})

test_that("cond_cavi handles hierarchical Normal-InvGamma and matches Gibbs posterior means", {
  set.seed(202)
  G <- 8L; n_per <- 15L
  g <- rep(seq_len(G), each = n_per)
  u_true <- rnorm(G, 0, 1.0)
  y <- 2.0 + u_true[g] + rnorm(G * n_per, 0, 0.7)
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 5)
    s2_u ~ inv_gamma(2, 2)
    s2_y ~ inv_gamma(2, 2)
    u ~ normal(mu, sqrt(s2_u), dim = G)
    y ~ normal(u[g], sqrt(s2_y), observed = TRUE)
  })
  cm <- cond_model(m, list(G = G, g = g, y = y))
  fit_cavi <- cond_cavi(cm, tol = 1e-8)
  expect_true(fit_cavi$converged)
  expect_true(all(diff(fit_cavi$elbo) >= -1e-8))

  fit_gibbs <- cond_gibbs(cm, n_iter = 1000, n_burn = 500)
  g_mean <- coef(fit_gibbs)
  c_mean <- coef(fit_cavi)
  expect_equal(unname(c_mean["mu"]), unname(g_mean["mu"]), tolerance = 0.12)
  expect_equal(unname(c_mean["s2_y"]), unname(g_mean["s2_y"]), tolerance = 0.08)
})

test_that("CVB (collapse = TRUE) has strictly tighter ELBO than plain CAVI on Rasch & 2PL logit/probit IRT", {
  set.seed(303)
  N <- 60L; J <- 6L
  person <- rep(seq_len(N), each = J)
  item <- rep(seq_len(J), times = N)
  th_true <- rnorm(N)
  b_true <- seq(-1.2, 1.2, length.out = J)
  y_logit <- rbinom(N * J, 1L, plogis(th_true[person] - b_true[item]))
  y_probit <- rbinom(N * J, 1L, pnorm(th_true[person] - b_true[item]))

  # 1. Rasch Logit: CAVI vs CVB
  m_rasch <- jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 11)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  cm_r <- cond_model(m_rasch, list(N = N, J = J, person = person, item = item, y = y_logit))
  fit_mf <- cond_cavi(cm_r, collapse = FALSE, tol = 1e-7)
  fit_cvb <- cond_cavi(cm_r, collapse = TRUE, n_nodes = 11, tol = 1e-7, lr_se = TRUE)

  expect_true(fit_mf$converged && fit_cvb$converged)
  expect_true(all(diff(fit_mf$elbo) >= -1e-7))
  expect_true(all(diff(fit_cvb$elbo) >= -1e-7))
  expect_gt(fit_cvb$value, fit_mf$value)
  expect_equal(length(fit_cvb$eap), N)
  expect_gt(cor(fit_cvb$means$b, b_true), 0.90)
  # LRVB SD should be >= mean-field SD for correlated item difficulties
  sd_mf <- summary(fit_cvb, method = "mf")$sd
  sd_lr <- summary(fit_cvb, method = "lr")$sd
  expect_true(all(sd_lr >= sd_mf - 1e-6))

  # 2. 2PL Probit (bilinear a * theta - b): CAVI & CVB
  m_2pl <- jaba.ir::jaba_model({
    a ~ normal(1, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 11)
    y ~ bernoulli(probit = a[item] * theta[person] - b[item], observed = TRUE)
  })
  cm_p <- cond_model(m_2pl, list(N = N, J = J, person = person, item = item, y = y_probit))
  fit_p_mf <- cond_cavi(cm_p, collapse = FALSE, tol = 1e-7)
  fit_p_cvb <- cond_cavi(cm_p, collapse = TRUE, n_nodes = 11, tol = 1e-7)
  expect_true(fit_p_mf$converged && fit_p_cvb$converged)
  expect_true(all(diff(fit_p_mf$elbo) >= -1e-7))
  expect_true(all(diff(fit_p_cvb$elbo) >= -1e-7))
  expect_gt(fit_p_cvb$value, fit_p_mf$value)
})

test_that("CVB handles discrete LCA (Dirichlet + Beta + enumerate()) with monotone ELBO", {
  set.seed(404)
  N <- 80L; J <- 5L; K <- 2L
  z_true <- sample(1:2, N, replace = TRUE, prob = c(0.4, 0.6))
  p_true <- cbind(c(0.85, 0.85, 0.80, 0.20, 0.15), c(0.15, 0.20, 0.20, 0.85, 0.85))
  person <- rep(seq_len(N), each = J)
  item <- rep(seq_len(J), times = N)
  y <- rbinom(N * J, 1L, p_true[cbind(item, z_true[person])])

  m_lca <- jaba.ir::jaba_model({
    pi ~ dirichlet(c(2, 2))
    p ~ beta(2, 2, dim = c(J, K))
    z ~ categorical(pi, dim = N) |> enumerate()
    y ~ bernoulli(p = p[item, z[person]], observed = TRUE)
  })
  cm_lca <- cond_model(m_lca, list(N = N, J = J, K = K, person = person, item = item, y = y))
  fit_lca <- cond_cavi(cm_lca, collapse = TRUE, tol = 1e-7)
  expect_true(fit_lca$converged)
  expect_true(all(diff(fit_lca$elbo) >= -1e-7))
  expect_equal(sum(fit_lca$means$pi), 1, tolerance = 1e-10)
  expect_true(all(fit_lca$means$p > 0 & fit_lca$means$p < 1))
})
