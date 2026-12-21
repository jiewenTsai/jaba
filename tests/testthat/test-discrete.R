# 離散類別區塊：LCA、GMM、二元屬性

# 手寫的 LCA EM（對照用）
lca_em <- function(d, w, p, n_iter = 5000) {
  Y <- matrix(d$y, d$N, d$J)
  for (it in seq_len(n_iter)) {
    ll <- sapply(seq_along(w), \(k) log(w[k]) + Y %*% log(p[, k]) + (1 - Y) %*% log(1 - p[, k]))
    r <- exp(ll - apply(ll, 1, max))
    r <- r / rowSums(r)
    w <- colMeans(r)
    p <- t(Y) %*% r / matrix(colSums(r), d$J, length(w), byrow = TRUE)
  }
  list(w = w, p = p)
}

test_that("LCA, GMM and binary-attribute models plan discrete, dirichlet, beta and conjugate blocks", {
  up <- \(m, d) vapply(cond_plan(cond_model(m, d)), `[[`, "", "update")
  expect_equal(up(model_lca, sim_lca()), c(w = "dirichlet", p = "beta", cls = "discrete"))
  expect_equal(up(model_gmm, sim_gmm()), c(w = "dirichlet", mu = "normal", s2 = "invgamma", z = "discrete"))
  expect_equal(up(model_attr, sim_2pl(N = 20, J = 3)), c(pa = "beta", al = "discrete"))
})

test_that("a beta prior on a probability that is not used as-is goes to MH", {
  m <- jaba.ir::jaba_model({
    g ~ beta(1, 1, dim = J)
    y ~ bernoulli(p = 0.5 * g[item], observed = TRUE)
  })
  expect_equal(cond_plan(cond_model(m, sim_2pl()))$g$update, "mh")
})

test_that("beta and dirichlet conditionals match the declarations (constant difference)", {
  set.seed(3)
  for (cm in list(cond_model(model_lca, sim_lca()), cond_model(model_gmm, sim_gmm()),
                  cond_model(model_attr, sim_2pl(N = 30, J = 4)))) {
    expect_lt(max(cond_check_conditionals(cm)), tol_constant_spread)
  }
})

test_that("ECM for LCA (ML) equals a hand-written EM and passes the optim check", {
  d <- sim_lca()
  cm <- cond_model(model_lca, d)
  init <- cm$values
  init$p[] <- cbind(rep(0.3, d$J), rep(0.7, d$J))
  fit <- cond_ecm(cm, prior = "ml", init = init, tol = 1e-11)
  ref <- lca_em(d, c(0.5, 0.5), init$p)
  expect_true(fit$converged)
  expect_equal(fit$values$w, ref$w, tolerance = 1e-5)
  expect_equal(fit$values$p, unname(ref$p), tolerance = 1e-4)
  chk <- cond_check_ecm(fit)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-3)
  expect_lt(chk$optim_gain, 1e-6)
  expect_equal(dim(fit$posterior), c(d$N, 2L))
})

test_that("ECM for a Gaussian mixture (ML) equals a hand-written EM", {
  d <- sim_gmm()
  cm <- cond_model(model_gmm, d)
  init <- cm$values
  init$mu[] <- c(-1, 1)
  fit <- cond_ecm(cm, prior = "ml", init = init, tol = 1e-11)
  x <- d$x
  w <- c(0.5, 0.5)
  mu <- c(-1, 1)
  s2 <- init$s2
  for (it in 1:3000) {
    r <- cbind(w[1] * stats::dnorm(x, mu[1], sqrt(s2)), w[2] * stats::dnorm(x, mu[2], sqrt(s2)))
    r <- r / rowSums(r)
    w <- colMeans(r)
    mu <- colSums(r * x) / colSums(r)
    s2 <- sum(r * outer(x, mu, "-")^2) / length(x)
  }
  expect_equal(fit$values$w, w, tolerance = 1e-6)
  expect_equal(fit$values$mu, mu, tolerance = 1e-6)
  expect_equal(fit$values$s2, s2, tolerance = 1e-6)
  expect_gt(min(diff(fit$objective)), -1e-8)
})

test_that("ECM with MAP priors on a mixture is monotone", {
  d <- sim_gmm(N = 100, seed = 3)
  cm <- cond_model(model_gmm, d)
  init <- cm$values
  init$mu[] <- c(-1, 1)
  fit <- cond_ecm(cm, prior = "map", init = init, tol = 1e-10)
  expect_true(fit$converged)
  expect_gt(min(diff(fit$objective)), -1e-8)
  chk <- cond_check_ecm(fit)
  expect_lt(chk$optim_gain, 1e-6)
})

test_that("ECM sums out a matrix of binary attributes marked enumerate()", {
  m <- jaba.ir::jaba_model({
    pa ~ beta(2, 2, dim = J)
    al ~ bernoulli(pa, dim = c(N, J)) |> enumerate()
    y ~ bernoulli(p = 0.2 + 0.6 * al[person, item], observed = TRUE)
  })
  # 資料照這個模型模擬，ML 解在 (0, 1) 內部
  set.seed(4)
  N <- 400
  J <- 4
  al <- matrix(stats::rbinom(N * J, 1, rep(c(0.3, 0.5, 0.7, 0.6), each = N)), N, J)
  person <- rep(seq_len(N), times = J)
  item <- rep(seq_len(J), each = N)
  d <- list(y = stats::rbinom(N * J, 1, 0.2 + 0.6 * al[cbind(person, item)]), person = person, item = item, N = N, J = J)
  fit <- cond_ecm(cond_model(m, d), prior = "ml", tol = 1e-10)
  # 每題只有一個屬性，ML 有解析解：答對率 = 0.2 + 0.6 * pa
  expect_equal(fit$values$pa, (tapply(d$y, item, mean) - 0.2) / 0.6, tolerance = 1e-4, ignore_attr = TRUE)
  chk <- cond_check_ecm(fit)
  expect_true(fit$converged)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$optim_gain, 1e-6)
  expect_lt(chk$optim_diff, 1e-3)
})

test_that("ECM stops when a discrete variable is not integrated out", {
  expect_error(cond_ecm(cond_model(model_attr, sim_2pl(N = 20, J = 3))), "integrated out with \\|> enumerate\\(\\)")
})

test_that("the Gibbs sampler recovers a well-separated Gaussian mixture", {
  d <- sim_gmm(mu = c(-3, 3))
  cm <- cond_model(model_gmm, d)
  init <- cm$values
  init$mu[] <- c(-1, 1)
  set.seed(8)
  g <- cond_gibbs(cm, n_iter = 600, n_burn = 300, init = init, monitor = c("w", "mu", "s2"))
  est <- colMeans(g$draws)
  expect_equal(unname(est[c("mu[1]", "mu[2]")]), c(-3, 3), tolerance = 0.1)
  expect_lt(abs(est[["s2"]] - 1), 0.25)
  expect_lt(mean(g$values$z != d$z_true), 0.02)
})

# 慢，設 JABA_COND_LONG=true 才跑
test_that("Geweke: discrete, dirichlet and beta samplers reproduce the prior", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  set.seed(9)
  cms <- list(
    cond_model(model_lca, sim_lca(N = 4, J = 3)),
    cond_model(model_gmm, sim_gmm(N = 4)),
    cond_model(model_attr, sim_2pl(N = 4, J = 3))
  )
  for (cm in cms) {
    res <- cond_geweke(cm, n_iter = 20000, n_forward = 20000)
    expect_lt(max(abs(res$z)), z_max)
  }
})
