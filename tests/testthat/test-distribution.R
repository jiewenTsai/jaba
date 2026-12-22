# cond_distribution()：使用者登記的分配

skip_if(is.null(tryCatch(get("dsl_dists", asNamespace("jaba.ir")), error = function(e) NULL)) ||
  !is.function(get("dsl_dists", asNamespace("jaba.ir"))), "jaba.ir without custom distributions")

register_test_dists <- function() {
  cond_distribution("t_gumbel", c("mu", "beta"),
    logd = function(x, mu, beta) {
      z <- (x - mu) / beta
      -z - exp(-z) - log(beta)
    },
    rand = function(n, mu, beta) mu - beta * log(-log(stats::runif(n))), center = function(mu, beta) mu)
  cond_distribution("t_logistic", c("mu", "s"), logd = function(x, mu, s) stats::dlogis(x, mu, s, log = TRUE),
    rand = function(n, mu, s) stats::rlogis(n, mu, s), center = function(mu, s) mu)
}

test_that("a registered copy of a built-in distribution gives the same fit", {
  register_test_dists()
  set.seed(1)
  g <- rep(1:3, each = 60)
  d <- list(y = stats::rlogis(180, c(-1, 0, 1)[g], 0.8), g = g, G = 3)
  a <- cond_ecm(cond_model(jaba.ir::jaba_model({
    m ~ normal(0, 5, dim = G)
    s ~ gamma(2, 2)
    y ~ logistic(m[g], s, observed = TRUE)
  }), d))
  b <- cond_ecm(cond_model(jaba.ir::jaba_model({
    m ~ normal(0, 5, dim = G)
    s ~ gamma(2, 2)
    y ~ t_logistic(m[g], s, observed = TRUE)
  }), d))
  expect_equal(b$values$m, a$values$m)
  expect_equal(b$values$s, a$values$s)
  expect_equal(tail(b$objective, 1), tail(a$objective, 1))
})

test_that("a new distribution: ECM finds the ML estimate, Gibbs agrees, and it can be a prior", {
  register_test_dists()
  set.seed(2)
  g <- rep(1:3, each = 80)
  y <- c(-1, 0, 1)[g] - 0.7 * log(-log(stats::runif(240)))
  d <- list(y = y, g = g, G = 3)
  cm <- cond_model(jaba.ir::jaba_model({
    m ~ normal(0, 5, dim = G)
    s ~ gamma(2, 2)
    y ~ t_gumbel(m[g], s, observed = TRUE)
  }), d)
  fit <- cond_ecm(cm, prior = "ml")
  nll <- function(p) {
    z <- (y - p[g]) / exp(p[4])
    -sum(-z - exp(-z) - p[4])
  }
  o <- stats::optim(c(0, 0, 0, 0), nll, method = "BFGS", control = list(reltol = 1e-12))
  expect_equal(fit$values$m, o$par[1:3], tolerance = 1e-3)
  expect_equal(fit$values$s, exp(o$par[4]), tolerance = 1e-3)
  set.seed(3)
  gb <- cond_gibbs(cm, n_iter = 1500, n_burn = 500)
  expect_lt(max(abs(colMeans(gb$draws)[1:3] - fit$values$m)), 0.1)
  cm2 <- cond_model(jaba.ir::jaba_model({
    b ~ t_gumbel(0, 1, dim = G)
    y ~ normal(b[g], 1, observed = TRUE)
  }), d)
  expect_equal(cond_plan(cm2)$b$update, "mh")
  expect_true(all(is.finite(cond_ecm(cm2)$values$b)))
})

test_that("registration checks its arguments", {
  expect_error(cond_distribution("bad name", "mu", logd = function(x, mu) 0), "letters, digits")
  expect_error(cond_distribution("t_x", c("mu", "s"), logd = function(x, mu) 0), "function\\(x, mu, s\\)")
  cond_distribution("t_norand", "mu", logd = function(x, mu) stats::dnorm(x, mu, 1, log = TRUE))
  cm <- cond_model(jaba.ir::jaba_model({
    m ~ normal(0, 1)
    y ~ t_norand(m, observed = TRUE)
  }), list(y = c(0.1, -0.2, 0.3)))
  expect_error(cond_simulate(cm), "without `rand`")
  expect_error(jaba.ir::jaba_model({
    y ~ normal(0, 1, observed = TRUE)
  }) |> (\(m) {
    old <- options(jaba.ir.custom_dists = list(normal = c("a", "b")))
    on.exit(options(old))
    cond_model(m, list(y = 1))
  })(), "built-in")
})
