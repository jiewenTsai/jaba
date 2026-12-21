# bifactor 的維度縮減：一般因素 g 與特定因素 s[人, 組]，每人 N S Q^2 而不是 Q^(1 + S)

model_bifactor <- jaba.ir::jaba_model({
  ag ~ normal(1, 1, dim = J, lower = 0)
  as ~ normal(1, 1, dim = J, lower = 0)
  b ~ normal(0, 2, dim = J)
  g ~ normal(0, 1, dim = N) |> quadrature()
  s ~ normal(0, 1, dim = c(N, S)) |> quadrature()
  y ~ bernoulli(logit = ag[item] * g[person] + as[item] * s[person, grp[item]] - b[item], observed = TRUE)
})

sim_bifactor <- function(N = 300, S = 3, per = 4, seed = 3) {
  set.seed(seed)
  J <- S * per
  grp <- rep(seq_len(S), each = per)
  ag <- stats::runif(J, 1, 1.8)
  as <- stats::runif(J, 0.5, 1.2)
  b <- stats::rnorm(J)
  g <- stats::rnorm(N)
  s <- matrix(stats::rnorm(N * S), N)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  y <- stats::rbinom(N * J, 1, stats::plogis(ag[item] * g[person] + as[item] * s[cbind(person, grp[item])] - b[item]))
  list(y = y, person = person, item = item, grp = grp, N = N, J = J, S = S)
}

test_that("bifactor marginal log-likelihood equals brute-force (1 + S)-dimensional quadrature", {
  dd <- sim_bifactor(N = 40, S = 2, per = 3)
  cm <- cond_model(model_bifactor, dd)
  setup <- jaba.cond:::ecm_setup(cm, cond_plan(cm), "ml", 9)
  setup$use_prior <- FALSE
  setup$stack_cache <- new.env(parent = emptyenv())
  expect_false(is.null(setup$bifactor))
  set.seed(1)
  v <- cm$values
  v$ag <- stats::runif(dd$J, 0.5, 2)
  v$as <- stats::runif(dd$J, 0.3, 1.5)
  v$b <- stats::rnorm(dd$J)
  o <- jaba.cond:::ecm_objective(cm, setup, v)
  # 引擎 B：每人在 9^3 的乘積格點上直接積分
  gh <- jaba.cond:::gauss_hermite(9)
  G <- as.matrix(expand.grid(gh$nodes, gh$nodes, gh$nodes))
  W <- apply(as.matrix(expand.grid(gh$weights, gh$weights, gh$weights)), 1, prod)
  Y <- matrix(dd$y, dd$N)
  ll <- 0
  for (p in seq_len(dd$N)) {
    eta <- outer(G[, 1], v$ag) + G[, 1 + dd$grp] %*% diag(v$as) - matrix(v$b, nrow(G), dd$J, byrow = TRUE)
    lp <- rowSums(stats::dbinom(matrix(Y[p, ], nrow(G), dd$J, byrow = TRUE), 1, stats::plogis(eta), log = TRUE))
    ll <- ll + log(sum(W * exp(lp)))
  }
  expect_equal(o$value, ll, tolerance = 1e-10)
  expect_equal(rowSums(o$weights), rep(1, nrow(o$weights)), tolerance = 1e-12)
  # 對 r 加總後，同一個人每組的 g 事後分配相同
  wg <- apply(array(o$weights, c(nrow(o$weights), 9, 9)), c(1, 2), sum)
  p_of <- setup$bifactor$person
  expect_equal(wg[p_of == 1, ][1, ], wg[p_of == 1, ][2, ], tolerance = 1e-12)
})

test_that("bifactor ECM: monotone, and matches mirt::bfactor()", {
  skip_if(!identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  skip_if_not_installed("mirt")
  dd <- sim_bifactor(N = 500, seed = 3)
  fit <- cond_ecm(cond_model(model_bifactor, dd), prior = "ml", tol = 1e-6, n_nodes = 21)
  expect_true(fit$converged)
  expect_gt(min(diff(fit$objective)), -1e-8)
  mb <- mirt::bfactor(as.data.frame(matrix(dd$y, dd$N)), dd$grp, verbose = FALSE, quadpts = 21,
    technical = list(NCYCLES = 3000))
  expect_lt(abs(tail(fit$objective, 1) - mirt::extract.mirt(mb, "logLik")), 0.05)
  cf <- mirt::coef(mb, simplify = TRUE)$items
  ok <- fit$values$as < 3
  expect_lt(max(abs(fit$values$ag - cf[, 1])[ok]), 0.1)
  expect_lt(max(abs(fit$values$b + cf[, "d"])[ok]), 0.1)
})

test_that("bifactor refuses adaptive quadrature; xpd scores are per person", {
  dd <- sim_bifactor(N = 60, S = 2, per = 3)
  cm <- cond_model(model_bifactor, dd)
  expect_error(cond_ecm(cm, prior = "ml", n_nodes = 7, adaptive = TRUE), "bifactor")
  fit <- cond_ecm(cm, prior = "ml", n_nodes = 7, tol = 1e-8)
  setup <- fit$setup
  setup$stack_cache <- new.env(parent = emptyenv())
  lp <- jaba.cond:::unit_log_marginal(cm, setup, fit$values)
  expect_length(lp, dd$N)
  expect_equal(sum(lp), tail(fit$objective, 1), tolerance = 1e-8)
})
