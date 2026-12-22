# 概似與梯度一次算完（.score_by、.affine_score）：和差分比，新舊兩條路的結果相同

`%|na|%` <- function(a, b) if (is.na(a)) b else unname(a)

without_fused <- function(code) {
  testthat::local_mocked_bindings(has_score = function(cm, k) FALSE, .package = "jaba.cond")
  code
}
model_grm_probit <- jaba.ir::jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  cc ~ normal(0, 3, dim = c(J, L)) |> ordered(axis = 2)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ ordered_probit(eta = a[item] * theta[person], cutpoints = cc[item, ], observed = TRUE)
})
poly_case <- function(w, N = 200, J = 4) {
  set.seed(7)
  cond_model(get(paste0("model_", w)), sim_poly(N = N, J = J, type = c(nrm = "tppcm", grm_probit = "grm")[w] %|na|% w))
}

test_that("fused likelihood and gradient equal central differences for all categorical models", {
  for (w in c("pcm", "gpcm", "tppcm", "nrm", "grm", "grm_probit")) {
    cm <- poly_case(w)
    v <- sorted_jitter(cm)
    for (g in mh_groups(cm, cond_plan(cm))) {
      u <- group_free(g, v)
      s <- group_score(cm, g, v, u)
      expect_false(is.null(s))
      f <- function(u) group_logtarget(cm, g, v, u)
      expect_equal(s$f, f(u), tolerance = 1e-12)
      num <- vapply(seq_len(g$D), \(k) (f(u + 1e-5 * (g$tab$pos == k)) - f(u - 1e-5 * (g$tab$pos == k))) / 2e-5, numeric(g$n_unit))
      expect_close(s$G, num, 1e-5 * (1 + max(abs(num))))
    }
  }
})

test_that("the fused Newton CM step reaches the same ML and MAP estimates", {
  for (w in c("pcm", "gpcm", "tppcm", "nrm", "grm", "grm_probit")) for (prior in c("ml", "map")) {
    cm <- poly_case(w, N = 400)
    init <- cm$values
    if (w == "nrm") init$sl[] <- rep(c(0, 0.7, 1.4, 2.1)[seq_len(ncol(init$sl))], each = nrow(init$sl))
    if (w == "tppcm") init$a[] <- 1
    fit <- \() suppressWarnings(cond_ecm(cm, prior = prior, init = init, tol = 1e-10, max_iter = 3000))
    new <- fit()
    old <- without_fused(fit())
    expect_true(new$converged)
    expect_close(utils::tail(new$objective, 1), utils::tail(old$objective, 1), 1e-5)
  }
})

test_that("fused scores do not depend on the number of threads", {
  cm <- poly_case("gpcm", N = 3000)
  g <- mh_groups(cm, cond_plan(cm))[[1]]
  run <- function(n) {
    old <- cond_threads(n)
    on.exit(cond_threads(old))
    group_score(cm, g, cm$values, group_free(g, cm$values))
  }
  expect_identical(run(1), run(4))
})

test_that("multi-group PCM: the latent prior can have estimated means and variances (TAM)", {
  skip_if_not_installed("TAM")
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 10, dim = G) |> fix(fixmu)
    s2 ~ inv_gamma(1, 1, dim = G)
    d ~ normal(0, 10, dim = c(J, L))
    theta ~ normal(mu[wave], sqrt(s2[wave]), dim = N) |> quadrature()
    y ~ partial_credit(eta = theta[person], steps = d[item, ], observed = TRUE)
  })
  set.seed(2)
  N <- 600
  g <- rep(1:3, each = 200)
  th <- stats::rnorm(N, c(-1, 0, 1)[g], c(0.4, 1, 1.3)[g])
  D <- matrix(stats::rnorm(12, 0, 0.7), 4)
  W <- sapply(1:4, \(j) sapply(th, \(t) sample(0:3, 1, prob = exp(c(0, cumsum(t - D[j, ]))))))
  dat <- list(y = as.vector(W) + 1L, person = rep(1:N, 4), item = rep(1:4, each = N), wave = g, N = N, J = 4L, L = 3L,
    G = 3L, fixmu = c(0, NA, NA))
  fit <- cond_ecm(cond_model(m, dat), prior = "ml", tol = 1e-9)
  ref <- TAM::tam.mml(W, irtmodel = "PCM", group = g, verbose = FALSE,
    control = list(nodes = seq(-8, 8, length.out = 161), maxiter = 5000, conv = 1e-7, convD = 1e-7))
  expect_true(fit$converged)
  expect_close(utils::tail(fit$objective, 1), as.numeric(stats::logLik(ref)), 5e-3)
  expect_close(as.vector(t(fit$values$d)), ref$xsi$xsi, 5e-3)
  expect_close(fit$values$s2, as.vector(tapply(ref$variance, g, \(x) x[1])), 1e-2)
})

test_that("the weighted node kernel gives the right gradient and Hessian for every category family", {
  set.seed(12)
  n <- 40
  L <- 3
  Q <- 5
  T <- array(stats::rnorm(n * Q), c(n, Q, 1))
  W <- matrix(stats::rexp(n * Q), n)
  W <- W / rowSums(W)
  y <- rep(c(1, 2, 3, 4), length.out = n)
  id <- seq_len(n)
  for (kind in 3:6) {
    K <- if (kind == 4) L + 1 else L
    # u1、u2、u3 移動前三個切點（或截距），u4 是斜率
    parts <- function(u) {
      cut <- matrix(c(-1, 0.2, 1.1, 0.4)[seq_len(K)], n, K, byrow = TRUE)
      cut[, 1:3] <- cut[, 1:3] + rep(u[1:3], each = n)
      slope <- 1 + u[4]
      if (kind == 4) return(list(g0 = numeric(n), G = matrix(0, n, 1), cut = cut, disc = matrix(slope * (0:3), n, K, byrow = TRUE)))
      list(g0 = rep(0.1, n), G = matrix(slope, n, 1), cut = cut, disc = matrix(1, 1, 1))
    }
    f <- function(u, moves = FALSE, hess = FALSE) {
      moved <- if (moves) lapply(1:4, \(k) parts(u + 1e-6 * (1:4 == k))) else list()
      .affine_score(kind, y, parts(u), moved, 1e-6, id, T, W, hess, rep(1L, n), 1L, numeric(0))[1, ]
    }
    u <- c(0.1, -0.2, 0.05, 0.3)
    s <- f(u, TRUE, TRUE)
    e <- diag(1e-5, 4)
    expect_close(s[2:5], vapply(1:4, \(k) (f(u + e[k, ]) - f(u - e[k, ])) / 2e-5, numeric(1)), 1e-5)
    H <- vapply(1:4, \(k) (f(u + e[k, ], TRUE)[2:5] - f(u - e[k, ], TRUE)[2:5]) / 2e-5, numeric(4))
    expect_close(s[-(1:5)], -t(H)[upper.tri(H, TRUE)], 1e-3)
  }
})
