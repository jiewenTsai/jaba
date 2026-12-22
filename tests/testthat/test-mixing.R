# Newton 提議的 MH 與概似不變的群移動（R/mixing.R）

m_cut <- jaba.ir::jaba_model({
  cc ~ normal(0, 3, dim = c(J, L)) |> ordered(axis = 2)
  y ~ ordered_logistic(eta = x, cutpoints = cc[item, ], observed = TRUE)
})

sim_cut <- function(n, J, seed) {
  set.seed(seed)
  x <- rnorm(n * J)
  item <- rep(seq_len(J), each = n)
  y <- findInterval(x + rlogis(n * J), c(-0.7, 0.9)) + 1
  list(J = J, L = 2, x = x, item = item, y = y)
}

# 一題兩個切點的事後平均與標準差（301 × 301 格點）
cut_posterior <- function(x, y) {
  lp <- function(c1, c2) {
    if (c2 <= c1) return(-Inf)
    pr <- cbind(plogis(c1 - x), plogis(c2 - x) - plogis(c1 - x), 1 - plogis(c2 - x))
    sum(log(pr[cbind(seq_along(y), y)])) + dnorm(c1, 0, 3, log = TRUE) + dnorm(c2, 0, 3, log = TRUE)
  }
  g1 <- seq(-3.5, 2, length.out = 301)
  g2 <- seq(-1.5, 4, length.out = 301)
  L <- outer(g1, g2, Vectorize(lp))
  W <- exp(L - max(L))
  W <- W / sum(W)
  mean <- c(sum(W * g1), sum(t(W) * g2))
  list(mean = mean, sd = sqrt(c(sum(W * g1^2), sum(t(W) * g2^2)) - mean^2))
}

test_that("Newton proposals target the exact posterior of ordered cutpoints", {
  skip_if_not_installed("coda")
  d <- sim_cut(60, 2, 3)
  cm <- cond_model(m_cut, d)
  set.seed(11)
  g <- cond_gibbs(cm, n_iter = 10000, n_burn = 1000)
  ess <- coda::effectiveSize(g$draws)
  # cc 是 J × L，按欄存：cc[1, 1], cc[2, 1], cc[1, 2], cc[2, 2]
  for (j in 1:2) {
    ref <- cut_posterior(d$x[d$item == j], d$y[d$item == j])
    cols <- c(j, j + 2)
    z <- (colMeans(g$draws[, cols]) - ref$mean) / (ref$sd / sqrt(ess[cols]))
    expect_true(all(abs(z) < 4), info = paste("item", j, paste(round(z, 2), collapse = " ")))
    expect_close(apply(g$draws[, cols], 2, sd) / ref$sd, c(1, 1), 0.05)
  }
})

test_that("blocks with the same units share one proposal, and the moves are found", {
  want <- list(
    grm = list(c("a+cc", "theta"), c("shift(theta)", "scale(theta)")),
    pcm = list(c("s", "d", "theta"), c("shift(theta)", "scale(theta)")),
    gpcm = list(c("a+d", "theta"), c("shift(theta)", "scale(theta)")),
    tppcm = list(c("a+d", "theta"), c("shift(theta)", "scale(theta)")),
    nrm = list(c("sl+ic", "theta"), c("shift(theta)", "scale(theta)"))
  )
  set.seed(5)
  for (w in names(want)) {
    d <- sim_poly(N = 60, J = 4, type = if (w == "nrm") "tppcm" else w)
    err <- cond_check_mixing(cond_model(get(paste0("model_", w)), d))
    expect_setequal(names(err), unlist(want[[w]]))
    expect_lt(max(err), 1e-7)
  }
  # 共軛的 2PL 也有群移動
  err <- cond_check_mixing(cond_model(model_2pl, sim_2pl()))
  expect_setequal(names(err), c("shift(theta)", "scale(theta)"))
  expect_lt(max(err), 1e-7)
  # theta 同時進兩個宣告，沒有抵銷的辦法；tau 與 beta 可以一起平移
  err <- cond_check_mixing(cond_model(model_rt, sim_2pl()))
  expect_named(err, "shift(tau)")
  expect_lt(max(err), 1e-7)
})

test_that("Geweke test of the GRM with Newton proposals and moves", {
  skip_on_cran()
  m <- jaba.ir::jaba_model({
    a ~ lognormal(0, 0.4, dim = J)
    cc ~ normal(0, 1.5, dim = c(J, L)) |> ordered(axis = 2)
    theta ~ normal(0, 1, dim = N)
    y ~ ordered_logistic(eta = a[item] * theta[person], cutpoints = cc[item, ], observed = TRUE)
  })
  d <- list(N = 12, J = 2, L = 2, person = rep(1:12, 2), item = rep(1:2, each = 12), y = rep(1:3, 8))
  set.seed(9)
  res <- cond_geweke(cond_model(m, d), n_iter = 20000, n_forward = 20000)
  expect_lt(max(abs(res$z)), z_max)
})

test_that("Newton proposals with moves mix better than the random walk", {
  skip_if_not_installed("coda")
  skip_on_cran()
  cm <- cond_model(model_grm, sim_poly(N = 500, J = 5, type = "grm"))
  run <- function(...) {
    set.seed(3)
    g <- cond_gibbs(cm, n_iter = 1500, n_burn = 500, monitor = c("a", "cc"), ...)
    list(ess = coda::effectiveSize(g$draws), mean = colMeans(g$draws), sd = apply(g$draws, 2, sd))
  }
  new <- run()
  old <- run(mh = "rw", moves = FALSE)
  expect_gt(median(new$ess), 3 * median(old$ess))
  z <- (new$mean - old$mean) / sqrt(new$sd^2 / new$ess + old$sd^2 / old$ess)
  expect_lt(max(abs(z)), z_max)
})

model_groups <- jaba.ir::jaba_model({
  mu ~ normal(0, 1, dim = G) |> fix(fixmu)
  s2 ~ inv_gamma(4, 3, dim = G)
  d ~ normal(0, 1, dim = c(J, L))
  theta ~ normal(mu[g], sqrt(s2[g]), dim = N) |> quadrature()
  y ~ partial_credit(eta = theta[person], steps = d[item, ], observed = TRUE)
})
sim_groups <- function(N, J, G = 3L, seed = 4, spread = 1) {
  set.seed(seed)
  g <- rep(seq_len(G), length.out = N)
  th <- stats::rnorm(N, spread * (g - 2), 1)
  D <- matrix(stats::rnorm(J * 2, 0, 0.7), J)
  # 相鄰的群共用一半的題目
  keep <- outer(g, seq_len(J), \(g, j) abs((j - 1) / (J - 1) * (G - 1) + 1 - g) <= 1)
  Y <- sapply(seq_len(J), \(j) sapply(th, \(t) sample(1:3, 1, prob = exp(c(0, cumsum(t - D[j, ]))))))
  at <- which(keep, arr.ind = TRUE)
  list(y = Y[at], person = at[, 1], item = at[, 2], g = g, N = N, J = J, L = 2L, G = G, fixmu = c(NA, 0, NA))
}

test_that("group means travel with the shift, and the moves of weakly linked groups pass the Geweke test", {
  cm <- cond_model(model_groups, sim_groups(30, 4L))
  err <- cond_check_mixing(cm)
  expect_true("shift(theta, mu)" %in% names(err))
  expect_lt(max(err), 1e-7)
  l <- add_moves(cm, cond_plan(cm), list())$link
  expect_equal(l$items, "d")
  expect_gt(length(link_directions(cm, l, cm$values)), 0)
  skip_on_cran()
  cm <- cond_model(model_groups, sim_groups(12, 3L))
  set.seed(21)
  res <- cond_geweke(cm, n_iter = 20000, n_forward = 20000)
  res <- res[!grepl("mu[2]", res$moment, fixed = TRUE), ]
  expect_lt(max(abs(res$z)), z_max)
})
