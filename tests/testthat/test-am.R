# 適應式 Metropolis（整個單位一起提議）：事後分配對上數值積分，關掉時抽樣和舊版相同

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

test_that("joint adaptive Metropolis targets the exact posterior of ordered cutpoints", {
  skip_if_not_installed("coda")
  d <- sim_cut(60, 2, 3)
  cm <- cond_model(m_cut, d)
  set.seed(11)
  g <- cond_gibbs(cm, n_iter = 20000, n_burn = 2000, adapt_joint = TRUE)
  expect_gt(g$accept[["cc"]], 0.15)
  expect_lt(g$accept[["cc"]], 0.40)
  ess <- coda::effectiveSize(g$draws)
  # cc 是 J × L，按欄存：cc[1, 1], cc[2, 1], cc[1, 2], cc[2, 2]
  for (j in 1:2) {
    ref <- cut_posterior(d$x[d$item == j], d$y[d$item == j])
    cols <- c(j, j + 2)
    z <- (colMeans(g$draws[, cols]) - ref$mean) / (ref$sd / sqrt(ess[cols]))
    expect_true(all(abs(z) < 4), info = paste("item", j, paste(round(z, 2), collapse = " ")))
  }
})

test_that("the default keeps one-element proposals", {
  d <- sim_cut(30, 2, 5)
  cm <- cond_model(m_cut, d)
  set.seed(2)
  g <- cond_gibbs(cm, n_iter = 100, n_burn = 300)
  expect_null(g$plan$cc$am)
  expect_equal(dim(g$draws), c(100L, 4L))
  expect_gt(g$accept[["cc"]], 0.3)
})
