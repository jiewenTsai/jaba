# 條件最大概似（CML）與貝氏 CML

model_rasch_cml <- jaba.ir::jaba_model({
  b ~ normal(0, 3, dim = J) |> fix(fixb)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

model_pcm_cml <- jaba.ir::jaba_model({
  d ~ normal(0, 3, dim = c(J, L)) |> fix(fixd)
  theta ~ normal(0, 1, dim = N)
  y ~ partial_credit(eta = theta[person], steps = d[item, ], observed = TRUE)
})

sim_rasch <- function(N = 400, J = 6, seed = 3, missing = FALSE) {
  set.seed(seed)
  th <- stats::rnorm(N)
  b <- seq(-1, 1, length.out = J)
  y <- as.integer(stats::runif(N * J) < stats::plogis(rep(th, J) - rep(b, each = N)))
  # 題本設計：前 1/4 的人沒有作答第 1、2 題，再 1/4 沒有作答最後兩題
  if (missing) {
    y[rep(seq_len(N) <= N / 4, J) & rep(seq_len(J) <= 2, each = N)] <- NA
    y[rep(seq_len(N) > N / 4 & seq_len(N) <= N / 2, J) & rep(seq_len(J) > J - 2, each = N)] <- NA
  }
  list(y = y, person = rep(seq_len(N), J), item = rep(seq_len(J), each = N), N = N, J = J,
    fixb = c(0, rep(NA, J - 1)))
}

test_that("Rasch CML equals psychotools::raschmodel(), with and without missing responses", {
  skip_if_not_installed("psychotools")
  for (miss in c(FALSE, TRUE)) {
    d <- sim_rasch(missing = miss)
    cm <- cond_model(model_rasch_cml, d, cml = "theta")
    if (miss) expect_equal(length(cm$cml$patterns), 3)
    f <- cond_ecm(cm, prior = "ml")
    ps <- psychotools::raschmodel(matrix(d$y, d$N, d$J))
    expect_true(f$converged)
    expect_close(f$objective, as.numeric(stats::logLik(ps)), 1e-6)
    expect_close(f$values$b[-1], stats::coef(ps), 1e-5)
    expect_close(f$se$b[-1], sqrt(diag(stats::vcov(ps))), 1e-4)
  }
})

test_that("PCM CML equals psychotools::pcmodel()", {
  skip_if_not_installed("psychotools")
  d <- sim_poly(N = 400, J = 5, type = "pcm")
  d$fixd <- matrix(NA, d$J, d$L)
  d$fixd[1, 1] <- 0
  cm <- cond_model(model_pcm_cml, d, cml = "theta")
  f <- cond_ecm(cm, prior = "ml")
  pp <- psychotools::pcmodel(d$wide)
  expect_close(f$objective, as.numeric(stats::logLik(pp)), 1e-6)
  # psychotools 的參數是累加的門檻（第一題第一個固定為 0）
  expect_close(as.vector(apply(f$values$d, 1, cumsum))[-1], stats::coef(pp), 1e-5)
})

test_that("CML plan drops the person variable and its hyperparameters", {
  m <- jaba.ir::jaba_model({
    b ~ normal(0, 3, dim = J) |> fix(fixb)
    sigma ~ gamma(2, 2)
    theta ~ normal(0, sigma, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  cm <- cond_model(m, sim_rasch(N = 20, J = 3), cml = "theta")
  expect_setequal(cm$cml$excluded, c("theta", "sigma"))
  plan <- cond_plan(cm)
  expect_equal(names(plan), ".cml")
  expect_equal(plan$.cml$free$b, c(FALSE, TRUE, TRUE))
  expect_error(cond_model(model_gpcm, sim_poly(N = 20, J = 3, type = "gpcm"), cml = "theta"), "Rasch")
})

test_that("Bayesian CML: Gibbs draws reproduce the posterior mean from a grid", {
  d <- sim_rasch(N = 150, J = 3, seed = 8)
  cm <- cond_model(model_rasch_cml, d, cml = "theta")
  # 引擎 B：條件概似直接列舉 8 種作答型態
  X <- matrix(d$y, d$N, d$J)
  pats <- as.matrix(expand.grid(0:1, 0:1, 0:1))
  logpost <- function(b) {
    lp <- -pats %*% b
    r <- rowSums(pats)
    lg <- vapply(0:3, \(s) log(sum(exp(lp[r == s]))), numeric(1))
    sum(-X %*% b - lg[rowSums(X) + 1]) + sum(stats::dnorm(b[-1], 0, 3, log = TRUE))
  }
  map <- cond_ecm(cm, prior = "map")
  expect_close(map$objective - logpost(map$values$b), sum(stats::dnorm(0, 0, 3, log = TRUE)), 1e-8)
  g2 <- map$values$b[2] + seq(-6, 6, length.out = 121) * map$se$b[2]
  g3 <- map$values$b[3] + seq(-6, 6, length.out = 121) * map$se$b[3]
  lp <- outer(g2, g3, Vectorize(\(u, v) logpost(c(0, u, v))))
  w <- exp(lp - max(lp))
  w <- w / sum(w)
  mean_grid <- c(sum(rowSums(w) * g2), sum(colSums(w) * g3))
  set.seed(11)
  fit <- cond_gibbs(cm, n_iter = 6000, n_burn = 1000)
  mean_mc <- colMeans(fit$draws)[2:3]
  sd_mc <- apply(fit$draws[, 2:3], 2, stats::sd)
  expect_true(all(abs(mean_mc - mean_grid) < 0.1 * sd_mc))
  expect_true(all(fit$draws[, 1] == 0))
})
