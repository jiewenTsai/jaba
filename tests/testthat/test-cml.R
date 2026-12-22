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

test_that("the CML score and information equal numerical derivatives", {
  set.seed(3)
  J <- 5
  L <- 3
  D <- matrix(stats::rnorm(J * L, 0, 1.2), J)
  pats <- list(0:4, c(0L, 2L, 3L), c(1L, 4L), 3L)
  cn <- lapply(pats, \(p) as.numeric(stats::rpois(length(p) * L + 1, 8)))
  m <- matrix(as.numeric(stats::rpois(J * L, 30)), J)
  r <- .cml_score(D, m, pats, cn, TRUE)
  f <- function(D) .cml_loglik(D, m, pats, cn)
  bump <- function(k, h) replace(D, k, D[k] + h)
  expect_close(r$value, f(D), 1e-9)
  expect_close(as.vector(r$grad), vapply(1:15, \(k) (f(bump(k, 1e-5)) - f(bump(k, -1e-5))) / 2e-5, numeric(1)), 1e-6)
  g <- function(D) as.vector(.cml_score(D, m, pats, cn, FALSE)$grad)
  expect_close(r$info, -vapply(1:15, \(k) (g(bump(k, 1e-5)) - g(bump(k, -1e-5))) / 2e-5, numeric(15)), 1e-6)
})

test_that("Newton and the log-scale fallback give the same CML fit, also for transformed parameters", {
  d <- sim_poly(N = 300, J = 4, type = "pcm")
  d$fixd <- matrix(NA, d$J, d$L)
  d$fixd[1, 1] <- 0
  rsm <- jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = J)
    w ~ gamma(2, 2)
    theta ~ normal(0, 1, dim = N)
    y ~ partial_credit(eta = theta[person], steps = b[item] + w * k0, observed = TRUE)
  })
  d2 <- d
  d2$k0 <- seq_len(d$L) - 1
  for (case in list(list(model_pcm_cml, d, "map"), list(model_pcm_cml, d, "ml"), list(rsm, d2, "map"))) {
    cm <- cond_model(case[[1]], case[[2]], cml = "theta")
    a <- cond_ecm(cm, prior = case[[3]])
    expect_equal(a$method, "newton")
    b <- local({
      testthat::local_mocked_bindings(cml_newton = function(...) NULL, .package = "jaba.cond")
      cond_ecm(cm, prior = case[[3]])
    })
    expect_true(a$converged)
    expect_close(a$objective, b$objective, 1e-6)
    expect_close(unlist(a$values[cm$cml$item_vars]), unlist(b$values[cm$cml$item_vars]), 1e-4)
    expect_close(unlist(a$se), unlist(b$se), 1e-3)
  }
})
