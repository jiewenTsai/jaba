# 尖峰與厚板（spike-and-slab）：Gibbs 的 SSVS（gam 是離散區塊）與 ECM 的 EMVS（gam 列舉）

sim_ss <- function(seed = 1) {
  set.seed(seed)
  J <- 6
  n <- 20
  d <- c(0, 0, 0, 0.8, -1.2, 0.15)
  item <- rep(seq_len(J), each = n)
  list(y = d[item] + stats::rnorm(J * n), item = item, J = J, v0 = 0.01, v1 = 1)
}

model_ssvs <- jaba.ir::jaba_model({
  pi ~ beta(1, 1)
  gam ~ bernoulli(pi, dim = J)
  lam ~ normal(0, sqrt(gam * v1 + (1 - gam) * v0), dim = J)
  y ~ normal(lam[item], 1, observed = TRUE)
})

model_emvs <- jaba.ir::jaba_model({
  pi ~ beta(1, 1)
  gam ~ bernoulli(pi, dim = J) |> enumerate()
  lam ~ normal(0, sqrt(gam * v1 + (1 - gam) * v0), dim = J)
  y ~ normal(lam[item], 1, observed = TRUE)
})

test_that("EMVS: the ECM fixed point is a local maximum of the exact marginal posterior", {
  dd <- sim_ss()
  cm <- cond_model(model_emvs, dd)
  ybar <- as.numeric(tapply(dd$y, dd$item, mean))
  init <- cm$values
  init$lam <- ybar
  fit <- cond_ecm(cm, prior = "map", tol = 1e-12, init = init)
  expect_true(fit$converged)
  expect_gt(min(diff(fit$objective)), -1e-10)
  # 引擎 B：在 R 裡直接寫邊際後驗（gam 加總掉），從同一個起點用 optim() 找極大值
  logpost <- function(par) {
    p <- stats::plogis(par[1])
    lam <- par[-1]
    sum(log(p * stats::dnorm(lam, 0, sqrt(dd$v1)) + (1 - p) * stats::dnorm(lam, 0, sqrt(dd$v0)))) +
      sum(stats::dnorm(dd$y, lam[dd$item], 1, log = TRUE))
  }
  # beta(1, 1) 的眾數在 p 的尺度上，不加 logit 的 Jacobian
  o <- stats::optim(c(stats::qlogis(0.5), ybar), \(p) -logpost(p), method = "BFGS",
    control = list(reltol = 1e-14, maxit = 1000))
  expect_equal(fit$values$lam, o$par[-1], tolerance = 1e-5)
  expect_equal(fit$values$pi, stats::plogis(o$par[1]), tolerance = 1e-5)
  expect_equal(tail(fit$objective, 1), -o$value, tolerance = 1e-8)
  # 收斂後的事後納入機率：大效果是 1，零效果小
  w <- jaba.cond:::ecm_objective(cm, fit$setup, fit$values)$weights[, 2]
  expect_true(all(w[4:5] > 0.99))
  expect_true(all(w[c(1:3, 6)] < 0.2))
})

test_that("SSVS: exact conditionals and inclusion probabilities by numerical integration", {
  dd <- sim_ss()
  cm <- cond_model(model_ssvs, dd)
  plan <- cond_plan(cm)
  expect_equal(unname(vapply(plan, `[[`, character(1), "update")), c("beta", "discrete", "normal"))
  chk <- cond_check_conditionals(cm, plan)
  expect_true("gam" %in% names(chk))
  expect_true(all(chk < 1e-8))
  skip_if(!identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  set.seed(2)
  g <- cond_gibbs(cm, n_iter = 8000, n_burn = 500, monitor = c("pi", "gam"))
  n <- tabulate(dd$item)
  ybar <- as.numeric(tapply(dd$y, dd$item, mean))
  # p(ybar_j | gam_j) = N(ybar_j; 0, v_gam + 1 / n_j)，pi 在格點上積分
  m1 <- stats::dnorm(ybar, 0, sqrt(dd$v1 + 1 / n))
  m0 <- stats::dnorm(ybar, 0, sqrt(dd$v0 + 1 / n))
  grid <- seq(5e-5, 1 - 5e-5, length.out = 10000)
  lp <- vapply(grid, \(p) sum(log(p * m1 + (1 - p) * m0)), numeric(1))
  wp <- exp(lp - max(lp))
  wp <- wp / sum(wp)
  incl <- vapply(seq_len(dd$J), \(j) sum(wp * grid * m1[j] / (grid * m1[j] + (1 - grid) * m0[j])), numeric(1))
  est <- colMeans(g$draws[, sprintf("gam[%d]", seq_len(dd$J))])
  bse <- apply(g$draws[, sprintf("gam[%d]", seq_len(dd$J))], 2,
    \(x) max(sd(colMeans(matrix(x, 100))) / sqrt(80), 1e-3))
  expect_lt(max(abs(est - incl) / bse), 4.5)
  expect_lt(abs(mean(g$draws[, "pi"]) - sum(wp * grid)), 0.03)
})
