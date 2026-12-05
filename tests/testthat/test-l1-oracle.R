# 逐列對照（R/oracle.R）：產生的 RTMB 聯合目標函數 vs IR 上逐列直譯，兩個點都要一致。
# 黃金模式集上的全面比較在 bench/golden/golden.R；這裡只鎖住各種參數轉換與跳過規則

expect_oracle_agrees <- function(model) {
  oc <- ir_oracle_check(model)
  expect_true(all(is.na(oc$skip)))
  expect_lt(max(abs(oc$diff) / pmax(1, abs(oc$gen))), 1e-10)
}

test_that("the oracle agrees with the generated objective (ML, Laplace layer)", {
  set.seed(3)
  group <- rep(1:10, each = 8)
  x <- rnorm(80)
  y <- rbinom(80, 1, plogis(-0.5 + x + rnorm(10, 0, 0.8)[group]))
  code <- quote({
    beta0 ~ dnorm(0, sd = 10)
    beta1 ~ dnorm(0, sd = 10)
    sigma ~ dunif(0, 10)
    for (g in 1:G) u[g] ~ dnorm(0, sd = sigma)
    for (i in 1:N) y[i] ~ dbern(ilogit(beta0 + beta1 * x[i] + u[group[i]]))
  })
  md <- jaba(code, data = list(y = y, x = x), constants = list(N = 80, G = 10, group = group),
    inits = list(beta0 = 0, beta1 = 0, sigma = 1, u = rep(0, 10)), fixed = c("beta0", "beta1", "sigma"),
    random = "u")
  expect_oracle_agrees(md)
})

test_that("the oracle includes the log Jacobian of log, simplex and pd parameters (Bayes)", {
  expect_oracle_agrees(make_conj(conj_data()))
  expect_oracle_agrees(make_wish(bayes = TRUE))
  expect_oracle_agrees(make_wish(bayes = FALSE))
  set.seed(1)
  code <- quote({
    p[1:3] ~ ddirch(alpha[1:3])
    s ~ dunif(0, 5)
    for (i in 1:N) {
      k[i] ~ dcat(p[1:3])
      y[i] ~ dnorm(0, sd = s)
    }
  })
  md <- jaba(code, data = list(k = sample(1:3, 40, TRUE), y = rnorm(40)),
    constants = list(N = 40, alpha = c(1, 1, 1)), inits = list(p = rep(1 / 3, 3), s = 1), bayes = TRUE)
  expect_oracle_agrees(md)
})

test_that("a point where the probability scale saturates is skipped, not reported as a difference", {
  code <- quote({
    b ~ dnorm(0, sd = 10)
    for (i in 1:N) y[i] ~ dbern(ilogit(b * x[i]))
  })
  md <- jaba(code, data = list(y = c(0, 1, 1, 0), x = c(-1, 1, 2, 3) * 1e5), constants = list(N = 4),
    inits = list(b = 0), fixed = "b")
  oc <- ir_oracle_check(md)
  expect_equal(oc$diff[oc$point == "start"], 0, tolerance = 1e-10)
  expect_match(oc$skip[oc$point == "moved"], "not finite")
})

test_that("unsupported models return a reason instead of a comparison", {
  oc <- ir_oracle_check(make_lca(lca_data(n = 50)))
  expect_identical(oc$skip, "marginalize")
})
