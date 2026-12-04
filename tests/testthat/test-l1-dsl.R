# R 內嵌語法（R/dsl.R，實驗中）：翻成的 BUGS 和手寫的相同，估計結果和 BUGS 寫法相同

# 中介表示裡的 cache 是環境，每次建都是新的物件；其他欄位要完全相同
ir_without_cache <- function(ir) {
  ir$cache <- NULL
  ir
}

model_2pl_dsl <- jaba_model({
  a <- lognormal(0, 1, dim = n_item)
  b <- normal(0, 2, dim = n_item)
  theta <- normal(0, 1, dim = n_person) |> integrate("quadrature")
  eta <- a[item] * (theta[person] - b[item])
  y ~ bernoulli(logit = eta)
})

long_2pl_data <- function(y_wide) {
  list(y = as.vector(y_wide), person = rep(seq_len(nrow(y_wide)), ncol(y_wide)),
    item = rep(seq_len(ncol(y_wide)), each = nrow(y_wide)), n_person = nrow(y_wide), n_item = ncol(y_wide))
}

test_that("2PL in the embedded syntax gives the same IR as hand-written long-format BUGS", {
  dat <- list(y = rep(0:1, 10), person = rep(1:4, 5), item = rep(1:5, each = 4), n_person = 4, n_item = 5)
  tr <- dsl_to_bugs(model_2pl_dsl, dat)
  expect_equal(tr$latent, list(quadrature = "theta"))
  ref <- quote({
    for (i in 1:5) a[i] ~ dlnorm(0, sdlog = 1)
    for (i in 1:5) b[i] ~ dnorm(0, sd = 2)
    for (i in 1:4) theta[i] ~ dnorm(0, sd = 1)
    for (i in 1:20) eta[i] <- a[item[i]] * (theta[person[i]] - b[item[i]])
    for (i in 1:20) y[i] ~ dbern(ilogit(eta[i]))
  })
  expect_identical(ir_without_cache(bugs_ir(tr$code, dat)), ir_without_cache(bugs_ir(ref, dat)))
})

test_that("2PL in the embedded syntax gives the same fit as the wide BUGS model (LSAT7)", {
  y_wide <- lsat7_y()
  fit_dsl <- jaba(model_2pl_dsl, data = long_2pl_data(y_wide), method = "ml")
  fit_bugs <- jaba(code_2pl, data = list(y = y_wide, P = nrow(y_wide), J = ncol(y_wide)),
    latent = list(quadrature = "theta"), method = "ml")
  expect_equal(as.numeric(logLik(fit_dsl)), as.numeric(logLik(fit_bugs)), tolerance = 1e-8)
  # 長格式與寬格式的帶子加總順序不同，最佳化停點差 1e-6 量級
  expect_equal(coef(fit_dsl), coef(fit_bugs), tolerance = 1e-5)
  # mirt 的 2PL：-logLik 2658.805
  expect_equal(-as.numeric(logLik(fit_dsl)), 2658.805, tolerance = 1e-6)
  expect_identical(fit_dsl$model$source$type, "dsl")
})

test_that("Seeds in the embedded syntax gives the same fit as BUGS", {
  seeds <- list(r = c(10, 23, 23, 26, 17, 5, 53, 55, 32, 46, 10, 8, 10, 8, 23, 0, 3, 22, 15, 32, 3),
    n = c(39, 62, 81, 51, 39, 6, 74, 72, 51, 79, 13, 16, 30, 28, 45, 4, 12, 41, 30, 51, 7),
    x1 = c(rep(0, 11), rep(1, 10)), x2 = c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1),
    n_plate = 21)
  model_seeds <- jaba_model({
    alpha0 <- normal(0, 10)
    alpha1 <- normal(0, 10)
    alpha2 <- normal(0, 10)
    alpha12 <- normal(0, 10)
    sigma <- half_normal(1)
    b <- normal(0, sigma, dim = n_plate) |> integrate("laplace")
    r ~ binomial(n, logit = alpha0 + alpha1 * x1 + alpha2 * x2 + alpha12 * x1 * x2 + b)
  })
  code_seeds <- quote({
    alpha0 ~ dnorm(0, sd = 10)
    alpha1 ~ dnorm(0, sd = 10)
    alpha2 ~ dnorm(0, sd = 10)
    alpha12 ~ dnorm(0, sd = 10)
    sigma ~ T(dnorm(0, sd = 1), 0, Inf)
    for (i in 1:N) {
      b[i] ~ dnorm(0, sd = sigma)
      r[i] ~ dbin(ilogit(alpha0 + alpha1 * x1[i] + alpha2 * x2[i] + alpha12 * x1[i] * x2[i] + b[i]), n[i])
    }
  })
  fit_dsl <- jaba(model_seeds, data = seeds, method = "ml")
  fit_bugs <- jaba(code_seeds, data = c(seeds, N = 21), latent = list(laplace = "b"), method = "ml")
  expect_equal(as.numeric(logLik(fit_dsl)), as.numeric(logLik(fit_bugs)), tolerance = 1e-8)
  expect_equal(coef(fit_dsl), coef(fit_bugs), tolerance = 1e-6)
  expect_identical(fit_dsl$model$layers$random, "b")
})

test_that("the embedded syntax gives clear errors", {
  dat <- list(y = c(0, 1, 1), g = c(1, 2, 2), n_g = 2)
  expect_error(dsl_to_bugs(jaba_model({
    for (i in 1:3) y[i] ~ bernoulli(p = 0.5)
  }), dat), "for loops are not allowed")
  expect_error(dsl_to_bugs(jaba_model({
    u <- normal(0, 1, dim = n_g)
    y ~ bernoulli(logit = u)
  }), dat), "`u` has length 2 where length 3 is needed")
  expect_error(dsl_to_bugs(jaba_model({
    y ~ bernoulli(logit = u[g])
  }), dat), "`u` is used before it is defined")
  expect_error(dsl_to_bugs(jaba_model({
    z ~ bernoulli(p = 0.5)
  }), dat), "`z` must be in `data`")
  expect_error(dsl_to_bugs(jaba_model({
    u <- normal(0, 1, dim = n_g) |> integrate("mcmc")
  }), dat), "integrate\\(\"method\"\\)")
  expect_error(dsl_to_bugs(jaba_model({
    u <- normal(0, scale = 1)
  }), dat), "normal\\(\\) has no argument scale")
  expect_error(dsl_to_bugs(jaba_model({
    y ~ bernoulli(p = 0.5, logit = 0)
  }), dat), "exactly one of p = and logit =")
  expect_error(dsl_to_bugs(jaba_model({
    u <- normal(0, 1)
    u <- normal(0, 2)
  }), dat), "defined more than once: u")
})
