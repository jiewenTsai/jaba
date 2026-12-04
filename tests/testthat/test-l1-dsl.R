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
  }), dat), "argument logit of bernoulli\\(\\) for `y` has length 2; it must have length 1 or 3")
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

test_that("a discrete latent class (categorical + integrate(\"sum\")) gives the same fit as BUGS", {
  set.seed(1)
  y <- c(rnorm(120, -1.5, 1), rnorm(80, 2, 1))
  mix <- jaba_model({
    p <- dirichlet(rep(1, n_class))
    mu <- normal(0, 10, dim = n_class)
    sigma <- half_normal(5)
    z <- categorical(p, dim = n) |> integrate("sum")
    y ~ normal(mu[z], sigma)
  })
  tr <- dsl_to_bugs(mix, list(y = y, n = 200, n_class = 2))
  # rep(1, n_class) 只用到資料：先算成常數
  expect_equal(tr$constants, list(p_alpha = c(1, 1)))
  mix_bugs <- quote({
    p[1:2] ~ ddirch(alpha[1:2])
    for (k in 1:2) mu[k] ~ dnorm(0, sd = 10)
    sigma ~ T(dnorm(0, sd = 5), 0, Inf)
    for (i in 1:N) {
      z[i] ~ dcat(p[1:2])
      y[i] ~ dnorm(mu[z[i]], sd = sigma)
    }
  })
  fit_dsl <- jaba(mix, data = list(y = y, n = 200, n_class = 2), inits = list(mu = c(-1, 1)), method = "ml")
  fit_bugs <- jaba(mix_bugs, data = list(y = y, N = 200, alpha = c(1, 1)), inits = list(mu = c(-1, 1)),
    latent = list(sum = "z"), method = "ml")
  expect_identical(fit_dsl$model$layers$marginalize, "z")
  expect_equal(as.numeric(logLik(fit_dsl)), as.numeric(logLik(fit_bugs)), tolerance = 1e-8)
})

test_that("a matrix of latent variables (dim = c(n, 2)) gives the same fit as BUGS and mirt", {
  set.seed(2)
  n_person <- 400
  dimension <- rep(1:2, each = 4)
  a <- c(1.2, 1, 0.8, 1.5, 1.1, 0.9, 1.3, 0.7)
  d <- c(-1, 0, 0.5, 1, -0.5, 0.3, 0, 0.8)
  th <- matrix(rnorm(n_person * 2), n_person, 2)
  pr <- plogis(sweep(th[, dimension] * rep(a, each = n_person), 2, d, "+"))
  yw <- matrix(rbinom(length(pr), 1, pr), n_person)
  n_item <- ncol(yw)
  dat <- list(y = as.vector(yw), person = rep(seq_len(n_person), n_item), item = rep(seq_len(n_item), each = n_person),
    dimension = dimension, n_person = n_person, n_item = n_item)
  model <- jaba_model({
    a <- lognormal(0, 1, dim = n_item)
    d <- normal(0, 2, dim = n_item)
    theta <- normal(0, 1, dim = c(n_person, 2)) |> integrate("quadrature")
    y ~ bernoulli(logit = a[item] * theta[person, dimension[item]] + d[item])
  })
  code <- quote({
    for (j in 1:J) {
      a[j] ~ dlnorm(0, sdlog = 1)
      d[j] ~ dnorm(0, sd = 2)
    }
    for (p in 1:P) for (k in 1:2) theta[p, k] ~ dnorm(0, sd = 1)
    for (p in 1:P) for (j in 1:J) y[p, j] ~ dbern(ilogit(a[j] * theta[p, dimension[j]] + d[j]))
  })
  fit_dsl <- jaba(model, data = dat, method = "ml")
  fit_bugs <- jaba(code, data = list(y = yw, P = n_person, J = n_item, dimension = dimension),
    latent = list(quadrature = "theta"), method = "ml")
  expect_equal(as.numeric(logLik(fit_dsl)), as.numeric(logLik(fit_bugs)), tolerance = 1e-6)
  skip_if_not_installed("mirt")
  fit_mirt <- mirt::mirt(as.data.frame(yw), mirt::mirt.model("F1 = 1-4\nF2 = 5-8"), verbose = FALSE, TOL = 1e-6)
  expect_equal(as.numeric(logLik(fit_dsl)), mirt::extract.mirt(fit_mirt, "logLik"), tolerance = 1e-5)
})

test_that("multi_normal random intercepts and slopes match lme4 (sleepstudy)", {
  skip_if_not_installed("lme4")
  ss <- lme4::sleepstudy
  dat <- list(y = ss$Reaction, time = ss$Days, subj = as.integer(ss$Subject), n_subj = 18)
  model <- jaba_model({
    beta0 <- normal(0, 1000)
    beta1 <- normal(0, 1000)
    sigma <- half_normal(100)
    Sigma <- inv_wishart(3, diag(2))
    u <- multi_normal(c(0, 0), cov = Sigma, dim = n_subj) |> integrate("laplace")
    y ~ normal(beta0 + u[subj, 1] + (beta1 + u[subj, 2]) * time, sigma)
  })
  tr <- dsl_to_bugs(model, dat)
  expect_equal(deparse1(tr$code[[6]]), "for (i in 1L:18L) u[i, 1L:2L] ~ dmnorm(u_mu[1L:2L], cov = Sigma[1L:2L, 1L:2L])")
  fit <- jaba(model, data = dat, inits = list(beta0 = 250, beta1 = 10, sigma = 25, Sigma = diag(c(500, 30))),
    method = "ml")
  expect_identical(fit$model$layers$pd_par, "Sigma")
  ref <- lme4::lmer(Reaction ~ Days + (Days | Subject), lme4::sleepstudy, REML = FALSE)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)), tolerance = 1e-6)
  expect_equal(unname(coef(fit)[c("beta0", "beta1")]), unname(lme4::fixef(ref)), tolerance = 1e-4)
})

test_that("ar1() with measurement error matches arima's ARMA(1, 1)", {
  set.seed(3)
  n_t <- 150
  x <- as.numeric(arima.sim(list(ar = 0.7), n_t, sd = 1))
  y <- 2 + x + rnorm(n_t, 0, 0.7)
  model <- jaba_model({
    mu <- normal(0, 10)
    rho <- uniform(-1, 1)
    sigma <- half_normal(5)
    sigma_y <- half_normal(5)
    x <- ar1(rho, sigma, dim = n_t) |> integrate("laplace")
    y ~ normal(mu + x, sigma_y)
  })
  tr <- dsl_to_bugs(model, list(y = y, n_t = n_t))
  expect_equal(deparse1(tr$code[[6]]), "x[1L] ~ dnorm(0, sd = sigma/sqrt(1 - rho^2))")
  expect_equal(deparse1(tr$code[[7]]), "for (t in 2L:150L) x[t] ~ dnorm(rho * x[t - 1L], sd = sigma)")
  fit <- jaba(model, data = list(y = y, n_t = n_t), inits = list(mu = 2, rho = 0.5, sigma = 1, sigma_y = 0.5),
    method = "ml")
  # AR(1) 加白雜訊就是 ARMA(1, 1)：高斯模式的 Laplace 是精確的，最大概似值相同
  ref <- arima(y, order = c(1, 0, 1), method = "ML")
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)), tolerance = 1e-6)
})

test_that("vector and matrix arguments give clear errors", {
  dat <- list(y = matrix(0, 3, 2), g = c(1, 2, 2), n_g = 2, M = matrix(1, 2, 3))
  expect_error(dsl_to_bugs(jaba_model({
    u <- normal(0, 1, dim = c(n_g, 2))
    v <- u + 1
  }), dat), "`u` is a matrix; index it")
  expect_error(dsl_to_bugs(jaba_model({
    S <- inv_wishart(3, M)
  }), dat), "must be a square matrix")
  expect_error(dsl_to_bugs(jaba_model({
    mu <- normal(0, 1, dim = 3)
    y ~ multi_normal(mu, cov = diag(2))
  }), dat), "different sizes \\(3, 2\\)")
  expect_error(dsl_to_bugs(jaba_model({
    x <- ar1(0.5, 1)
  }), dat), "needs dim = the length of the series")
  expect_error(dsl_to_bugs(jaba_model({
    y ~ multi_normal(c(0, 0), cov = diag(2), prec = diag(2))
  }), dat), "exactly one of cov = and prec =")
})
