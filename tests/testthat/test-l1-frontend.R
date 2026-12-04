# 簡易介面：一個 data、不給 inits、latent 自動分層

test_that("one data list is split into data and constants, factors become codes", {
  code <- nimbleCode({
    for (i in 1:N) {
      y[i] ~ dnorm(b0 + u[g[i]], sd = s)
    }
  })
  df <- data.frame(y = 1:4, g = factor(c("a", "b", "a", "b")))
  sp <- split_inputs(code, c(as.list(df), N = 4), list())
  expect_equal(names(sp$data), "y")
  expect_equal(sp$constants$g, c(1L, 2L, 1L, 2L))
  expect_equal(sp$constants$N, 4)
  expect_error(split_inputs(code, list(y = 1, g = "a"), list()), "text")
})

test_that("regression without inits or layers equals lm()", {
  code <- nimbleCode({
    for (i in 1:N) {
      mpg[i] ~ dnorm(b0 + b1 * wt[i], sd = sigma)
    }
    b0 ~ dnorm(0, sd = 100)
    b1 ~ dnorm(0, sd = 100)
    sigma ~ dunif(0, 100)
  })
  fit <- jaba_ml(code, list(mpg = mtcars$mpg, wt = mtcars$wt, N = nrow(mtcars)))
  ref <- stats::lm(mpg ~ wt, mtcars)
  expect_equal(-fit$nll, as.numeric(logLik(ref)), tolerance = 1e-8)
  expect_equal(unname(fit$par[1:2]), unname(coef(ref)), tolerance = 1e-6)
  expect_output(print(fit), "parameters \\(estimated\\): +b0, b1, sigma")
})

test_that("hierarchical and discrete unknowns become latent, hyperparameters stay fixed", {
  code <- nimbleCode({
    for (i in 1:N) {
      z[i] ~ dcat(pi[1:2])
      y[i] ~ dnorm(mu[z[i]] + u[g[i]], sd = s)
    }
    for (k in 1:G) {
      u[k] ~ dnorm(0, sd = tau)
    }
    pi[1:2] ~ ddirch(alpha[1:2])
    mu[1] ~ dnorm(0, sd = 10)
    mu[2] ~ dnorm(0, sd = 10)
    s ~ dunif(0, 10)
    tau ~ dgamma(1, 1)
  })
  consts <- list(N = 4, G = 2, g = c(1, 1, 2, 2), alpha = c(1, 1))
  dat <- list(y = c(1, 2, 3, 4))
  m <- make_nimble_model(code, consts, dat, list())$m
  ir <- nimble_ir(m, c(consts, dat))
  lay <- auto_layers(ir, "y", character(), bayes = FALSE)
  expect_setequal(lay$fixed, c("pi", "mu", "s", "tau"))
  expect_equal(lay$marginalize, "z")
  expect_equal(lay$log_par, "tau")
  ir <- fill_inits(ir, lay$fixed)
  expect_equal(as.numeric(ir$values$pi), c(0.5, 0.5))
  expect_equal(as.numeric(ir$values$s), 5)
  expect_equal(as.numeric(ir$values$tau), 1)
})

test_that("a per-person unknown with a known prior warns unless named in latent", {
  y <- lsat7_y()
  dat <- list(y = y, P = nrow(y), J = ncol(y))
  expect_warning(jaba(code_2pl, dat), "latent = \"theta\"")
  mod <- jaba(code_2pl, dat, latent = "theta")
  expect_equal(mod$layers$sr, "theta")
  expect_equal(mod$sr_adaptive, 10)
  expect_equal(mod$layers$log_par, "a")
  mod_l <- jaba(code_2pl, dat, latent = list(random = "theta"))
  expect_equal(mod_l$layers$random, "theta")
  expect_length(mod_l$layers$sr, 0)
})

test_that("jaba_ml(code, data, latent) is one step and matches mirt for the 2PL", {
  y <- lsat7_y()
  fit <- jaba_ml(code_2pl, list(y = y, P = nrow(y), J = ncol(y)), latent = "theta")
  # mirt 1.47：-logLik 2658.805（適應性求積 10 點）
  expect_equal(fit$nll, 2658.805, tolerance = 1e-6)
  expect_error(jaba_ml(fit$model, list(y = y)), "already built")
})
