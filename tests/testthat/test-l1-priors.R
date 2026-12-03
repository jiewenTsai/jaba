# 預設先驗：沒寫先驗的未知數由 jaba 補上（PC prior 給標準差）

test_that("PC prior densities integrate to one and match the exponential on sigma", {
  u <- 2
  alpha <- 0.01
  lambda <- -log(alpha) / u
  f_sd <- function(x) exp(vec_dist$dpc_sd(x, u, alpha))
  f_prec <- function(x) exp(vec_dist$dpc_prec(x, u, alpha))
  expect_equal(integrate(f_sd, 0, Inf)$value, 1, tolerance = 1e-6)
  expect_equal(integrate(f_prec, 0, Inf)$value, 1, tolerance = 1e-5)
  # P(sigma > u) = alpha
  expect_equal(integrate(f_sd, u, Inf)$value, alpha, tolerance = 1e-6)
  # tau = 1 / sigma^2：P(tau < 1 / u^2) = P(sigma > u) = alpha
  expect_equal(integrate(f_prec, 0, 1 / u^2)$value, alpha, tolerance = 1e-5)
  expect_equal(f_sd(1.3), lambda * exp(-lambda * 1.3))
})

test_that("roles of unknowns without priors are read from where they appear", {
  code <- nimbleCode({
    for (i in 1:N) {
      z[i] ~ dcat(w[1:2])
      y[i] ~ dnorm(b0 + b1 * x[i] + u[g[i]], sd = s)
      k[i] ~ dbern(p[z[i]])
    }
    for (j in 1:G) {
      u[j] ~ dnorm(0, prec_u)
    }
  })
  roles <- prior_roles(code, c("w", "b0", "b1", "s", "p", "prec_u"))
  expect_equal(unname(roles), c("simplex", "coef", "coef", "sd", "prob", "prec"))
  expect_setequal(undeclared_unknowns(code, list(y = 1, k = 1), list(x = 1, g = 1, N = 1, G = 1)),
    c("w", "b0", "b1", "s", "p", "prec_u"))
  expect_true(all(c("b1", "x") %in% product_factors(code)))
})

test_that("a random-intercept model without priors equals lmer and shows the priors it added", {
  data(sleepstudy, package = "lme4")
  code <- nimbleCode({
    for (i in 1:N) {
      rt[i] ~ dnorm(b0 + u[subj[i]] + b1 * days[i], sd = sigma)
    }
    for (s in 1:S) {
      u[s] ~ dnorm(0, sd = tau)
    }
  })
  dat <- list(rt = sleepstudy$Reaction, days = sleepstudy$Days, subj = sleepstudy$Subject,
    N = nrow(sleepstudy), S = 18)
  fit <- jaba_ml(code, dat)
  ref <- lme4::lmer(Reaction ~ Days + (1 | Subject), sleepstudy, REML = FALSE)
  expect_equal(-fit$nll, as.numeric(logLik(ref)), tolerance = 1e-7)
  expect_setequal(fit$model$layers$log_par, c("sigma", "tau"))
  expect_output(print(fit), "tau ~ dpc_sd\\(56.3, 0.01\\)")
  expect_output(print(fit), "b0 ~ dnorm\\(0, sd = 563\\)")
})

test_that("a 2PL without item priors starts the slopes at 1 and matches mirt", {
  y <- lsat7_y()
  code <- nimbleCode({
    for (p in 1:P) {
      theta[p] ~ dnorm(0, 1)
      for (j in 1:J) {
        y[p, j] ~ dbern(ilogit(a[j] * (theta[p] - b[j])))
      }
    }
  })
  fit <- jaba_ml(code, list(y = y, P = nrow(y), J = ncol(y)), latent = "theta")
  expect_equal(fit$nll, 2658.805, tolerance = 1e-6)
})
