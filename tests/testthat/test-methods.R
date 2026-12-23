# 結果物件的標準方法（R/methods.R）

test_that("an ML fit gives logLik, df, nobs, AIC and BIC", {
  d <- sim_2pl(N = 80, J = 5, seed = 3)
  cm <- cond_model(model_2pl, d)
  fit <- cond_ecm(cm, prior = "ml")
  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(as.numeric(ll), utils::tail(fit$objective, 1))
  expect_identical(attr(ll, "df"), 10L)
  expect_identical(nobs(fit), 80L)
  expect_equal(AIC(fit), -2 * as.numeric(ll) + 2 * 10)
  expect_equal(BIC(fit), -2 * as.numeric(ll) + log(80) * 10)
  expect_named(coef(fit), c(sprintf("a[%d]", 1:5), sprintf("b[%d]", 1:5)))
  expect_equal(unname(coef(fit)), c(fit$values$a, fit$values$b))
})

test_that("vcov, confint and summary agree with cond_se", {
  d <- sim_2pl(N = 80, J = 5, seed = 3)
  fit <- cond_ecm(cond_model(model_2pl, d), prior = "ml")
  se <- cond_se(fit)
  expect_equal(vcov(fit), se$vcov)
  s <- summary(fit)
  expect_named(s, c("par", "estimate", "se", "lower", "upper"))
  expect_equal(s$se, unname(se$se_vector))
  ci <- confint(fit, level = 0.9)
  expect_equal(unname(ci[, 2] - ci[, 1]), unname(2 * stats::qnorm(0.95) * se$se_vector))
  expect_equal(unname(confint(fit, "b[2]")[1, ]), c(s$lower[7], s$upper[7]))
  expect_true(all(is.na(summary(fit, se = FALSE)$se)))
})

test_that("at a posterior mode logLik is the likelihood part and AIC is NA", {
  d <- sim_2pl(N = 80, J = 5, seed = 3)
  cm <- cond_model(model_2pl, d)
  fit <- cond_ecm(cm, prior = "map")
  ll <- logLik(fit)
  ref <- ecm_objective(cm, ecm_setup(cm, fit$plan, "ml", NULL), fit$values)$value
  expect_equal(as.numeric(ll), ref, tolerance = 1e-10)
  expect_gt(as.numeric(ll), utils::tail(fit$objective, 1))
  expect_true(is.na(attr(ll, "df")))
  expect_true(is.na(AIC(fit)))
  # 眾數不是概似的極大點
  expect_lt(as.numeric(ll), as.numeric(logLik(cond_ecm(cm, prior = "ml"))))
})

test_that("Gibbs draws carry a class and stay a list", {
  d <- sim_2pl(N = 40, J = 4, seed = 5)
  cm <- cond_model(model_2pl, d)
  set.seed(11)
  g <- cond_gibbs(cm, n_iter = 300, n_burn = 100, monitor = c("a", "b"))
  expect_s3_class(g, "jaba_cond_gibbs")
  expect_true(is.list(g))
  s <- summary(g)
  expect_named(s, c("par", "mean", "sd", "q2.5", "q50", "q97.5", "ess", "rhat"))
  expect_identical(s$par, colnames(g$draws))
  expect_equal(s$mean, unname(colMeans(g$draws)))
  expect_equal(coef(g), colMeans(g$draws))
  expect_equal(vcov(g), stats::cov(g$draws))
  expect_identical(as.matrix(g), g$draws)
  expect_true(all(s$ess > 0 & s$ess <= 300 * log10(300)))
  expect_output(print(g), "300 kept draws of 8 monitored elements, 1 chain")
})

test_that("ess and split R-hat give known answers", {
  set.seed(2)
  n <- 20000
  x <- as.numeric(stats::filter(stats::rnorm(n), 0.5, "recursive"))
  # AR(1)，rho = 0.5：理論值 n (1 - rho) / (1 + rho) = 6667
  expect_equal(mcmc_ess(x), n / 3, tolerance = 0.06)
  expect_equal(mcmc_split_rhat(x), 1, tolerance = 0.005)
  z <- stats::rnorm(n)
  expect_equal(mcmc_ess(z), n, tolerance = 0.06)
  expect_gt(mcmc_split_rhat(z + seq(0, 3, length.out = n)), 1.2)
  expect_true(is.na(mcmc_ess(rep(1, 100))))
  expect_true(is.na(mcmc_split_rhat(rep(1, 100))))
  skip_if_not_installed("posterior")
  # posterior 的變異數估計式略有不同（6470.83 對 6471.33）
  expect_equal(mcmc_ess(x), posterior::ess_basic(x), tolerance = 1e-3)
  expect_equal(mcmc_split_rhat(x), posterior::rhat_basic(x), tolerance = 1e-8)
})
