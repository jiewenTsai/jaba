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

test_that("at a posterior mode logLik is the likelihood part, and AIC and BIC use it", {
  d <- sim_2pl(N = 80, J = 5, seed = 3)
  cm <- cond_model(model_2pl, d)
  fit <- cond_ecm(cm, prior = "map")
  ll <- logLik(fit)
  ref <- ecm_objective(cm, ecm_setup(cm, fit$plan, "ml", NULL), fit$values)$value
  expect_equal(as.numeric(ll), ref, tolerance = 1e-10)
  expect_gt(as.numeric(ll), utils::tail(fit$objective, 1))
  expect_equal(attr(ll, "df"), 10)
  expect_equal(AIC(fit), -2 * as.numeric(ll) + 20)
  expect_equal(BIC(fit), -2 * as.numeric(ll) + 10 * log(80))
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

test_that("a mixture left at the symmetric point is reported", {
  set.seed(3)
  N <- 150
  J <- 6
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  z <- stats::rbinom(N, 1, 0.5) + 1
  p_true <- rbind(rep(0.2, J), rep(0.8, J))
  y <- stats::rbinom(N * J, 1, p_true[cbind(z[person], item)])
  lca <- jaba.ir::jaba_model({
    p ~ beta(1, 1, dim = c(2, J))
    w ~ dirichlet(c(1, 1))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p[z[person], item], observed = TRUE)
  })
  cm <- cond_model(lca, list(y = y, person = person, item = item, N = N, J = J))
  # 預設起始值兩類相同：停在對稱點，以前回報收斂而沒有任何訊息
  expect_warning(fit <- cond_ecm(cm, prior = "ml"), "classes are identical")
  expect_true(fit$identical_classes)
  expect_output(print(fit), "The classes are identical")
  init <- cm$values
  init$p <- rbind(rep(0.3, J), rep(0.7, J))
  expect_no_warning(fit2 <- cond_ecm(cm, prior = "ml", init = init))
  expect_false(fit2$identical_classes)
  expect_gt(utils::tail(fit2$objective, 1), utils::tail(fit$objective, 1) + 50)
  expect_equal(sort(rowMeans(fit2$values$p)), c(0.2, 0.8), tolerance = 0.1)
})

test_that("printing a model shows its variables, not the data", {
  cm <- cond_model(model_2pl, sim_2pl(N = 20, J = 3)[c("y", "person", "item", "N", "J")])
  out <- utils::capture.output(print(cm))
  expect_match(out[1], "jaba model: [0-9]+ unknown variables")
  expect_true(any(grepl("theta: 20", out)))
  expect_lt(length(out), 25)
})

test_that("some classes that coincide are named, except when they are equal by design", {
  set.seed(1)
  N <- 300
  J <- 6
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  p_true <- rbind(rep(0.15, J), rep(c(0.85, 0.2), each = 3), rep(0.85, J))
  z <- sample(3, N, TRUE)
  y <- stats::rbinom(N * J, 1, p_true[cbind(z[person], item)])
  lca <- jaba.ir::jaba_model({
    p ~ beta(1, 1, dim = c(3, J))
    w ~ dirichlet(c(1, 1, 1))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p[z[person], item], observed = TRUE)
  })
  cm <- cond_model(lca, list(y = y, person = person, item = item, N = N, J = J))
  init <- cm$values
  init$p <- rbind(rep(0.3, J), rep(0.3, J), rep(0.7, J))
  expect_warning(fit <- cond_ecm(cm, prior = "ml", init = init), "classes 1 and 2 have the same parameters")
  expect_equal(fit$same_classes, list(1:2))
  expect_false(fit$identical_classes)
  expect_output(print(fit), "Classes 1 and 2 have the same parameters")
  init$p <- rbind(rep(0.2, J), rep(c(0.7, 0.3), each = 3), rep(0.8, J))
  expect_no_warning(fit3 <- cond_ecm(cm, prior = "ml", init = init))
  expect_length(fit3$same_classes, 0)
  expect_gt(utils::tail(fit3$objective, 1), utils::tail(fit$objective, 1) + 10)

  # classes 1 and 3, and 2 and 4, use the same item probabilities by construction
  tied <- jaba.ir::jaba_model({
    p ~ beta(1, 1, dim = c(2, J))
    w ~ dirichlet(c(1, 1, 1, 1))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p[prof[z[person]], item], observed = TRUE)
  })
  cm <- cond_model(tied, list(y = y, person = person, item = item, N = N, J = J, prof = c(1, 2, 1, 2)))
  init <- cm$values
  init$p <- rbind(rep(0.3, J), rep(0.7, J))
  fit4 <- cond_ecm(cm, prior = "ml", init = init)
  expect_length(same_class_groups(fit4$posterior), 2)
  expect_length(fit4$same_classes, 0)
})

test_that("several chains: R-hat compares the chains and matches posterior::rhat_basic", {
  set.seed(8)
  n <- 2000
  ar <- function(shift = 0) as.numeric(stats::arima.sim(list(ar = 0.5), n)) + shift
  same <- c(ar(), ar(), ar())
  apart <- c(ar(), ar(), ar(3))
  chain <- rep(1:3, each = n)
  expect_lt(mcmc_rhat(same, chain), 1.01)
  # 每條鏈自己都平穩，切半的 R-hat 看不出來，跨鏈才看得出
  expect_lt(max(vapply(split(apart, chain), mcmc_split_rhat, numeric(1))), 1.01)
  expect_gt(mcmc_rhat(apart, chain), 1.5)
  expect_equal(mcmc_rhat(same, NULL), mcmc_split_rhat(same))
  expect_equal(mcmc_ess_chains(same, chain), sum(vapply(split(same, chain), mcmc_ess, numeric(1))))
  skip_if_not_installed("posterior")
  expect_equal(mcmc_rhat(same, chain), posterior::rhat_basic(matrix(same, n, 3), split = TRUE), tolerance = 1e-10)
  expect_equal(mcmc_rhat(apart, chain), posterior::rhat_basic(matrix(apart, n, 3), split = TRUE), tolerance = 1e-10)
})

test_that("cond_gibbs(chains = ) stacks the chains and is reproducible", {
  d <- sim_2pl(N = 120, J = 5)
  cm <- cond_model(model_2pl, d)
  set.seed(4)
  g <- cond_gibbs(cm, n_iter = 150, n_burn = 100, monitor = c("a", "b"), chains = 3)
  expect_s3_class(g, "jaba_cond_gibbs")
  expect_equal(nrow(g$draws), 450)
  expect_equal(g$chain, rep(1:3, each = 150))
  expect_equal(g$n_chains, 3)
  # 三條鏈用的亂數不同
  expect_gt(max(abs(g$draws[1:150, ] - g$draws[151:300, ])), 1e-3)
  s <- summary(g)
  expect_equal(attr(s, "n_chains"), 3)
  expect_true(all(is.finite(s$rhat)) && all(s$rhat < 1.3))
  expect_equal(s$rhat[1], mcmc_rhat(g$draws[, 1], g$chain))
  expect_output(print(g), "3 chains")
  set.seed(4)
  g2 <- cond_gibbs(cm, n_iter = 150, n_burn = 100, monitor = c("a", "b"), chains = 3)
  expect_identical(g$draws, g2$draws)
  # 一條鏈時結果與不給 chains 相同
  set.seed(4)
  one <- cond_gibbs(cm, n_iter = 150, n_burn = 100, monitor = c("a", "b"))
  expect_identical(one$draws, g$draws[1:150, , drop = FALSE])
  expect_null(one$chain)
  # 每條鏈自己的起始值
  inits <- list(cm$values, cm$values)
  inits[[2]]$b <- inits[[2]]$b + 1
  set.seed(5)
  g3 <- cond_gibbs(cm, n_iter = 50, n_burn = 50, monitor = "b", init = inits, chains = 2)
  expect_equal(nrow(g3$draws), 100)
  expect_error(cond_gibbs(cm, n_iter = 5, n_burn = 5, init = inits, chains = 3), "2 sets of starting values")
  expect_error(cond_gibbs(cm, n_iter = 5, n_burn = 5, chains = 0), "whole number")
  # theta 積掉的取樣器：eap 與 psd 把各鏈合起來
  set.seed(6)
  gc <- cond_gibbs(cm, n_iter = 100, n_burn = 100, collapse = TRUE, chains = 2)
  expect_equal(nrow(gc$draws), 200)
  expect_length(gc$eap, d$N)
  expect_true(all(gc$psd > 0))
})
