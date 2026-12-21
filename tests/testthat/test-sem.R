# 成長曲線（multi_normal 的平均要估）與 SEM（潛在迴歸）

test_that("growth curve and latent regression models plan exact blocks", {
  up <- \(m, d) vapply(cond_plan(cond_model(m, d)), `[[`, "", "update")
  expect_equal(up(model_growth, sim_growth()),
    c(mu = "normal", Phi = "invwishart", psi = "invgamma", b = "mvnormal"))
  expect_equal(up(model_sem, sim_sem()), c(lam = "normal", nu = "normal", psi = "invgamma", beta = "normal",
    v1 = "invgamma", v2 = "invgamma", eta1 = "normal", eta2 = "normal"))
  plan <- cond_plan(cond_model(model_growth, sim_growth()))
  expect_length(plan$mu$mvn_children, 1)
})

test_that("a parameter in a multi_normal covariance, or a truncated mean prior, stops with a message", {
  m <- jaba.ir::jaba_model({
    mu ~ normal(0, 10, dim = 2, lower = 0)
    b ~ multi_normal(mu, cov = I2, dim = N)
    y ~ normal(b[person, 1] + b[person, 2] * time[occ], 1, observed = TRUE)
  })
  expect_error(cond_plan(cond_model(m, sim_growth(N = 20))), "untruncated normal")
})

test_that("growth and SEM conditionals match the declarations (constant difference)", {
  set.seed(7)
  expect_lt(max(cond_check_conditionals(cond_model(model_growth, sim_growth()))), tol_constant_spread)
  expect_lt(max(cond_check_conditionals(cond_model(model_sem, sim_sem()))), tol_constant_spread)
})

test_that("ECM fits the linear growth model to lavaan's ML (adaptive quadrature)", {
  skip_if_not_installed("lavaan")
  d <- sim_growth()
  fit <- cond_ecm(cond_model(model_growth_q, d), prior = "ml", tol = 1e-9, n_nodes = 5)
  chk <- cond_check_ecm(fit)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-3)
  expect_lt(chk$optim_gain, 1e-6)
  Y <- as.data.frame(matrix(d$y, d$N, d$T, dimnames = list(NULL, paste0("y", 1:4))))
  fl <- lavaan::growth(paste("i =~ 1*y1 + 1*y2 + 1*y3 + 1*y4", "s =~ 0*y1 + 1*y2 + 2*y3 + 3*y4",
    "y1 ~~ r*y1", "y2 ~~ r*y2", "y3 ~~ r*y3", "y4 ~~ r*y4", sep = "\n"), data = Y)
  pe <- lavaan::parameterEstimates(fl)
  est <- \(l, o, r) pe$est[pe$lhs == l & pe$op == o & pe$rhs == r]
  expect_equal(utils::tail(fit$objective, 1), as.numeric(lavaan::logLik(fl)), tolerance = 1e-6)
  expect_equal(fit$values$mu, c(est("i", "~1", ""), est("s", "~1", "")), tolerance = 1e-4)
  expect_equal(as.vector(fit$values$Phi)[c(1, 2, 4)], c(est("i", "~~", "i"), est("i", "~~", "s"), est("s", "~~", "s")),
    tolerance = 1e-4)
  expect_equal(fit$values$psi, est("y1", "~~", "y1"), tolerance = 1e-4)
})

test_that("Gibbs recovers the growth means and the SEM path near lavaan's ML", {
  skip_if_not_installed("lavaan")
  set.seed(11)
  g <- cond_gibbs(cond_model(model_growth, sim_growth()), n_iter = 600, n_burn = 200, monitor = "mu")
  expect_lt(max(abs(colMeans(g$draws) - c(2.009, 0.515))), 0.05)
  d <- sim_sem()
  set.seed(12)
  g <- cond_gibbs(cond_model(model_sem, d), n_iter = 800, n_burn = 300, monitor = c("beta", "v1", "v2"))
  Y <- as.data.frame(matrix(d$y, d$N, d$J, dimnames = list(NULL, paste0("y", 1:6))))
  fl <- lavaan::sem("f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6\n f2 ~ f1", data = Y, meanstructure = TRUE)
  pe <- lavaan::parameterEstimates(fl)
  beta_ml <- pe$est[pe$lhs == "f2" & pe$op == "~"]
  expect_lt(abs(mean(g$draws[, "beta"]) - beta_ml), 0.08)
})

# 慢，設 JABA_COND_LONG=true 才跑。
# 先驗用單位尺度：集中參數化在模糊先驗（例如 mu ~ normal(0, 10)）與 N = 4 下混合很慢，
# 鏈在 4 萬次內走不到先驗的尾巴，Geweke 會誤報（直接重複抽 mu 的條件分配是對的）。
# 二次動差的 z 檢定要四階動差存在：逆 Wishart 要 df > p + 7，逆 Gamma 要 shape > 4
test_that("Geweke: growth curve (joint mean block) and SEM samplers reproduce the prior", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  growth <- jaba.ir::jaba_model({
    mu ~ normal(0, 1, dim = 2)
    Phi ~ inv_wishart(nu = 12, Sigma = I2)
    psi ~ inv_gamma(5, 1)
    b ~ multi_normal(mu, cov = Phi, dim = N)
    y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi), observed = TRUE)
  })
  sem <- jaba.ir::jaba_model({
    lam ~ normal(1, 0.5, dim = J)
    nu ~ normal(0, 1, dim = J)
    psi ~ inv_gamma(5, 1, dim = J)
    beta ~ normal(0, 1)
    v1 ~ inv_gamma(5, 4)
    v2 ~ inv_gamma(5, 4)
    eta1 ~ normal(0, sqrt(v1), dim = N)
    eta2 ~ normal(beta * eta1, sqrt(v2), dim = N)
    y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) *
      (f1[item] * eta1[person] + (1 - f1[item]) * eta2[person]), sqrt(psi[item]), observed = TRUE)
  })
  # sim_*() 會重設種子，所以先建模型再設種子
  cms <- list(cond_model(growth, sim_growth(N = 4, Tn = 3)), cond_model(sem, sim_sem(N = 4)))
  set.seed(13)
  for (cm in cms) {
    res <- cond_geweke(cm, n_iter = 20000, n_forward = 20000)
    expect_lt(max(abs(res$z)), z_max)
  }
})

test_that("ECM integrates eta1 and eta2 jointly and matches lavaan's ML SEM", {
  skip_if_not_installed("lavaan")
  d <- sim_sem()
  fit <- cond_ecm(cond_model(model_sem_q, d), prior = "ml", tol = 1e-9, n_nodes = 5)
  chk <- cond_check_ecm(fit)
  expect_true(fit$setup$joint)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-3)
  expect_lt(chk$optim_gain, 1e-6)
  expect_equal(dim(fit$eap), c(300L, 2L))
  Y <- as.data.frame(matrix(d$y, d$N, d$J, dimnames = list(NULL, paste0("y", 1:6))))
  fl <- lavaan::sem("f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6\n f2 ~ f1", data = Y, meanstructure = TRUE)
  pe <- lavaan::parameterEstimates(fl)
  est <- \(l, o, r) pe$est[pe$lhs == l & pe$op == o & pe$rhs == r]
  expect_equal(utils::tail(fit$objective, 1), as.numeric(lavaan::logLik(fl)), tolerance = 1e-6)
  expect_equal(fit$values$beta, est("f2", "~", "f1"), tolerance = 1e-3)
  expect_equal(c(fit$values$v1, fit$values$v2), c(est("f1", "~~", "f1"), est("f2", "~~", "f2")), tolerance = 1e-3)
  expect_equal(fit$values$lam[c(2, 3, 5, 6)], pe$est[pe$op == "=~"][c(2, 3, 5, 6)], tolerance = 1e-3)
  expect_equal(fit$values$psi, sapply(paste0("y", 1:6), \(v) est(v, "~~", v)), tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("ECM estimates the sd of a one-dimensional quadrature variable (Rasch, glmer with 21 AGQ nodes)", {
  skip_if_not_installed("lme4")
  set.seed(3)
  N <- 300
  J <- 8
  th <- stats::rnorm(N, 0, 1.3)
  b <- seq(-1.5, 1.5, length.out = J)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  d <- list(y = stats::rbinom(N * J, 1, stats::plogis(th[person] - b[item])), person = person, item = item, N = N, J = J)
  m <- jaba.ir::jaba_model({
    b ~ normal(0, 3, dim = J)
    sigma ~ gamma(2, 1)
    theta ~ normal(0, sigma, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, d), prior = "ml", tol = 1e-10)
  chk <- cond_check_ecm(fit)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$optim_gain, 1e-6)
  g <- suppressWarnings(lme4::glmer(y ~ 0 + item + (1 | person), family = stats::binomial, nAGQ = 21,
    data = data.frame(y = d$y, item = factor(item), person = factor(person))))
  expect_equal(utils::tail(fit$objective, 1), as.numeric(stats::logLik(g)), tolerance = 1e-5)
  expect_equal(fit$values$b, -unname(lme4::fixef(g)), tolerance = 5e-3)
  expect_equal(fit$values$sigma, sqrt(unname(unlist(lme4::VarCorr(g)))), tolerance = 5e-3)
})

test_that("joint quadrature stops when the integrated variables do not share persons", {
  m <- jaba.ir::jaba_model({
    eta1 ~ normal(0, 1, dim = N) |> quadrature()
    eta2 ~ normal(0, 1, dim = M) |> quadrature()
    y ~ normal(eta1[person] + eta2[person], 1, observed = TRUE)
  })
  d <- list(y = rnorm(6), person = rep(1:3, 2), N = 3, M = 4)
  expect_error(cond_ecm(cond_model(m, d)), "same number of units")
})
