# 多變量常態區塊與共變數矩陣的共軛區塊

# bernoulli 模型要 0／1 的資料（cond_model() 會檢查觀測資料的定義域）
sim_cfa_bin <- function(...) {
  d <- sim_cfa(...)
  d$y <- as.numeric(d$y > 0)
  d
}

test_that("CFA, Wishart and cross-loading models plan mvnormal and (inverse) Wishart blocks", {
  up <- \(m, d) vapply(cond_plan(cond_model(m, d)), `[[`, "", "update")
  expect_equal(up(model_cfa, sim_cfa()),
    c(lam = "normal", nu = "normal", psi = "invgamma", Phi = "invwishart", eta = "mvnormal"))
  expect_equal(up(model_wish, sim_cfa_bin(N = 40)), c(b = "normal", P = "wishart", theta = "mvnormal"))
  # 交叉負荷：一列讀同一個人的兩個維度
  m <- jaba.ir::jaba_model({
    a1 ~ normal(1, 0.5, dim = J)
    a2 ~ normal(0, 0.5, dim = J)
    theta ~ multi_normal(zero, cov = I2, dim = N)
    y ~ bernoulli(logit = a1[item] * theta[person, 1] + a2[item] * theta[person, 2], observed = TRUE)
  })
  expect_equal(up(m, sim_cfa_bin(N = 40)), c(a1 = "normal", a2 = "normal", theta = "mvnormal"))
})

test_that("a multi_normal variable read non-linearly becomes a per-unit MH block", {
  # 0.2.0 起不報錯（多維 GRM 需要）：非共軛的 multi_normal 在 Gibbs 裡逐單位做 MH
  m <- jaba.ir::jaba_model({
    theta ~ multi_normal(zero, cov = I2, dim = N)
    y ~ bernoulli(logit = theta[person, 1] * theta[person, 2], observed = TRUE)
  })
  plan <- cond_plan(cond_model(m, sim_cfa_bin(N = 20)))
  expect_equal(plan$theta$update, "mvnormal")
  expect_false(plan$theta$conjugate)
})

test_that("mvnormal and (inverse) Wishart conditionals match the declarations (constant difference)", {
  set.seed(3)
  d <- sim_cfa()
  cm <- cond_model(model_cfa, d)
  v <- jitter_values(cm, cm$values)
  v$Phi[] <- d$R
  expect_lt(max(cond_check_conditionals(cm, values = v)), tol_constant_spread)
  cm <- cond_model(model_wish, sim_cfa_bin(N = 60))
  expect_lt(max(cond_check_conditionals(cm)), tol_constant_spread)
})

test_that("Gibbs CFA recovers the identified loadings and the factor correlation", {
  d <- sim_cfa()
  cm <- cond_model(model_cfa, d)
  set.seed(5)
  g <- cond_gibbs(cm, n_iter = 400, n_burn = 200, monitor = c("lam", "Phi"))
  draws <- g$draws
  phi11 <- draws[, "Phi[1]"]
  phi22 <- draws[, "Phi[4]"]
  std <- cbind(draws[, sprintf("lam[%d]", 1:3)] * sqrt(phi11), draws[, sprintf("lam[%d]", 4:6)] * sqrt(phi22))
  expect_lt(max(abs(colMeans(std) - d$lam_true)), 0.15)
  expect_lt(abs(mean(draws[, "Phi[2]"] / sqrt(phi11 * phi22)) - 0.5), 0.1)
})

test_that("ECM integrates a two-dimensional theta on the product grid (ML)", {
  d <- sim_cfa(N = 300)
  d$y <- as.numeric(d$y > 0)
  fit <- cond_ecm(cond_model(model_mirt_q, d), prior = "ml", tol = 1e-9)
  chk <- cond_check_ecm(fit)
  expect_true(fit$converged)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-3)
  expect_lt(chk$optim_gain, 1e-6)
  expect_equal(dim(fit$eap), c(300L, 2L))
})

test_that("adaptive-quadrature ECM matches lavaan's ML CFA (marginal log-likelihood and estimates)", {
  skip_if_not_installed("lavaan")
  d <- sim_cfa(N = 300)
  d$mk <- c(1, 0, 0, 1, 0, 0)
  fit <- cond_ecm(cond_model(model_cfa_q, d), prior = "ml", tol = 1e-9, n_nodes = 5)
  expect_true(fit$adaptive)
  chk <- cond_check_ecm(fit)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-3)
  expect_lt(chk$optim_gain, 1e-6)
  Y <- matrix(d$y, d$N, d$J, dimnames = list(NULL, paste0("y", 1:6)))
  fl <- lavaan::cfa("f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6", data = as.data.frame(Y), meanstructure = TRUE)
  pe <- lavaan::parameterEstimates(fl)
  expect_equal(utils::tail(fit$objective, 1), as.numeric(lavaan::logLik(fl)), tolerance = 1e-4)
  expect_equal(fit$values$lam[c(2, 3, 5, 6)], pe$est[pe$op == "=~"][c(2, 3, 5, 6)], tolerance = 1e-3)
  expect_equal(fit$values$psi, pe$est[pe$op == "~~" & pe$lhs == pe$rhs & grepl("^y", pe$lhs)], tolerance = 1e-3)
  phi <- matrix(fit$values$Phi, 2)
  expect_equal(c(phi[1, 1], phi[2, 2], phi[1, 2]),
    pe$est[pe$op == "~~" & pe$lhs %in% c("f1", "f2")], tolerance = 1e-3)
})

test_that("ECM estimates the factor covariance of a two-dimensional logit model (MAP, adaptive)", {
  m <- jaba.ir::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    Phi ~ inv_wishart(nu = 4, Sigma = I2)
    theta ~ multi_normal(zero, cov = Phi, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person, fac[item]] - b[item], observed = TRUE)
  })
  d <- sim_cfa(N = 200)
  d$y <- as.numeric(d$y > 0)
  fit <- cond_ecm(cond_model(m, d), tol = 1e-9)
  chk <- cond_check_ecm(fit)
  expect_true(fit$adaptive)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-3)
  expect_lt(chk$optim_gain, 1e-6)
  expect_true(all(eigen(matrix(fit$values$Phi, 2))$values > 0))
})

test_that("ECM finds the joint posterior mode of a CFA (MAP, no quadrature) monotonically", {
  fit <- cond_ecm(cond_model(model_cfa, sim_cfa(N = 100)), prior = "map", tol = 1e-8, max_iter = 300)
  expect_gt(min(diff(fit$objective)), -1e-8)
  expect_true(all(eigen(matrix(fit$values$Phi, 2))$values > 0))
})

# 慢，設 JABA_COND_LONG=true 才跑
test_that("Geweke: mvnormal, inverse Wishart and Wishart samplers reproduce the prior", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  # 二次動差的 z 檢定要四階動差存在：逆 Wishart 要 df > p + 7，逆 Gamma 要 shape > 4。
  # Wishart 精確度的反矩陣是逆 Wishart，也一樣
  cfa <- jaba.ir::jaba_model({
    lam ~ normal(1, 1, dim = J)
    nu ~ normal(0, 1, dim = J)
    psi ~ inv_gamma(5, 1, dim = J)
    Phi ~ inv_wishart(nu = 12, Sigma = I2)
    eta ~ multi_normal(zero, cov = Phi, dim = N)
    y ~ normal(nu[item] + lam[item] * eta[person, fac[item]], sqrt(psi[item]), observed = TRUE)
  })
  wish <- jaba.ir::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    P ~ wishart(nu = 12, Sigma = I2)
    theta ~ multi_normal(zero, prec = P, dim = N)
    y ~ bernoulli(logit = theta[person, fac[item]] - b[item], observed = TRUE)
  })
  # sim_cfa() 會重設種子，所以先建模型再設種子
  cms <- list(cond_model(cfa, sim_cfa(N = 4, J = 4)), cond_model(wish, sim_cfa_bin(N = 4, J = 4)))
  set.seed(10)
  for (cm in cms) {
    res <- cond_geweke(cm, n_iter = 20000, n_forward = 20000)
    expect_lt(max(abs(res$z)), z_max)
  }
})
