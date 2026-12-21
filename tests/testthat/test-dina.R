# 認知診斷：聯合離散區塊（一個人的屬性一起列舉）、確定性宣告代入、依類別切換的連結

test_that("DINA plans a joint discrete block and PG normal blocks", {
  cm <- cond_model(model_dina, sim_dina())
  up <- vapply(cond_plan(cm), `[[`, "", "update")
  expect_equal(up, c(pk = "beta", alpha = "discrete_joint", guess = "normal", one_minus_slip = "normal"))
  expect_length(cm$switches, 1)
})

test_that("deterministic declarations are inlined and slices reduce row by row", {
  d <- sim_dina(N = 5)
  cm <- cond_model(model_dina, d)
  v <- cm$values
  v$alpha[] <- rbinom(length(v$alpha), 1, 0.5)
  k <- which(vapply(cm$ir$decls, \(x) x$target == "y", logical(1)))
  m <- eval_decl(cm, k, cm$switches[[1]]$w, v)
  hand <- apply(v$alpha[d$person, ]^d$Q[d$item, ], 1, prod)
  expect_equal(m, hand)
})

test_that("a mixing weight that is not 0 or 1 is not rewritten, and bad data weights stop", {
  m_cont <- jaba.ir::jaba_model({
    w ~ beta(1, 1)
    a ~ normal(0, 1, dim = J)
    b ~ normal(0, 1, dim = J)
    y ~ bernoulli(p = w * plogis(a[item]) + (1 - w) * plogis(b[item]), observed = TRUE)
  })
  cm <- cond_model(m_cont, sim_2pl(N = 20, J = 3))
  expect_length(cm$switches, 0)
  expect_equal(cond_plan(cm)$a$update, "mh")
  d <- sim_2pl(N = 20, J = 3)
  d$h <- rep(0.5, length(d$y))
  m_data <- jaba.ir::jaba_model({
    a ~ normal(0, 1, dim = J)
    b ~ normal(0, 1, dim = J)
    y ~ bernoulli(p = h * plogis(a[item]) + (1 - h) * plogis(b[item]), observed = TRUE)
  })
  expect_error(cond_model(m_data, d), "not always 0 or 1")
})

test_that("DINA conditionals match the declarations (constant difference)", {
  set.seed(4)
  cm <- cond_model(model_dina, sim_dina(N = 30))
  expect_lt(max(cond_check_conditionals(cm)), tol_constant_spread)
})

test_that("DINA ECM (ML) equals GDINA with independent attributes", {
  skip_if_not_installed("GDINA")
  d <- sim_dina()
  cm <- cond_model(model_dina, d)
  fit <- cond_ecm(cm, prior = "ml", tol = 1e-10, init = dina_init(cm))
  gd <- GDINA::GDINA(matrix(d$y, d$n, d$n_item), d$Q, model = "DINA", att.dist = "independent", verbose = 0)
  expect_equal(tail(fit$objective, 1), GDINA::extract(gd, "logLik"), tolerance = 1e-5)
  par <- GDINA::extract(gd, "catprob.parm")
  expect_equal(stats::plogis(fit$values$guess), unname(sapply(par, `[`, 1)), tolerance = 2e-3)
  expect_equal(stats::plogis(fit$values$one_minus_slip), unname(sapply(par, \(x) x[length(x)])), tolerance = 2e-3)
  chk <- cond_check_ecm(fit)
  expect_lt(chk$monotone, 1e-8)
  expect_lt(chk$optim_gain, 1e-6)
})

test_that("DINA Gibbs recovers the guessing and slipping probabilities", {
  d <- sim_dina(N = 400)
  cm <- cond_model(model_dina, d)
  set.seed(5)
  fit <- cond_gibbs(cm, n_iter = 600, n_burn = 300, init = dina_init(cm), monitor = c("guess", "one_minus_slip"))
  dr <- fit$draws
  g <- colMeans(stats::plogis(dr[, grep("^guess", colnames(dr))]))
  s1 <- colMeans(stats::plogis(dr[, grep("^one_minus_slip", colnames(dr))]))
  expect_lt(max(abs(g - 0.2)), 0.12)
  expect_lt(max(abs(s1 - 0.85)), 0.12)
})

test_that("golden g347 (DINA): the ECM objective at the golden ML point equals the golden nll", {
  dir <- Sys.getenv("JABA_GOLDEN_DIR", "/Users/mini25/Documents/ClaudePlay/jaba.torch/checks/golden")
  skip_if_not(file.exists(file.path(dir, "cases", "g347.rds")), "golden g347 not found (set JABA_GOLDEN_DIR)")
  g <- readRDS(file.path(dir, "cases", "g347.rds"))
  r <- readRDS(file.path(dir, "ml_ref", "full", "g347.rds"))
  cm <- cond_model(g$args[[1]], g$args$data, strict = FALSE)
  plan <- cond_plan(cm)
  setup <- ecm_setup(cm, plan, "ml", NULL)
  v <- cm$values
  v$pk[] <- r$par[1:3]
  v$guess[] <- r$par[4:31]
  v$one_minus_slip[] <- r$par[32:59]
  expect_equal(ecm_objective(cm, setup, v)$value, -r$nll, tolerance = 1e-9)
})

test_that("G-DINA and higher-order DINA conditionals match the declarations (constant difference)", {
  set.seed(8)
  for (cm in list(cond_model(model_gdina, sim_gdina(N = 30)), cond_model(model_hodina, sim_hodina(N = 30)))) {
    expect_lt(max(cond_check_conditionals(cm)), tol_constant_spread)
  }
})

# 慢（各 1 到 3 分鐘），設 JABA_COND_LONG=true 才跑
test_that("G-DINA (logit) ECM equals GDINA logitGDINA", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  skip_if_not_installed("GDINA")
  d <- sim_gdina()
  cm <- cond_model(model_gdina, d)
  init <- cm$values
  init$b1[] <- 1
  init$b2[] <- 1
  fit <- cond_ecm(cm, prior = "ml", tol = 1e-10, init = init, max_iter = 300)
  gd <- GDINA::GDINA(matrix(d$y, d$n, d$n_item), d$Q, model = "logitGDINA", att.dist = "independent", verbose = 0)
  # GDINA 停在機率 1e-4 的範圍內；第 3 題的 ML 在無窮遠，牛頓線搜尋沿聯合方向走下去，似然更高
  expect_true(fit$converged)
  expect_gt(tail(fit$objective, 1), GDINA::extract(gd, "logLik"))
  expect_setequal(fit$toward_boundary, c("b0[3]", "b1[3]", "b2[3]", "b12[3]"))
  expect_lt(cond_check_ecm(fit)$optim_gain, 1e-6)
})

test_that("Geweke: the joint discrete block with switched-link PG blocks reproduces the prior", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1), c(1, 0), c(0, 1), c(1, 1))
  d <- list(y = rep(0L, 24), person = rep(1:4, 6), item = rep(1:6, each = 4), Q = Q, n = 4, n_item = 6, K = 2)
  m <- jaba.ir::jaba_model({
    pk ~ beta(2, 2, dim = K)
    alpha ~ enumerate(bernoulli(p = pk, dim = c(n, K)))
    guess ~ normal(-1, 1, dim = n_item)
    one_minus_slip ~ normal(1, 1, dim = n_item)
    mastery <- prod(alpha[person, ]^Q[item, ])
    y ~ bernoulli(p = mastery * plogis(one_minus_slip[item]) + (1 - mastery) * plogis(guess[item]), observed = TRUE)
  })
  cm <- cond_model(m, d)
  set.seed(1)
  res <- cond_geweke(cm, n_iter = 20000, n_forward = 20000)
  expect_lt(max(abs(res$z)), z_max)
})

test_that("higher-order DINA ECM (enumerate + quadrature) equals GDINA higher-order run to convergence", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  skip_if_not_installed("GDINA")
  d <- sim_hodina()
  cm <- cond_model(model_hodina, d)
  init <- dina_init(cm)
  init$lam[] <- 1
  fit <- cond_ecm(cm, prior = "ml", tol = 1e-9, init = init, n_nodes = 41)
  gd <- GDINA::GDINA(matrix(d$y, d$n, d$n_item), d$Q, model = "DINA", att.dist = "higher.order",
    higher.order = list(model = "2PL", nquad = 41), control = list(conv.crit = 1e-9, maxitr = 20000), verbose = 0)
  expect_equal(tail(fit$objective, 1), GDINA::extract(gd, "logLik"), tolerance = 1e-6)
  sp <- GDINA::extract(gd, "struc.parm")
  expect_equal(fit$values$lam, sp[, 1], tolerance = 1e-3)
  expect_equal(-fit$values$bk, sp[, 2], tolerance = 1e-3)
  chk <- cond_check_ecm(fit)
  expect_lt(chk$optim_gain, 1e-6)
})

test_that("golden g347: ML flags guess[2] drifting to the boundary, MAP converges fast", {
  dir <- Sys.getenv("JABA_GOLDEN_DIR", "/Users/mini25/Documents/ClaudePlay/jaba.torch/checks/golden")
  skip_if_not(file.exists(file.path(dir, "cases", "g347.rds")), "golden g347 not found (set JABA_GOLDEN_DIR)")
  g <- readRDS(file.path(dir, "cases", "g347.rds"))
  cm <- cond_model(g$args[[1]], g$args$data, strict = FALSE)
  fit <- cond_ecm(cm, prior = "ml", tol = 1e-10, init = dina_init(cm), max_iter = 150, newton = FALSE)
  expect_false(fit$converged)
  expect_equal(fit$drifting, "guess[2]")
  # 牛頓線搜尋沿漂移方向走到似然的上確界附近，收斂
  nt <- cond_ecm(cm, prior = "ml", tol = 1e-10, init = dina_init(cm))
  expect_true(nt$converged)
  expect_equal(nt$toward_boundary, "guess[2]")
  expect_lt(nt$values$guess[2], -20)
  expect_gt(tail(nt$objective, 1), tail(fit$objective, 1))
  map <- cond_ecm(cm, prior = "map", tol = 1e-10, init = dina_init(cm))
  expect_true(map$converged)
  expect_lt(map$iterations, 100)
  expect_length(map$drifting, 0)
})

test_that("golden g347: bounded ML jumps guess[2] to its bound and converges", {
  dir <- Sys.getenv("JABA_GOLDEN_DIR", "/Users/mini25/Documents/ClaudePlay/jaba.torch/checks/golden")
  skip_if_not(file.exists(file.path(dir, "cases", "g347.rds")), "golden g347 not found (set JABA_GOLDEN_DIR)")
  g <- readRDS(file.path(dir, "cases", "g347.rds"))
  cm <- cond_model(g$args[[1]], g$args$data, strict = FALSE)
  B <- c(-9.21, 9.21)
  fit <- cond_ecm(cm, prior = "ml", tol = 1e-10, init = dina_init(cm), bounds = list(guess = B, one_minus_slip = B))
  expect_true(fit$converged)
  expect_lt(fit$iterations, 500)
  expect_equal(fit$at_bounds, "guess[2]")
  expect_gt(tail(fit$objective, 1), -3897.755)
  chk <- cond_check_ecm(fit)
  expect_lt(chk$optim_gain, 1e-6)
})

test_that("bounds are checked", {
  cm <- cond_model(model_dina, sim_dina(N = 20))
  expect_error(cond_ecm(cm, bounds = list(nope = c(-1, 1))), "not an estimated variable")
  expect_error(cond_ecm(cm, bounds = list(pk = c(0.1, 0.9))), "normal and MH blocks")
  expect_error(cond_ecm(cm, bounds = list(guess = c(1, -1))), "c\\(lower, upper\\)")
  expect_error(cond_ecm(cm, bounds = list(guess = c(0.5, 1))), "strictly inside")
})
