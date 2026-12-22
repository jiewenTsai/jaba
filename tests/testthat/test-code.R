# cond_code()：產生的程式要能執行，而且和套件走同樣的步驟

run_code <- function(code) eval(parse(text = code))

test_that("the written Gibbs sampler draws the same values as cond_gibbs() with the same seed", {
  d <- sim_2pl(N = 60, J = 5)
  models <- list(model_2pl, model_rt, model_prec, model_prec_q)
  if (has_inv_gamma) models <- c(models, list(model_var, model_var_q))
  for (model in models) {
    cm <- cond_model(model, d)
    code <- cond_code(cm)
    expect_s3_class(code, "jaba_cond_code")
    f <- run_code(code)
    set.seed(7)
    a <- cond_gibbs(cm, n_iter = 150, n_burn = 250, rng = "r", moves = FALSE)
    set.seed(7)
    b <- f(d, n_iter = 150, n_burn = 250)
    expect_identical(colnames(b$draws), colnames(a$draws))
    expect_equal(b$draws, a$draws, tolerance = 1e-10)
  }
})

test_that("the written code stands alone: no model object, start values and a file", {
  d <- sim_2pl(N = 40, J = 4)
  cm <- cond_model(model_2pl, d)
  path <- tempfile(fileext = ".R")
  code <- cond_code(cm, file = path, name = "my_sampler")
  expect_identical(readLines(path), unclass(code))
  expect_output(print(code), "my_sampler <- function")
  # 式子已經代入模型
  expect_true(any(grepl("cond_draw_pg(1, a[item] * (theta[person] - b[item]))", code, fixed = TRUE)))
  expect_true(any(grepl("cond_draw_tnorm(num / prec, 1 / sqrt(prec), 0, Inf)", code, fixed = TRUE)))
  env <- new.env(parent = globalenv())
  sys.source(path, envir = env)
  expect_identical(setdiff(ls(env), "my_sampler"), character())
  set.seed(1)
  out <- env$my_sampler(d, n_iter = 20, n_burn = 5, init = list(b = rep(0.3, 4)))
  expect_equal(dim(out$draws), c(20L, 48L))
  expect_true(all(out$draws[, 1:4] > 0))
  expect_named(out$values, c("a", "b", "theta"))
})

test_that("the written Metropolis blocks take the same steps as cond_gibbs(mh = \"rw\")", {
  dp <- sim_poly(N = 80, J = 4, K = 4)
  cases <- list(list(model_probit_ln, sim_2pl(N = 60, J = 5)), list(model_pcm, sim_poly(N = 80, J = 4, K = 3)),
    list(model_gpcm, dp), list(model_tppcm, dp), list(model_grm, dp))
  for (case in cases) {
    cm <- cond_model(case[[1]], case[[2]])
    f <- run_code(cond_code(cm))
    set.seed(11)
    a <- cond_gibbs(cm, n_iter = 100, n_burn = 250, rng = "r", mh = "rw", moves = FALSE)
    set.seed(11)
    b <- expect_no_warning(f(case[[2]], n_iter = 100, n_burn = 250))
    expect_equal(b$draws, a$draws, tolerance = 1e-10)
    expect_equal(b$accept, a$accept[names(b$accept)], tolerance = 1e-12)
  }
})

test_that("blocks that cannot be written yet are named", {
  expect_error(cond_code(cond_model(model_nrm, sim_poly(N = 60, J = 3, K = 3))), "the mh block `sl` has fixed elements")
  expect_error(cond_code(cond_model(model_lca, sim_lca())), "the dirichlet block `w`")
  expect_error(cond_code(cond_model(model_rt, sim_2pl(N = 30, J = 3)), "ecm"), "quadrature")
})

test_that("the written ECM takes the same iterations as cond_ecm() and reaches the same mode", {
  d <- sim_2pl(N = 150, J = 5)
  models <- list(model_2pl, model_prec_q)
  if (has_inv_gamma) models <- c(models, list(model_var_q))
  for (model in models) {
    cm <- cond_model(model, d)
    f <- run_code(cond_code(cm, "ecm"))
    # 前 24 輪和沒有加速的 cond_ecm() 相同（第 25 輪起 cond_ecm() 會試著跳躍）
    g <- f(d, max_iter = 24, tol = 0)
    e <- cond_ecm(cm, prior = "map", accelerate = FALSE, newton = FALSE, collapse = FALSE, max_iter = 24, tol = 0)
    expect_equal(g$objective, e$objective, tolerance = 1e-10)
    expect_equal(g$values, e$values[names(g$values)], tolerance = 1e-9)
    expect_equal(g$weights, e$weights, tolerance = 1e-9, ignore_attr = TRUE)
    expect_gt(min(diff(g$objective)), -1e-8)
    # 收斂到同一個眾數
    full <- f(d, max_iter = 5000, tol = 1e-10)
    ref <- cond_ecm(cm, prior = "map", tol = 1e-10)
    expect_equal(utils::tail(full$objective, 1), utils::tail(ref$objective, 1), tolerance = 1e-7)
    expect_equal(full$values, ref$values[names(full$values)], tolerance = 1e-3)
    expect_length(full$eap, d$N)
  }
})

test_that("cond_draw_tnorm() respects its bounds and is the sampler of the truncated steps", {
  set.seed(3)
  x <- cond_draw_tnorm(rep(-2, 500), 1, 0, Inf)
  expect_true(all(x > 0))
  y <- cond_draw_tnorm(rep(0, 500), 2, -1, 0.5)
  expect_true(all(y > -1 & y < 0.5))
  set.seed(5)
  a <- cond_draw_tnorm(c(0.3, -1), c(1, 2), c(0, -Inf), c(Inf, 0))
  set.seed(5)
  b <- .draw_tgauss(1 / c(1, 2)^2, c(0.3, -1) / c(1, 2)^2, c(0, -Inf), c(Inf, 0))
  expect_equal(a, as.vector(b), tolerance = 1e-12)
})

test_that("cond_messages() lists the nodes and edges the code is written from", {
  d <- sim_2pl(N = 40, J = 4)
  g <- cond_messages(cond_model(model_prec, d))
  expect_s3_class(g, "jaba_cond_messages")
  expect_identical(g$nodes$node, c("b", "phi", "beta", "tau", "theta"))
  e <- g$edges
  expect_identical(e$kind[e$to == "theta" & !grepl("^prior", e$from)], c("normal", "normal"))
  expect_identical(e$c1[e$to == "theta" & grepl("^log_t", e$from)], "-0.3")
  expect_identical(e$kind[e$to == "tau" & grepl("^log_t", e$from)], "gamma")
  expect_identical(e$group[e$to == "b" & grepl("^y", e$from)], "item")
  expect_output(print(g), "edges")
  # 產生的程式每一段標上對應的邊
  code <- cond_code(cond_model(model_prec, d))
  expect_true(any(grepl("# message log_t -> theta (gauss rows)", code, fixed = TRUE)))
  pcm <- cond_messages(cond_model(model_pcm, sim_poly(N = 40, J = 3, K = 3)))
  expect_true(all(pcm$edges$kind[!grepl("^prior", pcm$edges$from)] == "density"))
})

# ---- 改圖物件 ----

model_rt_05 <- jaba.ir::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  beta ~ normal(0, 1, dim = J)
  theta ~ normal(0, 1, dim = N)
  tau ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - tau[person] + 0.5 * theta[person], 0.6, observed = TRUE)
})

test_that("changing every edge of a declaration gives the program of the changed model", {
  d <- sim_2pl(N = 60, J = 5)
  g <- cond_messages(cond_model(model_rt, d))
  expect_identical(g$edges$c1[g$edges$to == "theta" & grepl("^log_t", g$edges$from)], "0.3")
  # 反應時間對能力的斜率從 0.3 改成 0.5：log_t 送出的三條邊都要改
  g <- set_message(g, "log_t", "theta", c1 = 0.5)
  g <- set_message(g, "log_t", "beta", c0 = "-tau[person] + 0.5 * theta[person]")
  g <- set_message(g, "log_t", "tau", c0 = quote(beta[item] + 0.5 * theta[person]))
  expect_identical(sum(g$edges$changed == "yes"), 3L)
  expect_output(print(g), "changed")
  f <- run_code(cond_code(g))
  ref <- run_code(cond_code(cond_model(model_rt_05, d)))
  set.seed(4)
  a <- f(d, n_iter = 100, n_burn = 50)
  set.seed(4)
  b <- ref(d, n_iter = 100, n_burn = 50)
  expect_equal(a$draws, b$draws, tolerance = 1e-10)
  expect_error(set_message(g, "log_t", "theta", scale1 = 1), "c1, c0, group, scale")
  expect_error(set_message(g, "nothing", "theta", c1 = 1), "no edge")
})

test_that("a changed message goes into the ECM program too", {
  d <- sim_2pl(N = 120, J = 5)
  g <- cond_messages(cond_model(model_prec_q, d))
  g <- set_message(g, "log_t", "beta", c0 = "-(0.5 * theta[person])")
  g <- set_message(g, "log_t", "tau", eta = "beta[item] - 0.5 * theta[person]")
  code <- cond_code(g, "ecm")
  expect_true(any(grepl("c0 <- -(0.5 * nodes[q])", code, fixed = TRUE)))
  expect_true(any(grepl("resid <- rep_len(log_t - (beta[item] - 0.5 * nodes[q])", code, fixed = TRUE)))
  out <- run_code(code)(d, max_iter = 20)
  expect_gt(min(diff(out$objective[-1])), -1e-6)
})

test_that("change_node() replaces a node's update and add_node() adds a node", {
  d <- sim_2pl(N = 50, J = 4)
  cm <- cond_model(model_2pl, d)
  g <- cond_messages(cm)
  # 自己寫的步驟和內建的一樣時，抽到的值一樣
  own <- c("prec <- rep_len(1 / 1.5^2, 4)", "num <- rep_len(0, 4)", "c1 <- -a[item]", "c0 <- a[item] * theta[person]",
    "prec <- prec + sum_by(omega_y * c1^2, item, 4)", "num <- num + sum_by(c1 * ((y - 1 / 2) - omega_y * c0), item, 4)",
    "b[] <- num / prec + rnorm(4) / sqrt(prec)")
  g1 <- change_node(g, "b", gibbs = own)
  expect_identical(g1$nodes$own_step[g1$nodes$node == "b"], "gibbs")
  code <- cond_code(g1)
  expect_true(any(grepl("# b: your own step (change_node())", code, fixed = TRUE)))
  set.seed(9)
  a <- run_code(code)(d, n_iter = 60, n_burn = 20)
  set.seed(9)
  b <- run_code(cond_code(cm))(d, n_iter = 60, n_burn = 20)
  expect_equal(a$draws, b$draws, tolerance = 1e-10)
  # 加一個模型裡沒有的節點：b 的平均，讀 b
  g2 <- add_node(g, "mu_b", start = 0, gibbs = "mu_b <- rnorm(1, mean(b), 1 / sqrt(4))", ecm = "mu_b <- mean(b)")
  expect_identical(utils::tail(g2$nodes$node, 1), "mu_b")
  set.seed(9)
  out <- run_code(cond_code(g2))(d, n_iter = 60, n_burn = 20)
  expect_identical(colnames(out$draws)[ncol(out$draws)], "mu_b")
  expect_true(all(is.finite(out$draws[, "mu_b"])))
  fit <- run_code(cond_code(g2, "ecm"))(d, max_iter = 30)
  expect_equal(fit$values$mu_b, mean(fit$values$b))
  # 內建寫不出來的節點，自己寫就能產生
  lca <- cond_messages(cond_model(model_lca, sim_lca()))
  expect_error(cond_code(lca), "cannot write this model yet")
  expect_error(change_node(g, "nope", gibbs = "x <- 1"), "no node")
  expect_error(change_node(g, "b", gibbs = "b <- ("), "does not parse")
  expect_error(add_node(g, "theta", start = 0, gibbs = "theta <- 0"), "already used")
})

# ---- 規則 ----

test_that("the built-in rules give the built-in programs", {
  d <- sim_2pl(N = 60, J = 5)
  for (model in list(model_2pl, model_prec)) {
    g <- cond_messages(cond_model(model, d))
    expect_identical(cond_code(cond_rules(g, "gibbs")), cond_code(g, "gibbs"))
  }
  g <- cond_messages(cond_model(model_2pl, d))
  r <- cond_rules(g, "ecm")
  expect_identical(r$nodes$act[r$nodes$node == "theta"], "sum out")
  expect_identical(cond_code(r), cond_code(g, "ecm"))
  expect_output(print(r), "sum out")
  expect_error(set_rule(r, "b", "draw"), "cannot be changed yet")
  expect_error(cond_rules(cond_model(model_rt, d), "ecm"), "quadrature")
})

model_probit_rasch <- jaba.ir::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(probit = theta[person] - b[item], observed = TRUE)
})

test_that("the \"em\" rules (augmentation at its mean, every node at its mode) find the joint mode cond_ecm() finds", {
  d <- sim_2pl(N = 60, J = 5)
  models <- list(model_rt, model_prec, model_probit_rasch)
  if (has_inv_gamma) models <- c(models, list(model_var))
  for (model in models) {
    cm <- cond_model(model, d)
    r <- cond_rules(cm, "em")
    expect_true(all(r$nodes$act %in% c("mode", "mean")))
    code <- cond_code(r)
    expect_false(any(grepl("rnorm|rgamma|cond_draw_pg\\(|cond_draw_tnorm\\(", code[-(1:8)])))
    out <- run_code(code)(d, n_iter = 1, n_burn = 3000)
    ref <- cond_ecm(cm, prior = "map", tol = 1e-12, max_iter = 5000)
    expect_equal(out$values, ref$values[names(out$values)], tolerance = 1e-6)
  }
})

test_that("set_rule() changes what one node does", {
  d <- sim_2pl(N = 60, J = 5)
  cm <- cond_model(model_rt, d)
  r <- set_rule(cond_rules(cm, "gibbs"), "b", "mode")
  expect_identical(r$nodes$act[r$nodes$node == "b"], "mode")
  code <- cond_code(r)
  expect_true(any(grepl("b[] <- num / prec", code, fixed = TRUE) & !grepl("rnorm", code)))
  expect_true(any(grepl("beta[] <- num / prec + rnorm(5) / sqrt(prec)", code, fixed = TRUE)))
  set.seed(2)
  out <- run_code(code)(d, n_iter = 50, n_burn = 50)
  expect_true(all(is.finite(out$draws)))
  # 全部改成眾數、擴充變數取平均，就是 "em" 的規則
  for (v in c("b", "beta", "theta", "tau")) r <- set_rule(r, v, "mode")
  r <- set_rule(r, "(augment)", "mean")
  expect_identical(cond_code(r)[-(1:2)], cond_code(cond_rules(cm, "em"))[-(1:2)])
  expect_error(set_rule(r, "b", "sum out"), "draw, mode")
  expect_error(cond_code(set_rule(cond_rules(cond_model(model_probit_ln, d), "gibbs"), "a", "mode")), "no closed form")
})
