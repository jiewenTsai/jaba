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
  # 預設的列順序就是程式裡的順序
  expect_identical(cond_rules(cond_model(model_probit_ln, d), "gibbs")$nodes$node, c("a", "(augment)", "b", "theta"))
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
    # 沒有抽樣，也不需要 jaba.cond
    expect_false(any(grepl("rnorm|rgamma|cond_draw|jaba.cond::", code[-1])))
    out <- run_code(code)(d, tol = 1e-12)
    ref <- cond_ecm(cm, prior = "map", tol = 1e-12, max_iter = 5000)
    expect_true(out$converged)
    expect_length(out$objective, out$iterations + 1)
    expect_true(all(diff(out$objective) > -1e-9))
    expect_equal(out$values, ref$values[names(out$values)], tolerance = 1e-5)
    expect_equal(utils::tail(out$objective, 1), utils::tail(ref$objective, 1), tolerance = 1e-8)
  }
  out <- run_code(cond_code(cond_rules(cond_model(model_rt, d), "em")))(d, max_iter = 3)
  expect_false(out$converged)
  expect_identical(out$iterations, 3L)
})

test_that("a node without a closed form takes its mode by Newton steps", {
  d <- sim_2pl(N = 60, J = 5)
  cm <- cond_model(model_probit_ln, d)
  code <- cond_code(cond_rules(cm, "em"))
  expect_true(any(grepl("a <- climb(log_target_a, a, function(x) log(x), function(u) exp(u))", code, fixed = TRUE)))
  expect_false(any(grepl("mh_new|runif", code)))
  f <- run_code(code)
  out <- f(d, tol = 1e-12)
  expect_true(out$converged)
  expect_true(all(diff(out$objective) > -1e-9))
  # 聯合事後有不只一個局部眾數：從 cond_ecm() 的眾數出發要留在原地，目標函數也相同
  ref <- cond_ecm(cm, prior = "map", tol = 1e-12, max_iter = 5000)
  at_ref <- f(d, tol = 1e-12, init = ref$values)
  expect_equal(at_ref$values, ref$values[names(at_ref$values)], tolerance = 1e-5)
  expect_equal(at_ref$objective[1], utils::tail(ref$objective, 1), tolerance = 1e-8)
  # 一個單位一個單位更新的矩陣參數（GRM 的切點、GPCM 的步驟）
  dp <- sim_poly(N = 80, J = 4, K = 3)
  for (model in list(model_gpcm, model_grm)) {
    code <- cond_code(cond_rules(cond_model(model, dp), "em"))
    expect_true(any(grepl("for (h in seq_len(2))", code, fixed = TRUE) & grepl("climb(", code, fixed = TRUE)))
    out <- run_code(code)(dp, max_iter = 300, tol = 1e-8)
    expect_true(all(diff(out$objective) > -1e-9))
    expect_true(all(is.finite(unlist(out$values))))
    again <- run_code(code)(dp, max_iter = 5, tol = 1e-8, init = out$values)
    expect_lt(max(abs(unlist(again$values) - unlist(out$values))), 1e-2)
  }
  # 混合：a 取眾數，其餘抽樣
  r <- set_rule(cond_rules(cm, "gibbs"), "a", "mode")
  set.seed(4)
  out <- run_code(cond_code(r))(d, n_iter = 30, n_burn = 30)
  expect_true(all(is.finite(out$draws)))
  expect_null(out$accept)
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
  expect_error(set_rule(r, "b", "sum out"), "quadrature")
  expect_error(set_rule(r, "b", "integrate"), "draw, mode")
  # 混合的規則：程式開頭有說明，print() 也有
  mixed <- set_rule(cond_rules(cm, "gibbs"), "b", "mode")
  expect_true(any(grepl("not a sample", cond_code(mixed)[1:5])))
  expect_output(print(mixed), "not a sample")
  expect_output(print(cond_rules(cm, "em")), "EM iteration")
})

test_that("rules with a summed-out node can be changed", {
  d <- sim_2pl(N = 60, J = 5)
  cm <- cond_model(model_2pl, d)
  ecm <- cond_rules(cm, "ecm")
  # 其他節點只能取眾數：對格點平均的訊息不是分配
  expect_error(cond_code(set_rule(ecm, "(augment)", "draw")), "averaged over the grid")
  # theta 不加總、改取眾數：和 "em" 的規則是同一支程式（列的順序相同時）
  r <- set_rule(ecm, "theta", "mode")
  expect_identical(jaba.cond:::rules_kind(r), "em")
  em <- cond_rules(cm, "em")
  expect_identical(cond_code(set_order(r, em$nodes$node))[-(1:2)], cond_code(em)[-(1:2)])
  # 反過來：從 "em" 把 theta 加總掉，就是 ECM
  back <- set_order(set_rule(em, "theta", "sum out"), ecm$nodes$node)
  expect_identical(cond_code(back), cond_code(ecm))
  # theta 改成抽樣、其餘取眾數（隨機 EM）也寫得出來
  sem <- set_rule(set_rule(ecm, "theta", "draw"), "(augment)", "draw")
  set.seed(5)
  out <- run_code(cond_code(sem))(d, n_iter = 40, n_burn = 40)
  expect_true(all(is.finite(out$draws)))
})

test_that("set_order() changes the order of one pass", {
  d <- sim_2pl(N = 60, J = 5)
  cm <- cond_model(model_2pl, d)
  first <- function(code, v) grep(sprintf("^    %s\\[\\] <- ", v), code)[1]
  # 抽樣器
  r <- cond_rules(cm, "gibbs")
  expect_identical(r$nodes$node, c("(augment)", "a", "b", "theta"))
  code <- cond_code(r)
  expect_lt(first(code, "a"), first(code, "theta"))
  r2 <- set_order(r, c("(augment)", "theta", "b", "a"))
  code2 <- cond_code(r2)
  expect_lt(first(code2, "theta"), first(code2, "b"))
  expect_lt(first(code2, "b"), first(code2, "a"))
  expect_identical(sort(code2[-2]), sort(code[-2]))
  expect_identical(set_order(r, "theta")$nodes$node, c("theta", "(augment)", "a", "b"))
  expect_error(set_order(r, c("a", "zz")), "must name nodes")
  # ECM：CM 步的順序，收斂到同一個眾數
  e <- cond_rules(cm, "ecm")
  e2 <- set_order(e, c("b", "a"))
  ce <- cond_code(e2)
  expect_lt(grep("# CM step for b", ce), grep("# CM step for a", ce))
  o1 <- run_code(cond_code(e))(d, tol = 1e-11)
  o2 <- run_code(ce)(d, tol = 1e-11)
  expect_true(o1$converged && o2$converged)
  expect_equal(o2$values[names(o1$values)], o1$values, tolerance = 1e-4)
  # 沒有閉式的節點之後，擴充變數要先更新
  rp <- cond_rules(cond_model(model_probit_ln, d), "gibbs")
  expect_error(set_order(rp, c("(augment)", "a", "b", "theta")), "out of date")
  expect_silent(set_order(rp, c("b", "theta", "a", "(augment)")))
})

test_that("cond_gibbs(), cond_ecm() and cond_fit() run graphs and rules", {
  d <- sim_2pl(N = 60, J = 5)
  cm <- cond_model(model_rt, d)
  g <- cond_messages(cm)
  # 沒改過的圖配內建規則：交給套件引擎，結果和直接給模型一樣
  set.seed(9)
  a <- cond_gibbs(g, n_iter = 30, n_burn = 20)
  set.seed(9)
  b <- cond_gibbs(cm, n_iter = 30, n_burn = 20)
  expect_identical(a$draws, b$draws)
  expect_null(a$code)
  # 改過的圖：跑寫出來的程式。把 0.3 改成 0.3（內容沒變）時，和引擎的純 R 設定同種子相同
  g1 <- set_message(g, "log_t", "theta", c1 = 0.3)
  set.seed(9)
  a1 <- cond_gibbs(g1, n_iter = 30, n_burn = 20)
  set.seed(9)
  b1 <- cond_gibbs(cm, n_iter = 30, n_burn = 20, rng = "r", mh = "rw", moves = FALSE)
  expect_equal(a1$draws, b1$draws[, colnames(a1$draws)], tolerance = 1e-10)
  expect_s3_class(a1$code, "jaba_cond_code")
  g2 <- set_message(g, "log_t", "theta", c1 = 0.5)
  set.seed(9)
  c2 <- cond_gibbs(g2, n_iter = 30, n_burn = 20)
  expect_false(isTRUE(all.equal(c2$draws, a1$draws)))
  # cond_ecm()：沒有積分變數時是聯合眾數的 EM，有的話是 ECM
  em <- cond_ecm(g, tol = 1e-12)
  ref <- cond_ecm(cm, prior = "map", tol = 1e-12, max_iter = 5000)
  expect_true(em$converged)
  expect_equal(em$values, ref$values[names(em$values)], tolerance = 1e-5)
  cm2 <- cond_model(model_2pl, d)
  e2 <- cond_ecm(cond_messages(cm2), tol = 1e-10)
  ref2 <- cond_ecm(cm2, prior = "map", tol = 1e-12)
  expect_true(e2$converged)
  expect_equal(e2$values, ref2$values[names(e2$values)], tolerance = 1e-4)
  expect_length(e2$eap, 60)
  # cond_fit()：規則是什麼就跑什麼
  expect_s3_class(em, "jaba_cond_ecm")
  f <- cond_fit(cond_rules(g, "em"))
  expect_equal(f$values, em$values, tolerance = 1e-3)
  set.seed(9)
  s <- cond_fit(cond_rules(g, "gibbs"), n_iter = 30, n_burn = 20)
  expect_identical(s$draws, a$draws)
  # 改過規則的就跑寫出來的程式
  f2 <- cond_fit(set_order(cond_rules(g, "em"), "theta"))
  expect_s3_class(f2$code, "jaba_cond_code")
  expect_equal(f2$values, em$values[names(f2$values)], tolerance = 1e-3)
  expect_error(cond_fit(g), "needs rules")
  expect_error(cond_gibbs(cond_rules(g, "em")), "do not draw")
  expect_error(cond_ecm(cond_rules(g, "gibbs")), "draw")
})

test_that("the \"marginal\" rules sample the parameters with the quadrature variable summed out", {
  d <- sim_2pl(N = 100, J = 4)
  cm <- cond_model(model_2pl, d)
  r <- cond_rules(cm, "marginal")
  expect_identical(r$nodes$act[match(c("a", "b", "theta"), r$nodes$node)], c("metropolis", "metropolis", "sum out"))
  expect_output(print(r), "marginal posterior")
  code <- cond_code(r)
  expect_true(any(grepl("new$objective - state$objective", code, fixed = TRUE)))
  set.seed(21)
  out <- cond_gibbs(r, n_iter = 1500, n_burn = 500)
  expect_identical(colnames(out$draws), c(sprintf("a[%d]", 1:4), sprintf("b[%d]", 1:4)))
  expect_true(all(out$accept > 0.2 & out$accept < 0.7))
  expect_length(out$eap, 100)
  # 同一個事後分配：和抽 theta 的 Gibbs 比平均
  set.seed(22)
  ref <- cond_gibbs(cm, n_iter = 4000, n_burn = 1000)
  cn <- colnames(out$draws)
  z <- (colMeans(out$draws) - colMeans(ref$draws[, cn])) / apply(ref$draws[, cn], 2, sd)
  expect_lt(max(abs(z)), 0.5)
  expect_lt(max(abs(log(apply(out$draws, 2, sd) / apply(ref$draws[, cn], 2, sd)))), 0.4)
  # 從 "ecm" 的規則把參數改成抽樣，就是同一支程式
  e <- cond_rules(cm, "ecm")
  for (v in c("a", "b")) e <- set_rule(e, v, "draw")
  expect_identical(cond_code(e), code)
  # 一個節點取眾數、另一個抽樣：寫得出來，開頭有說明
  mixed <- cond_code(set_rule(r, "b", "mode"))
  expect_true(any(grepl("not a sample", mixed[1:6])))
  set.seed(23)
  m <- run_code(mixed)(d, n_iter = 20, n_burn = 20)
  expect_true(all(is.finite(m$draws)))
  expect_error(cond_rules(cond_model(model_rt, d), "marginal"), "quadrature")
})

test_that("edges can be added and dropped, and density messages changed", {
  d <- sim_2pl(N = 60, J = 5)
  cm <- cond_model(model_rt, d)
  g <- cond_messages(cm)
  # 手動加一層：節點 mu_b，和 b 讀它的邊（b[j] - mu_b ~ N(0, 0.7)），mu_b 的先驗 N(0, 1)
  post <- "sum(b) / 0.7^2 / (5 / 0.7^2 + 1)"
  h <- add_node(g, "mu_b", start = 0, gibbs = sprintf("mu_b <- rnorm(1, %s, 1 / sqrt(5 / 0.7^2 + 1))", post), ecm = sprintf("mu_b <- %s", post))
  h <- add_message(h, "mu_b", "b", y = "mu_b", scale = 0.7)
  expect_identical(utils::tail(h$edges$changed, 1), "added")
  expect_error(add_message(h, "mu_b", "b", y = "mu_b", scale = 0.7), "already an edge")
  expect_error(add_message(g, "mu_b", "b", y = "mu_b"), "give at least scale")
  # 同一個模型寫在語法裡
  model_h <- jaba.ir::jaba_model({
    mu_b ~ normal(0, 1)
    b0 ~ normal(0, 1.5, dim = J)
    b ~ normal(mu_b, 0.7, dim = J)
    beta ~ normal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N)
    tau ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    log_t ~ normal(beta[item] - tau[person] + 0.3 * theta[person], 0.4, observed = TRUE)
  })
  code <- cond_code(h, "gibbs")
  expect_true(any(grepl("num <- num + sum_by(rep_len(c1 * (mu_b - c0) / 0.7^2, 5), seq_len(5), 5)", code, fixed = TRUE)))
  set.seed(31)
  out <- cond_gibbs(h, n_iter = 3000, n_burn = 500)
  # b 的事後：先驗 N(0, 1.5) 乘上 N(mu_b, 0.7)。mu_b 的平均要落在 b 的平均和 0 之間
  expect_true("mu_b" %in% colnames(out$draws))
  mb <- mean(out$draws[, "mu_b"])
  bbar <- mean(colMeans(out$draws[, sprintf("b[%d]", 1:5)]))
  expect_equal(mb, bbar * (5 / 0.7^2) / (5 / 0.7^2 + 1), tolerance = 0.05)
  # EM：目標函數含加上去的因子，不下降
  em <- cond_fit(cond_rules(h, "em"))
  expect_true(em$converged)
  expect_true(any(grepl("dnorm(mu_b, 0 + 1 * b[seq_len(5)], 0.7, log = TRUE)", em$code, fixed = TRUE)))
  expect_equal(em$values$mu_b, sum(em$values$b) / 0.7^2 / (5 / 0.7^2 + 1), tolerance = 1e-6)
  # 刪邊：theta 不再讀 log_t，程式裡少了那一段
  g2 <- drop_message(g, "log_t", "theta")
  expect_identical(g2$edges$changed[g2$edges$to == "theta" & grepl("log_t", g2$edges$from)], "dropped")
  c2 <- cond_code(g2, "gibbs")
  expect_true(any(grepl("message log_t -> theta: dropped", c2, fixed = TRUE)))
  expect_false(any(grepl("# message log_t -> theta (gauss rows)", c2, fixed = TRUE)))
  expect_true(any(grepl("# message log_t -> beta (gauss rows)", c2, fixed = TRUE)))
  expect_error(drop_message(g, "prior", "theta"), "cannot be dropped")
  # 刪掉 log_t 送出的三條邊並拿掉對 theta 的影響：y 那一半就是 Rasch 模型
  set.seed(32)
  o2 <- cond_gibbs(g2, n_iter = 50, n_burn = 50)
  expect_true(all(is.finite(o2$draws)))
  # 改過圖的 EM 改用參數變動當停止條件
  e2 <- cond_code(cond_rules(g2, "em"))
  expect_true(any(grepl("- before)) < tol", e2, fixed = TRUE)))
  # 把加的邊再刪掉，回到原來的圖
  expect_identical(drop_message(h, "mu_b", "b")$edges, add_node(g, "mu_b", 0, gibbs = "mu_b <- 0")$edges)
  # 密度訊息：寫成和內建一樣的式子，抽樣不變
  dm <- cond_model(model_probit_ln, d)
  gp <- cond_messages(dm)
  gp2 <- set_message(gp, "y", "a", density = "pnorm(ifelse(y > 0.5, 1, -1) * (a[item] * (theta[person] - b[item])), log.p = TRUE)")
  set.seed(33)
  x1 <- run_code(cond_code(gp, "gibbs"))(d, n_iter = 30, n_burn = 30)
  set.seed(33)
  x2 <- run_code(cond_code(gp2, "gibbs"))(d, n_iter = 30, n_burn = 30)
  expect_equal(x2$draws, x1$draws, tolerance = 1e-12)
  expect_true(any(grepl("message y -> a: changed with set_message()", cond_code(gp2, "gibbs"), fixed = TRUE)))
  # 加一條密度邊：a 多一個往 1 拉的因子
  gp3 <- add_message(gp, "pull", "a", density = "dnorm(log(a), 0, 0.1, log = TRUE)", group = quote(seq_len(5)), rows = 5)
  set.seed(33)
  x3 <- run_code(cond_code(gp3, "gibbs"))(d, n_iter = 300, n_burn = 200)
  acol <- sprintf("a[%d]", 1:5)
  expect_lt(max(abs(colMeans(log(x3$draws[, acol])))), 0.2)
})

test_that("matrix parameters without a closed form reach the joint mode cond_ecm() finds", {
  dp <- sim_poly(N = 80, J = 4, K = 3)
  gp <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    d ~ normal(0, 2, dim = c(J, L))
    theta ~ normal(0, 1, dim = N)
    y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = a[item], observed = TRUE)
  })
  gr <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    cc ~ normal(0, 3, dim = c(J, L)) |> ordered(axis = 2)
    theta ~ normal(0, 1, dim = N)
    y ~ ordered_logistic(eta = a[item] * theta[person], cutpoints = cc[item, ], observed = TRUE)
  })
  for (model in list(gp, gr)) {
    cm <- cond_model(model, dp)
    out <- run_code(cond_code(cond_rules(cm, "em")))(dp, tol = 1e-10)
    ref <- cond_ecm(cm, prior = "map", tol = 1e-12, max_iter = 5000)
    expect_true(out$converged)
    expect_true(all(diff(out$objective) > -1e-9))
    expect_equal(out$values, ref$values[names(out$values)], tolerance = 1e-4)
    expect_equal(utils::tail(out$objective, 1), utils::tail(ref$objective, 1), tolerance = 1e-7)
  }
})
