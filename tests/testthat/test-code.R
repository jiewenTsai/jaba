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
