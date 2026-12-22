# 多類別題目：PCM、GPCM、TPPCM、GRM、NRM

test_that("category log-probabilities equal the hand formulas and sum to one", {
  set.seed(2)
  n <- 50
  L <- 3
  eta <- rnorm(n)
  cut <- t(apply(matrix(rnorm(n * L), n), 1, sort))
  disc <- matrix(runif(n * L, 0.5, 2), n)
  x <- sample.int(L + 1, n, TRUE)
  pcm <- t(sapply(seq_len(n), \(r) {
    lp <- cumsum(c(0, disc[r, ] * (eta[r] - cut[r, ])))
    lp - log(sum(exp(lp)))
  }))
  grm <- t(sapply(seq_len(n), \(r) log(diff(c(0, plogis(cut[r, ] - eta[r]), 1)))))
  gpr <- t(sapply(seq_len(n), \(r) log(diff(c(0, pnorm(cut[r, ] - eta[r]), 1)))))
  expect_equal(ordinal_logp("dtppcm", eta, cut, disc), pcm, tolerance = 1e-12)
  expect_equal(ordinal_logp("dordlogit", eta, cut), grm, tolerance = 1e-12)
  expect_equal(ordinal_logp("dordprobit", eta, cut), gpr, tolerance = 1e-12)
  for (dist in ordinal_dists) {
    dd <- if (dist == "dtppcm") disc else 1
    expect_equal(rowSums(exp(ordinal_logp(dist, eta, cut, dd))), rep(1, n), tolerance = 1e-12)
    expect_equal(as.vector(ordinal_chosen(dist, eta, cut, dd, x)),
      pick_category(ordinal_logp(dist, eta, cut, dd), x), tolerance = 1e-12)
  }
  # 不遞增的切點：中間類別的機率是 0
  expect_equal(as.vector(ordinal_chosen("dordlogit", 0, matrix(c(1, -1, 2), 1), 1, 2)), -Inf)
})

test_that("step parameters read several per row become a unit block (one unit per item)", {
  d <- sim_poly(N = 30, J = 3)
  cm <- cond_model(model_gpcm, d)
  b <- cond_plan(cm)$d
  expect_equal(b$update, "mh")
  expect_equal(b$n_unit, d$J)
  expect_equal(b$unit, rep(seq_len(d$J), times = d$L))
  expect_equal(b$pos, rep(seq_len(d$L), each = d$J))
})

test_that("fix() keeps elements at their values and ordered() starts increasing", {
  d <- sim_poly(N = 30, J = 3)
  cm <- cond_model(model_nrm, d)
  expect_equal(cm$values$sl[, 1], rep(0, d$J))
  plan <- cond_plan(cm)
  expect_equal(plan$sl$free, is.na(as.vector(d$zero)))
  st <- gibbs_state(cm, plan, cm$values)
  for (i in 1:5) st <- gibbs_sweep(cm, plan, st)
  expect_equal(st$values$sl[, 1], rep(0, d$J))
  expect_true(any(st$values$sl[, 2] != 0))
  cg <- cond_model(model_grm, sim_poly(N = 30, J = 3, type = "grm"))
  expect_true(all(apply(cg$values$cc, 1, \(s) all(diff(s) > 0))))
  expect_error(cond_model(jaba.ir::jaba_model({
    b ~ normal(0, 1, dim = 2) |> tie(c(1, 1))
    y ~ normal(b[1], 1, observed = TRUE)
  }), list(y = 1)), "tie")
})

# 外部參考：TAM、mirt（61 個節點時 mirt 和本套件的積分相同）
poly_fit <- function(which, n_nodes = 61) {
  d <- sim_poly(N = 400, type = if (which == "nrm") "tppcm" else which)
  cm <- cond_model(get(paste0("model_", which)), d)
  init <- cm$values
  if (which == "nrm") init$sl[] <- matrix(0:(d$K - 1) * 0.7, d$J, d$K, byrow = TRUE)
  if (which == "tppcm") init$a[] <- 1
  list(d = d, fit = cond_ecm(cm, prior = "ml", tol = 1e-9, init = init, n_nodes = n_nodes))
}

test_that("PCM, GPCM and GRM ECM equal TAM and mirt", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  skip_if_not_installed("mirt")
  skip_if_not_installed("TAM")
  pcm <- poly_fit("pcm")
  tam <- TAM::tam.mml(pcm$d$wide, verbose = FALSE, control = list(conv = 1e-7, maxiter = 3000))
  expect_true(pcm$fit$converged)
  # TAM 用 21 個等距節點，只比到 0.01，並要求本套件的似然不低於 TAM
  expect_close(tail(pcm$fit$objective, 1), tam$ic$deviance / -2, 0.01)
  for (w in c("gpcm", "grm")) {
    p <- poly_fit(w)
    ref <- mirt::mirt(as.data.frame(p$d$wide), 1, c(gpcm = "gpcm", grm = "graded")[[w]], verbose = FALSE, TOL = 1e-7)
    expect_true(p$fit$converged)
    expect_close(tail(p$fit$objective, 1), mirt::logLik(ref), 1e-4)
    expect_lt(cond_check_ecm(p$fit)$optim_gain, 1e-6)
  }
})

test_that("NRM equals mirt nominal, and TPPCM (positive step slopes) gives the same likelihood", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  skip_if_not_installed("mirt")
  nrm <- poly_fit("nrm")
  ref <- mirt::mirt(as.data.frame(nrm$d$wide), 1, "nominal", verbose = FALSE, TOL = 1e-7)
  expect_true(nrm$fit$converged)
  expect_close(tail(nrm$fit$objective, 1), mirt::logLik(ref), 1e-4)
  tp <- poly_fit("tppcm")
  expect_true(tp$fit$converged)
  expect_close(tail(tp$fit$objective, 1), tail(nrm$fit$objective, 1), 1e-4)
})

test_that("Geweke: MH unit blocks for GRM and GPCM reproduce the prior", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  for (w in c("grm", "gpcm")) {
    cm <- cond_model(get(paste0("model_", w)), sim_poly(N = 4, J = 2, K = 3, type = w))
    set.seed(7)
    res <- cond_geweke(cm, n_iter = 20000, n_forward = 20000)
    expect_lt(max(abs(res$z)), z_max)
  }
})

test_that("one Newton step per CM step (generalized EM) reaches the same ML optimum", {
  set.seed(31)
  d <- sim_poly(N = 300, J = 5, type = "grm")
  cm <- cond_model(model_grm, d)
  f1 <- cond_ecm(cm, prior = "ml", max_iter = 2000, tol = 1e-10, cm_steps = 1)
  f10 <- cond_ecm(cm, prior = "ml", max_iter = 2000, tol = 1e-10, cm_steps = 10)
  expect_true(f1$converged && f10$converged)
  expect_equal(tail(f1$objective, 1), tail(f10$objective, 1), tolerance = 1e-8)
  expect_equal(f1$values$cc, f10$values$cc, tolerance = 1e-4)
  expect_equal(f1$values$a, f10$values$a, tolerance = 1e-4)
  # 每一步都不讓目標函數下降（GEM 的單調性）
  expect_true(all(diff(f1$objective) > -1e-8))
})

test_that("the joint CM step makes the NRM converge like the equivalent TPPCM", {
  # 兩者是同一個概似。逐座標更新時，斜率與截距互相牽動，NRM 要多好幾倍的迭代
  d <- sim_poly(N = 500, J = 5, type = "tppcm")
  cm <- cond_model(model_nrm, d)
  init <- cm$values
  init$sl[] <- matrix(0:(d$K - 1) * 0.7, d$J, d$K, byrow = TRUE)
  nrm <- cond_ecm(cm, prior = "ml", init = init, tol = 1e-9)
  tpp <- cond_ecm(cond_model(model_tppcm, d), prior = "ml", tol = 1e-9)
  expect_true(nrm$converged)
  expect_lt(nrm$iterations, 2 * tpp$iterations + 5)
  expect_close(tail(nrm$objective, 1), tail(tpp$objective, 1), 1e-4)
  expect_gt(min(diff(nrm$objective)), -1e-8)
})
