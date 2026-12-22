# cond_gibbs(collapse = TRUE)：能力在格點上消去，後驗相同的人合併

test_that("the merged sampler returns parameters and person summaries", {
  d <- sim_poly(N = 300, J = 4, K = 3, type = "pcm")
  cm <- cond_model(model_pcm, d)
  set.seed(1)
  g <- cond_gibbs(cm, n_iter = 60, n_burn = 60, collapse = TRUE)
  expect_equal(nrow(g$draws), 60)
  expect_false(any(grepl("^theta", colnames(g$draws))))
  # 所有題目共用一個斜率：一類是一個總分
  expect_equal(g$n_patterns, length(unique(rowSums(d$wide))))
  expect_length(g$eap, d$N)
  expect_true(all(g$psd > 0))
  # 總分相同的人摘要相同，總分越高能力越高
  score <- rowSums(d$wide)
  expect_true(all(tapply(g$eap, score, \(x) diff(range(x))) == 0))
  expect_gt(stats::cor(g$eap, score), 0.95)
  expect_error(cond_gibbs(cm, n_iter = 5, n_burn = 5, collapse = TRUE, monitor = "theta"), "only the parameters")
  s <- cond_setup(cm, "gibbs", collapse = TRUE)
  expect_error(cond_fit(s, callbacks = cond_callback_progress()), "not available with collapse")
  expect_error(cond_gibbs(cond_model(model_lca, sim_lca()), n_iter = 5, n_burn = 5, collapse = TRUE), "collapse = TRUE needs")
})

test_that("counts drawn for every class add up to its size", {
  set.seed(2)
  P <- matrix(stats::rexp(40), 8)
  P <- P / rowSums(P)
  size <- c(1, 5, 0, 100, 3, 1, 2000, 7)
  n <- draw_counts(P, size)
  expect_equal(rowSums(n), size)
  expect_true(all(n >= 0))
  big <- colMeans(t(replicate(400, draw_counts(P[7, , drop = FALSE], 2000)[1, ]))) / 2000
  expect_lt(max(abs(big - P[7, ])), 0.01)
})

test_that("the merged sampler and the sampler with one theta per person agree", {
  skip_if(!identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  agree <- function(model, d, vars) {
    cm <- cond_model(model, d)
    set.seed(1)
    a <- cond_gibbs(cm, n_iter = 5000, n_burn = 1000, collapse = TRUE)
    set.seed(2)
    b <- cond_gibbs(cm, n_iter = 5000, n_burn = 1000, monitor = vars)
    keep <- apply(a$draws, 2, stats::sd) > 0
    A <- a$draws[, keep]
    B <- b$draws[, colnames(A)]
    z <- (colMeans(A) - colMeans(B)) / sqrt(apply(A, 2, batch_mcse)^2 + apply(B, 2, batch_mcse)^2)
    expect_lt(max(abs(z)), z_max)
    ratio <- apply(A, 2, stats::sd) / apply(B, 2, stats::sd)
    expect_gt(min(ratio), 0.75)
    expect_lt(max(ratio), 1.3)
  }
  agree(model_pcm, sim_poly(N = 800, J = 5, K = 3, type = "pcm"), setdiff(cond_model(model_pcm, sim_poly(N = 50, J = 5, K = 3, type = "pcm"))$est_vars, "theta"))
  agree(model_2pl, sim_2pl(N = 500, J = 5, seed = 3), c("a", "b"))
})
