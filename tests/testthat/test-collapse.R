# 反應組型壓縮：壓縮與不壓縮的 ECM 要得到同一個解，以人為單位的輸出展開回每個人

# 兩個 fit 的比較：目標函數（相對）、參數、eap、psd、節點權重
expect_same_fit <- function(a, b, tol_par = 1e-6) {
  oa <- utils::tail(a$objective, 1)
  ob <- utils::tail(b$objective, 1)
  expect_lt(abs(oa - ob) / abs(oa), 1e-8)
  pv <- setdiff(names(a$values), a$setup$latent)
  expect_lt(max(abs(unlist(a$values[pv]) - unlist(b$values[pv]))), tol_par)
  expect_equal(dim(b$weights), dim(a$weights))
  expect_equal(length(b$eap), length(a$eap))
  expect_lt(max(abs(a$eap - b$eap)), 1e-5)
  expect_lt(max(abs(a$psd - b$psd)), 1e-5)
  expect_lt(max(abs(a$weights - b$weights)), 1e-5)
}

fit_both <- function(cm, ...) {
  list(a = cond_ecm(cm, collapse = FALSE, ...), b = cond_ecm(cm, collapse = TRUE, ...))
}

test_that("collapsing the 2PL gives the uncollapsed fit, one row per person", {
  d <- sim_2pl(N = 400, J = 5, seed = 5)
  r <- fit_both(cond_model(model_2pl, d), prior = "ml", tol = 1e-11)
  expect_null(r$a$n_patterns)
  expect_lte(r$b$n_patterns, 32)
  expect_equal(r$b$n_patterns, nrow(unique(matrix(d$y, d$N, d$J))))
  expect_true(r$b$converged)
  expect_same_fit(r$a, r$b)
  expect_equal(nrow(r$b$weights), d$N)
  # 同一個組型的人 eap 完全相同
  pat <- apply(matrix(d$y, d$N, d$J), 1, paste, collapse = "")
  expect_true(all(tapply(r$b$eap, pat, \(x) diff(range(x))) == 0))
})

test_that("collapsing PCM and GRM gives the uncollapsed fit", {
  d <- sim_poly(N = 400, J = 4, K = 3, type = "pcm")
  r <- fit_both(cond_model(model_pcm, d), prior = "ml", tol = 1e-11)
  # 所有題目共用一個要估的斜率：只看總分（0 到 8）
  expect_true(r$b$collapse$setup$by_score)
  expect_equal(r$b$n_patterns, length(unique(rowSums(d$wide))))
  expect_same_fit(r$a, r$b)
  d <- sim_poly(N = 400, J = 4, K = 3, type = "grm")
  r <- fit_both(cond_model(model_grm, d), prior = "ml", tol = 1e-11)
  expect_lt(r$b$n_patterns, d$N)
  expect_false(r$b$collapse$setup$by_score)
  expect_same_fit(r$a, r$b)
})

model_2pl_group <- jaba.ir::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  g ~ normal(0, 2)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]) + g * x[person], observed = TRUE)
})

test_that("a person covariate and missing responses enter the pattern", {
  d <- sim_2pl(N = 400, J = 5, seed = 9)
  set.seed(3)
  keep <- stats::runif(length(d$y)) > 0.2
  d$y <- d$y[keep]
  d$person <- d$person[keep]
  d$item <- d$item[keep]
  d$log_t <- NULL
  # 兩組：組別要進到組型裡，否則兩組的人會被合併
  d$x <- rep(c(0, 1), length.out = d$N)
  r <- fit_both(cond_model(model_2pl_group, d), prior = "map", tol = 1e-11)
  key <- vapply(seq_len(d$N), \(i) {
    s <- d$person == i
    paste(d$x[i], paste(d$item[s], d$y[s], collapse = ","))
  }, "")
  expect_equal(r$b$n_patterns, length(unique(key)))
  expect_same_fit(r$a, r$b)
})

test_that("models outside the scope run without collapsing (same path, same result)", {
  # 連續的個人共變數：每個人都不同，沒有可以合併的人
  d <- sim_2pl(N = 150, J = 5, seed = 2)
  d$log_t <- NULL
  d$x <- stats::rnorm(d$N)
  cm <- cond_model(model_2pl_group, d)
  r <- fit_both(cm, prior = "map", tol = 1e-9)
  expect_null(r$b$n_patterns)
  expect_null(r$b$collapse)
  expect_identical(r$a$objective, r$b$objective)
  expect_identical(r$a$values, r$b$values)
  # 二維的積分（multi_normal() |> quadrature()）不在範圍內
  d2 <- sim_cfa(N = 120, J = 6)
  d2$y <- as.numeric(d2$y > 0)
  cm2 <- cond_model(model_mirt_q, d2)
  r2 <- fit_both(cm2, prior = "map", tol = 1e-8, max_iter = 200)
  expect_null(r2$b$n_patterns)
  expect_identical(r2$a$objective, r2$b$objective)
  # 反應時間（連續反應）讓每個人都不同
  r3 <- fit_both(cond_model(model_prec_q, sim_2pl(N = 100, J = 4, seed = 5)), prior = "ml", tol = 1e-8)
  expect_null(r3$b$n_patterns)
  expect_identical(r3$a$objective, r3$b$objective)
})

test_that("standard errors, scores and checks work on a collapsed fit", {
  d <- sim_2pl(N = 300, J = 4, seed = 7)
  r <- fit_both(cond_model(model_2pl, d), prior = "ml", tol = 1e-11)
  expect_false(is.null(r$b$n_patterns))
  sa <- cond_se(r$a)
  sb <- cond_se(r$b)
  expect_lt(max(abs(sa$se_vector - sb$se_vector)), 1e-4)
  xa <- cond_se(r$a, method = "xpd")
  xb <- cond_se(r$b, method = "xpd")
  expect_lt(max(abs(xa$se_vector - xb$se_vector)), 1e-4)
  wa <- cond_scores(r$a, "wle")
  wb <- cond_scores(r$b, "wle")
  expect_equal(nrow(wb), d$N)
  expect_lt(max(abs(wa$theta - wb$theta), na.rm = TRUE), 1e-5)
  chk <- cond_check_ecm(r$b)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$gradient, 1e-2)
  expect_lt(chk$optim_gain, 1e-6)
})

model_wave <- jaba.ir::jaba_model({
  mu ~ normal(0, 10, dim = G) |> fix(fixmu)
  s2 ~ inv_gamma(1, 1, dim = G)
  d ~ normal(0, 10, dim = c(J, L))
  theta ~ normal(mu[g], sqrt(s2[g]), dim = N) |> quadrature()
  y ~ partial_credit(eta = theta[person], steps = d[item, ], observed = TRUE)
})

# 兩波、題目不全、每個人的能力先驗依波次而定
sim_wave <- function(N = 500, J = 5) {
  d <- sim_poly(N = N, J = J, K = 3, type = "pcm", seed = 4)
  set.seed(8)
  g <- rep(1:2, length.out = N)
  # 三種題本
  book <- list(1:J, 1:(J - 1), 2:J)[sample(3, N, TRUE)]
  keep <- mapply(\(i, j) j %in% book[[i]], d$person, d$item)
  list(y = d$y[keep], person = d$person[keep], item = d$item[keep], g = g, N = N, J = J, L = 2L, G = 2L, fixmu = c(0, NA))
}
wave_key <- function(d) {
  o <- order(d$person, d$item)
  items <- tapply(d$item[o], d$person[o], paste, collapse = ",")
  length(unique(paste(d$g, items, tapply(d$y - 1, d$person, sum))))
}

test_that("with fixed slopes, persons with the same items, prior and total score share one E-step", {
  d <- sim_wave()
  cm <- cond_model(model_wave, d)
  r <- fit_both(cm, prior = "ml", tol = 1e-11)
  expect_true(r$b$collapse$setup$by_score)
  expect_equal(r$b$n_patterns, wave_key(d))
  # 子宣告的列也合併，次數加起來是原來的列數
  s <- r$b$collapse$setup
  k <- s$latent_decls
  f <- s$row_freq[[as.character(k)]]
  expect_lt(length(f), length(d$y) / 3)
  expect_close(sum(f * s$freq[s$latent_children[[1]]$elem]), length(d$y), 1e-8)
  expect_same_fit(r$a, r$b)
  # 回傳的 setup 以人為單位：在完整的資料上算出同一個目標函數
  expect_close(ecm_objective(r$b$cm, r$b$setup, r$b$values)$value, utils::tail(r$b$objective, 1), 1e-6)
  r <- fit_both(cm, prior = "map", tol = 1e-11)
  expect_same_fit(r$a, r$b)
  sa <- cond_se(r$a)
  sb <- cond_se(r$b)
  expect_lt(max(abs(sa$se_vector - sb$se_vector), na.rm = TRUE), 1e-4)
})

test_that("score vectors differ inside a class, so xpd standard errors go person by person", {
  d <- sim_wave(N = 300, J = 4)
  r <- fit_both(cond_model(model_wave, d), prior = "ml", tol = 1e-11)
  xa <- cond_se(r$a, method = "xpd")
  xb <- cond_se(r$b, method = "xpd")
  expect_lt(max(abs(xa$se_vector - xb$se_vector), na.rm = TRUE), 1e-4)
})

test_that("free item slopes, and covariates in the prior, keep separate persons apart", {
  # 每題一個斜率：總分不是充分統計量，只合併完全相同的作答
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 0.5, dim = J, lower = 0)
    mu ~ normal(0, 10)
    d ~ normal(0, 3, dim = c(J, L))
    theta ~ normal(mu * g, 1, dim = N) |> quadrature()
    y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = a[item], observed = TRUE)
  })
  d <- sim_wave(N = 300, J = 4)
  d$g <- d$g - 1
  r <- fit_both(cond_model(m, d), prior = "map", tol = 1e-11)
  o <- order(d$person, d$item)
  key <- paste(d$g, tapply(paste(d$item, d$y)[o], d$person[o], paste, collapse = ","))
  expect_equal(r$b$n_patterns, length(unique(key)))
  expect_false(r$b$collapse$setup$by_score)
  expect_same_fit(r$a, r$b)
  # 先驗平均含連續共變數：沒有兩個人相同
  d$g <- stats::rnorm(d$N)
  f <- cond_ecm(cond_model(m, d), prior = "map")
  expect_null(f$n_patterns)
})

test_that("known item weights enter the total score", {
  m <- jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = w[item] * theta[person] - b[item], observed = TRUE)
  })
  d <- sim_2pl(N = 400, J = 6, seed = 5)
  d$log_t <- NULL
  d$w <- c(1, 1, 2, 2, 0.5, 1.5)
  r <- fit_both(cond_model(m, d), prior = "ml", tol = 1e-11)
  score <- drop(matrix(d$y, d$N, d$J) %*% d$w)
  expect_equal(r$b$n_patterns, length(unique(score)))
  expect_same_fit(r$a, r$b)
})

test_that("cond_model() keeps no row-level working tables", {
  cm <- cond_model(model_wave, sim_wave())
  expect_false(any(c("edges", "def", "observed", "values", "inputs") %in% names(cm$ir)))
  expect_true(all(vapply(cm$ir$decls, \(d) is.null(d$refs), logical(1))))
  expect_setequal(names(cm$ir$reads), cm$est_vars)
})
