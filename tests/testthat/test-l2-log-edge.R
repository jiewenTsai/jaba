test_that("log_edge() still finds an SD whose MLE is 0 after the curvature prescreen", {
  # 沒有組間變異的資料：su 的 MLE 是 0，log(su) 往很負的地方跑，梯度幾乎是 0，at_bound() 抓不到
  set.seed(1)
  n_cl <- 15
  m_cl <- 6
  cl <- rep(seq_len(n_cl), each = m_cl)
  y <- rnorm(n_cl * m_cl, 1, 1)
  code <- quote({
    for (j in 1:J) {
      u[j] ~ dnorm(0, sd = su)
    }
    for (i in 1:N) {
      y[i] ~ dnorm(b + u[cl[i]], sd = se)
    }
  })
  md <- jaba(code, constants = list(N = length(y), J = n_cl, cl = cl), data = list(y = y),
    inits = list(b = 0, su = 1, se = 1), fixed = c("b", "su", "se"), log_par = c("su", "se"), random = "u")
  fit <- suppressWarnings(jaba_ml(md))
  nm <- names(fit$model$obj$par)
  k_su <- which(nm == "su")
  skip_if(fit$par[k_su] > -3, "su did not run to 0 with this seed")
  h <- outer_hessian(fit$model$obj, fit$par)
  # su 的曲率小，通過預篩；se 的曲率大，不必探測
  expect_lt(diag(h)[k_su], 1)
  expect_gt(diag(h)[nm == "se"], 1)
  expect_true(k_su %in% log_edge(fit$model, fit$par, h = h))
  expect_equal(log_edge(fit$model, fit$par, h = h), log_edge(fit$model, fit$par))
  # summary() 把 su 當成停在邊界（SE 不適用）
  expect_true(k_su %in% fit_cov(fit)$edge)
})
