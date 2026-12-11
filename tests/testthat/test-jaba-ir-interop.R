test_that("a single jaba.ir model runs identically in jaba_ml(), tmbstan, and jaba.torch", {
  set.seed(42)
  P <- 25L
  J <- 5L
  p_idx <- rep(seq_len(P), each = J)
  i_idx <- rep(seq_len(J), times = P)
  th_true <- rnorm(P, 0, 1)
  b_true <- seq(-1, 1, length.out = J)
  y <- rbinom(P * J, 1L, plogis(th_true[p_idx] - b_true[i_idx]))
  dat <- list(P = P, J = J, p = p_idx, i = i_idx, y = y)

  # Single shared model definition from jaba.ir
  m_shared <- jaba.ir::jaba_model({
    b ~ normal(0, 3, dim = J)
    th ~ normal(0, 1, dim = P) |> integrate(points = 9)
    y ~ bernoulli(logit = th[p] - b[i])
  })

  # 1. jaba (RTMB) ML
  fit_ml <- jaba::jaba(m_shared, dat, method = "ml")
  expect_s3_class(fit_ml, "jaba_fit")
  expect_equal(fit_ml$opt$convergence, 0L)

  # 2. jaba (RTMB) + tmbstan HMC
  if (requireNamespace("tmbstan", quietly = TRUE)) {
    fit_stan <- suppressWarnings(suppressMessages(
      jaba::jaba(m_shared, dat, method = "stan", chains = 1L, iter = 120L, warmup = 60L, refresh = 0L, seed = 1L)
    ))
    expect_s3_class(fit_stan, "jaba_bayes")
    expect_true(all(is.finite(coef(fit_stan))))
    expect_lt(max(abs(coef(fit_stan) - coef(fit_ml))), 0.6)
  }

  # 3. jaba.torch (pure torch) with the exact same m_shared
  if (requireNamespace("jaba.torch", quietly = TRUE)) {
    fit_torch <- jaba.torch::jaba_fit(m_shared, dat, method = "ml")
    expect_s3_class(fit_torch, "jaba_torch_fit")
    expect_lt(abs(as.numeric(logLik(fit_torch)) - as.numeric(logLik(fit_ml))), 1e-5)
    expect_lt(max(abs(coef(fit_torch) - coef(fit_ml))), 1e-4)
  }
})

test_that("jaba.ir mixture() syntax works on jaba RTMB (jaba_ml) and matches jaba.torch", {
  set.seed(77)
  N <- 60L
  z <- rbinom(N, 1L, 0.65)
  x <- ifelse(z == 1L, rnorm(N, 2.0, 0.5), rnorm(N, -1.0, 0.6))
  dat <- list(x = x)

  m_mix <- jaba.ir::jaba_model({
    w ~ beta(2, 2)
    m1 ~ normal(2, 2)
    m2 ~ normal(-1, 2)
    s1 ~ pc_sd(1, 0.01)
    s2 ~ pc_sd(1, 0.01)
    x ~ mixture(w, normal(m1, s1), normal(m2, s2))
  })
  inits <- list(w = 0.6, m1 = 1.8, m2 = -0.8, s1 = 0.6, s2 = 0.6)

  fit_ml <- jaba::jaba(m_mix, dat, inits = inits, method = "ml")
  expect_s3_class(fit_ml, "jaba_fit")
  expect_equal(fit_ml$opt$convergence, 0L)

  if (requireNamespace("jaba.torch", quietly = TRUE)) {
    fit_torch <- jaba.torch::jaba_fit(m_mix, dat, inits = inits, method = "ml")
    expect_lt(abs(as.numeric(logLik(fit_torch)) - as.numeric(logLik(fit_ml))), 1e-5)
    expect_lt(abs(as.numeric(fit_torch$report$w) - stats::plogis(unname(coef(fit_ml)["logit(w)"]))), 1e-4)
    expect_lt(max(abs(coef(fit_torch)[-1L] - coef(fit_ml)[-1L])), 1e-4)
  }
})
