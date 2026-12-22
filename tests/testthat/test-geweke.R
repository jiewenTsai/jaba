# 慢：每個模型約 10 到 30 秒。設 JABA_COND_LONG=true 才跑
test_that("Geweke: PG, probit, gamma and MH-within-Gibbs samplers reproduce the prior", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "set JABA_COND_LONG=true")
  set.seed(6)
  for (m in list(model_2pl, model_probit_ln, model_rt, model_prec)) {
    cm <- cond_model(m, sim_2pl(N = 4, J = 3))
    res <- cond_geweke(cm, n_iter = 20000, n_forward = 20000)
    expect_lt(max(abs(res$z)), z_max)
  }
})

test_that("Geweke test with the threaded random number streams (the default of cond_gibbs())", {
  skip_on_cran()
  old <- options(jaba.cond.rng = "stream")
  on.exit(options(old))
  set.seed(8)
  for (m in list(model_2pl, model_probit_ln)) {
    res <- cond_geweke(cond_model(m, sim_2pl(N = 4, J = 3)), n_iter = 20000, n_forward = 20000)
    expect_lt(max(abs(res$z)), z_max)
  }
})
