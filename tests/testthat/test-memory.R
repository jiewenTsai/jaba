# 記憶體保護：ECM 求積的大陣列配置之前先估計

sim_cfa_bin_mem <- function(...) {
  d <- sim_cfa(...)
  d$y <- as.numeric(d$y > 0)
  d
}

test_that("physical memory is read on macOS and Linux", {
  gb <- physical_memory_gb()
  if (Sys.info()[["sysname"]] %in% c("Darwin", "Linux")) {
    expect_true(is.finite(gb) && gb > 0)
  } else {
    expect_true(is.na(gb) || gb > 0)
  }
})

test_that("the estimate counts weights, the node array and the largest row-by-node matrix", {
  cm <- cond_model(model_mirt_q, sim_cfa_bin_mem(N = 50))
  k <- cond_plan(cm)$theta$children[[1]]$decl
  est <- ecm_memory_estimate(cm, n_units = 50, Q = 81, D = 2, decls = k)
  expect_equal(unname(est), 8 * c(50 * 81, 50 * 81 * 2, cm$ir$decls[[k]]$n_rows * 81))
  # 整數溢位不會發生
  expect_equal(ecm_memory_estimate(cm, 1e6, 21^5, 5)[["weights"]], 8 * 1e6 * 21^5)
})

test_that("a tiny limit stops cond_ecm() with a clear message", {
  old <- options(jaba.cond.memory_limit_gb = 1e-6)
  on.exit(options(old))
  cm <- cond_model(model_mirt_q, sim_cfa_bin_mem(N = 50))
  expect_error(cond_ecm(cm, prior = "ml", max_iter = 2), "ECM quadrature would allocate about .* GB \\(largest array: the row-by-node log-likelihood, 300 rows x 81 nodes\\).*n_nodes")
  # 一維、聯合積分與 bifactor 的路徑也檢查
  expect_error(cond_ecm(cond_model(model_2pl, sim_2pl(N = 40)), max_iter = 2), "memory_limit_gb")
  expect_error(cond_ecm(cond_model(model_sem_q, sim_sem(N = 40)), max_iter = 2), "memory_limit_gb")
  m_bf <- jaba.ir::jaba_model({
    ag ~ normal(1, 1, dim = J, lower = 0)
    as ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 2, dim = J)
    g ~ normal(0, 1, dim = N) |> quadrature()
    s ~ normal(0, 1, dim = c(N, S)) |> quadrature()
    y ~ bernoulli(logit = ag[item] * g[person] + as[item] * s[person, grp[item]] - b[item], observed = TRUE)
  })
  N <- 30
  grp <- rep(1:2, each = 3)
  d_bf <- list(y = rep(0:1, length.out = N * 6), person = rep(seq_len(N), 6), item = rep(1:6, each = N),
    grp = grp, N = N, J = 6, S = 2)
  expect_error(cond_ecm(cond_model(m_bf, d_bf), max_iter = 2), "largest array")
  # Inf 關掉檢查
  options(jaba.cond.memory_limit_gb = Inf)
  expect_no_error(cond_ecm(cm, prior = "ml", max_iter = 2))
  options(jaba.cond.memory_limit_gb = "a")
  expect_error(cond_ecm(cm, prior = "ml", max_iter = 2), "one positive number")
})

test_that("an ordinary model passes the default check", {
  old <- options(jaba.cond.memory_limit_gb = NULL)
  on.exit(options(old))
  cm <- cond_model(model_mirt_q, sim_cfa_bin_mem(N = 50))
  fit <- cond_ecm(cm, prior = "ml", max_iter = 5)
  expect_true(all(is.finite(fit$objective)))
})

test_that("a model far above physical memory stops before any allocation", {
  skip_if(is.na(physical_memory_gb()))
  old <- options(jaba.cond.memory_limit_gb = NULL)
  on.exit(options(old))
  # 50 人、21^6 個節點的乘積格點：節點陣列遠超過實體記憶體
  m <- jaba.ir::jaba_model({
    theta ~ multi_normal(zero, cov = I6, dim = N) |> quadrature()
    b ~ normal(0, 1.5, dim = J)
    y ~ bernoulli(logit = theta[person, fac[item]] - b[item], observed = TRUE)
  })
  d <- sim_cfa_bin_mem(N = 50, J = 6)
  d$fac <- 1:6
  d$zero <- numeric(6)
  d$I6 <- diag(6)
  t0 <- proc.time()[["elapsed"]]
  expect_error(cond_ecm(cond_model(m, d), n_nodes = 21), "physical memory")
  expect_lt(proc.time()[["elapsed"]] - t0, 30)
})
