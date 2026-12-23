# Step 3: jaba.cond <-> jaba.ir 0.6.0 統一計算圖計畫與雙射原語整合測試

test_that("standard planning, CML, bifactor, and NRM ECM run with zero jitter_values() probing", {
  # 1. 2PL + precision/variance conjugate blocks + Laplace lasso block
  dat_irt <- list(
    N = 12L, J = 3L,
    person = rep(1:12, each = 3L),
    item = rep(1:3, times = 12L),
    y = rep_len(c(1L, 0L, 1L, 1L, 0L, 0L), 36L),
    z_cont = seq(-1.5, 1.5, length.out = 36L)
  )
  m_conj <- jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = J)
    beta_lasso ~ double_exponential(0, 1)
    tau ~ gamma(2, 2)
    s2 ~ inv_gamma(3, 2)
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 9)
    y ~ bernoulli(logit = theta[person] - b[item] + beta_lasso, observed = TRUE)
    z_cont ~ normal(theta[person], 1 / sqrt(tau), observed = TRUE)
    w_lat ~ normal(0, sqrt(s2), dim = J)
    y2_dummy <- w_lat[item]
    z2_obs ~ normal(y2_dummy, 1, observed = TRUE)
  })
  dat_conj <- c(dat_irt, list(z2_obs = seq(-0.5, 0.5, length.out = 36L)))
  cm_conj <- cond_model(m_conj, dat_conj)
  expect_s3_class(cm_conj$graph_plan, "jaba_ir_graph_plan")

  orig_jitter <- jaba.cond:::jitter_values
  local({
    testthat::local_mocked_bindings(
      jitter_values = function(...) {
        callers <- vapply(sys.calls(), \(cl) if (is.name(cl[[1L]])) as.character(cl[[1L]]) else "", character(1))
        # C++ 運算式位元組碼 VM 首次編譯時的自檢（expr_entry）允許跑一次比對，但規劃器／CML／bifactor／NRM／ECM 本身絕不可呼叫
        if ("expr_entry" %in% callers) return(orig_jitter(...))
        forbidden <- intersect(callers, c(
          "is_affine", "is_scale_linear", "is_laplace_prior",
          "cml_setup", "bifactor_shape", "cat_affine_deps", "constant_normal_prior"
        ))
        if (length(forbidden) > 0L) {
          stop(sprintf("jitter_values() called by symbolic trait path: %s", paste(forbidden, collapse = " -> ")))
        }
        orig_jitter(...)
      },
      .package = "jaba.cond"
    )
    pl <- cond_plan(cm_conj)
    expect_equal(pl$b$update, "normal")
    expect_equal(pl$beta_lasso$update, "lasso")
    expect_equal(pl$tau$update, "gamma")
    expect_equal(pl$s2$update, "invgamma")

    su_ml <- ecm_setup(cm_conj, pl, "ml", 9L)
    expect_equal(su_ml$contract$elim_kind, "independent_1d")
    expect_equal(su_ml$contract$prior, "ml")
    expect_false(su_ml$contract$has_discrete)

    # 2. CML Rasch check & 2PL rejection at initial a == 1 without jitter_values()
    m_rasch <- jaba.ir::jaba_model({
      b ~ normal(0, 2, dim = J) |> fix(c(0, NA, NA))
      theta ~ normal(0, 1, dim = N)
      y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    })
    cm_cml <- cond_model(m_rasch, dat_irt, cml = "theta")
    expect_equal(cm_cml$cml$item_vars, "b")

    m_2pl <- jaba.ir::jaba_model({
      a ~ lognormal(0, 0.5, dim = J)
      b ~ normal(0, 2, dim = J) |> fix(c(0, NA, NA))
      theta ~ normal(0, 1, dim = N)
      y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
    })
    expect_error(
      cond_model(m_2pl, dat_irt, inits = list(a = rep(1, 3L)), cml = "theta"),
      "slope 1"
    )

    # 3. Bifactor detection without jitter_values()
    dat_bf <- c(dat_irt, list(S = 2L, sub = c(1L, 1L, 2L)[dat_irt$item]))
    m_bf <- jaba.ir::jaba_model({
      b ~ normal(0, 2, dim = J)
      g ~ normal(0, 1, dim = N) |> quadrature(points = 5)
      s ~ normal(0, 1, dim = c(N, S)) |> quadrature(points = 5)
      y ~ bernoulli(logit = g[person] + s[person, sub] - b[item], observed = TRUE)
    })
    cm_bf <- cond_model(m_bf, dat_bf)
    pl_bf <- cond_plan(cm_bf)
    su_bf <- ecm_setup(cm_bf, pl_bf, "map", 5L)
    expect_equal(cm_bf$graph_plan$elim_tree$kind, "bifactor")
    expect_equal(su_bf$contract$elim_kind, "bifactor")

    # 4. NRM cat_affine_deps with zero initial slopes and zero jitter_values()
    dat_nrm <- list(
      N = 10L, J = 2L, K = 3L,
      person = rep(1:10, each = 2L),
      item = rep(1:2, times = 10L),
      y = rep_len(1:3, 20L)
    )
    m_nrm <- jaba.ir::jaba_model({
      sl ~ normal(0, 1, dim = c(J, K)) |> fix(matrix(c(0, NA, NA, 0, NA, NA), 2, 3, byrow = TRUE))
      ic ~ normal(0, 1, dim = c(J, K)) |> fix(matrix(c(0, NA, NA, 0, NA, NA), 2, 3, byrow = TRUE))
      theta ~ normal(0, 1, dim = N) |> quadrature(points = 7)
      y ~ categorical(logit = sl[item, ] * theta[person] + ic[item, ], observed = TRUE)
    })
    cm_nrm <- cond_model(m_nrm, dat_nrm, inits = list(sl = matrix(0, 2, 3), ic = matrix(0, 2, 3)))
    fit_nrm <- cond_ecm(cm_nrm, prior = "map", n_nodes = 7, max_iter = 10, saddle = FALSE)
    expect_true(all(is.finite(fit_nrm$objective)))
  })
})

test_that("constraint bijections delegate cleanly to jaba.ir 0.6.0", {
  for (sup in list(c(-Inf, Inf), c(0, Inf), c(-Inf, 3), c(-2, 5))) {
    u <- c(-12, -1.5, 0, 2.3, 15)
    x <- from_free(u, sup)
    expect_equal(x, jaba.ir::ir_from_free(u, sup))
    expect_equal(to_free(x, sup), jaba.ir::ir_to_free(x, sup))
    expect_equal(log_jacobian(u, sup), jaba.ir::ir_log_jacobian(u, sup))
    expect_equal(in_open_support(x, sup), jaba.ir::ir_in_open_support(x, sup))
  }
})

test_that("3-backend ML parity holds across jaba.cond, jaba, and jaba.torch on jaba.ir 0.6.0", {
  skip_if_not_installed("jaba")
  skip_if_not_installed("jaba.torch")
  set.seed(101)
  N <- 40L
  J <- 4L
  th <- stats::rnorm(N)
  b_true <- c(-1.1, -0.3, 0.4, 1.0)
  person <- rep(seq_len(N), each = J)
  item <- rep(seq_len(J), times = N)
  y <- stats::rbinom(N * J, 1L, stats::plogis(th[person] - b_true[item]))
  dat <- list(N = N, J = J, person = person, item = item, y = y)
  m <- jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 21)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  f_cond <- cond_ecm(cond_model(m, dat), prior = "ml", n_nodes = 21)
  f_rtmb <- jaba::jaba(m, data = dat, method = "ml", silent = TRUE)
  # jaba.torch 的 ML 入口是 jaba_fit(method = "mml")，回傳 lumos_fit，估計值在 $par（torch tensor）
  f_torch <- jaba.torch::jaba_fit(m, data = dat, method = "mml", se = FALSE, checks = FALSE)
  b_cond <- as.numeric(f_cond$values$b)
  b_rtmb <- as.numeric(jaba::jaba_values(f_rtmb)$b)
  b_torch <- as.numeric(f_torch$par$b$cpu())
  expect_lt(max(abs(b_cond - b_rtmb)), 5e-4)
  expect_lt(max(abs(b_cond - b_torch)), 5e-4)
})

test_that("ordered() unconstrained bijection gives finite SE and exact EM-identity gradient even for tight cutpoints (< 2h)", {
  set.seed(77)
  N <- 60L
  J <- 2L
  person <- rep(seq_len(N), each = J)
  item <- rep(seq_len(J), times = N)
  th <- stats::rnorm(N)
  # Item 1 has two very close cutpoints (gap ~ 2e-4 << 2 * h = 2e-3)
  kap_true <- matrix(c(-0.0001, 0.0001, -0.8, 0.8), nrow = 2, byrow = TRUE)
  p1 <- stats::plogis(kap_true[item, 1] - th[person])
  p2 <- stats::plogis(kap_true[item, 2] - th[person]) - p1
  p3 <- 1 - stats::plogis(kap_true[item, 2] - th[person])
  probs <- cbind(p1, p2, p3)
  y <- vapply(seq_len(N * J), \(r) sample.int(3L, 1L, prob = pmax(probs[r, ], 1e-12)), integer(1))
  # Force at least 1 category-2 observation on item 1, or test directly at tight cutpoint values
  dat <- list(N = N, J = J, person = person, item = item, y = y)
  m_grm <- jaba.ir::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    kap ~ normal(0, 2, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N) |> quadrature(points = 11)
    y ~ ordered_logistic(a[item] * theta[person], kap[item, ], observed = TRUE)
  })
  cm <- cond_model(m_grm, dat)
  fit <- cond_ecm(cm, prior = "map", n_nodes = 11)
  # Place item 1 cutpoints closer than 2 * h (gap = 2e-4, h = 1e-3) and verify cond_se & marginal_frame grad
  fit_tight <- fit
  fit_tight$values$kap[1, ] <- c(0.0, 2e-4)
  se_res <- expect_no_warning(cond_se(fit_tight, method = "hessian", h = 1e-3))
  expect_true(all(is.finite(se_res$se$kap)))
  expect_true(all(se_res$se$kap > 0))

  # Verify marginal_frame EM-identity gradient with Jacobian matches finite-difference lp(v) on ordered_tr
  plan <- fit_tight$plan
  setup <- fit_tight$setup
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit_tight$values
  mf <- jaba.cond:::marginal_frame(cm, setup, plan[setup$params], fit_tight$values, with_jacobian = TRUE)
  g_em <- mf$grad(mf$u0, h = 1e-5)
  eps <- 1e-5
  g_fd <- vapply(seq_len(mf$p), \(i) {
    ep <- replace(numeric(mf$p), i, eps)
    (mf$lp(mf$u0 + ep)$value - mf$lp(mf$u0 - ep)$value) / (2 * eps)
  }, numeric(1))
  expect_equal(g_em, g_fd, tolerance = 1e-5)
})

test_that("collapse_patterns, is_prob_identity, is_mvn_affine, and is_mvn_mean_affine use zero jitter_values()", {
  orig_jitter <- jaba.cond:::jitter_values
  local({
    testthat::local_mocked_bindings(
      jitter_values = function(...) {
        callers <- vapply(sys.calls(), \(cl) if (is.name(cl[[1L]])) as.character(cl[[1L]]) else "", character(1))
        if ("expr_entry" %in% callers) return(orig_jitter(...))
        forbidden <- intersect(callers, c(
          "collapse_patterns", "row_score", "is_prob_identity",
          "is_mvn_affine", "is_mvn_mean_affine"
        ))
        if (length(forbidden) > 0L) {
          stop(sprintf("jitter_values() called by: %s", paste(forbidden, collapse = " -> ")))
        }
        orig_jitter(...)
      },
      .package = "jaba.cond"
    )

    # 1. collapse_patterns on Rasch
    dat_r <- list(N = 20L, J = 3L, person = rep(1:20, each = 3L), item = rep(1:3, times = 20L),
                  y = rep_len(c(0L, 1L, 1L, 0L, 1L, 0L), 60L))
    m_r <- jaba.ir::jaba_model({
      b ~ normal(0, 2, dim = J)
      theta ~ normal(0, 1, dim = N) |> quadrature(points = 9)
      y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    })
    f_r <- cond_ecm(cond_model(m_r, dat_r), collapse = TRUE)
    expect_true(!is.null(f_r$collapse))

    # 2. Beta conjugate block (is_prob_identity)
    m_beta <- jaba.ir::jaba_model({
      p ~ beta(2, 2, dim = J)
      y ~ bernoulli(p = p[item], observed = TRUE)
    })
    pl_beta <- cond_plan(cond_model(m_beta, dat_r))
    expect_equal(pl_beta$p$update, "beta")

    # 3. 2D multi_normal + mvn_mean_children (is_mvn_affine + is_mvn_mean_affine)
    dat_m <- c(dat_r, list(P0 = diag(2), z_mvn = seq(-1, 1, length.out = 60L)))
    m_mvn <- jaba.ir::jaba_model({
      mu ~ normal(0, 2, dim = 2)
      eta ~ multi_normal(mu, prec = P0, dim = N) |> quadrature(points = 5)
      z_mvn ~ normal(eta[person, 1] + 0.5 * eta[person, 2], 1, observed = TRUE)
    })
    pl_mvn <- cond_plan(cond_model(m_mvn, dat_m))
    expect_equal(pl_mvn$eta$update, "mvnormal")
    expect_equal(pl_mvn$mu$update, "normal")
  })
})
