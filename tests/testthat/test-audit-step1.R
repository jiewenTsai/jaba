# Step 1 audit regression tests: Engine B, C++ numerics, Gibbs, CML, ECM, marginal grid

test_that("rowreduce cache distinguishes sum vs prod, dinvgamma guards x <= 0, and inline_determ skips call heads", {
  m_sum <- jaba.ir::jaba_model({
    x ~ normal(0, 1, dim = c(2, 3))
    s <- sum(x[idx, ])
    y ~ normal(s, 1, observed = TRUE)
  })
  m_prod <- jaba.ir::jaba_model({
    x ~ normal(0, 1, dim = c(2, 3))
    s <- prod(x[idx, ])
    y ~ normal(s, 1, observed = TRUE)
  })
  dat <- list(y = c(1.0, -0.5), idx = 1:2)
  cm_s <- cond_model(m_sum, dat)
  cm_p <- cond_model(m_prod, dat)
  v_s <- cm_s$values
  v_p <- cm_p$values
  X <- matrix(c(2, 3, 4, -1, 2, 5), 2, 3)
  v_s$x <- X
  v_p$x <- X
  expect_equal(decl_loglik(cm_s, 2, v_s), stats::dnorm(dat$y, rowSums(X), 1, log = TRUE))
  expect_equal(decl_loglik(cm_p, 2, v_p), stats::dnorm(dat$y, apply(X, 1, prod), 1, log = TRUE))

  # dinvgamma at x <= 0 returns -Inf / 0 (not NaN / 1)
  m_ig <- jaba.ir::jaba_model({
    s2 ~ inv_gamma(2, 1)
    y ~ normal(0, sqrt(s2), observed = TRUE)
  })
  cm_ig <- cond_model(m_ig, list(y = c(0.2, -0.4, 0.7)))
  v_neg <- cm_ig$values
  v_neg$s2[] <- -0.5
  expect_equal(decl_loglik(cm_ig, 1, v_neg), -Inf)
  expect_equal(dist_entry("dinvgamma")$cdf(c(-1, 0), list(shape = 2, rate = 1)), c(0, 0))
  expect_equal(dist_entry("dinvgamma")$cdf_log(c(-1, 0), list(shape = 2, rate = 1), TRUE), c(-Inf, -Inf))

  # deterministic variable named `c` does not corrupt call heads, and continuous weights are not switch_links
  m_det <- jaba.ir::jaba_model({
    a ~ normal(0, 1)
    b ~ normal(0, 1)
    c <- a + 0.5
    p <- 0.3 * plogis(c) + 0.7 * plogis(b)
    y ~ bernoulli(p = p, dim = 4, observed = TRUE)
  })
  cm_det <- cond_model(m_det, list(y = c(1L, 0L, 1L, 1L)))
  expect_equal(length(cm_det$switches), 0L)
  expect_true(all(is.finite(cond_check_conditionals(cm_det))))
  expect_lt(max(cond_check_conditionals(cm_det)), 1e-10)
})

test_that("block_support intersects bounds, 1D/positive ordered() stays ordered, and MH boundary/fixed elements are safe", {
  m_sup <- jaba.ir::jaba_model({
    a ~ lognormal(0, 1, upper = 5)
    lo ~ normal(-2, 0.5)
    b ~ normal(0, 1, lower = lo)
    y ~ normal(a + b + 0 * lo, 1, observed = TRUE)
  })
  cm_sup <- cond_model(m_sup, list(y = c(1.2, 0.8, 1.5, 0.9)))
  pl_sup <- cond_plan(cm_sup)
  expect_equal(pl_sup$a$support, c(0, 5))
  expect_equal(pl_sup$b$support, c(-Inf, Inf))

  # 1D and positive-support ordered() vector
  m_ord <- jaba.ir::jaba_model({
    c ~ lognormal(0, 0.5, dim = 3) |> ordered()
    y ~ normal(c[g], 0.5, observed = TRUE)
  })
  cm_ord <- cond_model(m_ord, list(y = c(0.4, 0.5, 1.1, 1.3, 2.5, 2.7), g = c(1L, 1L, 2L, 2L, 3L, 3L)))
  expect_true(all(cm_ord$values$c > 0) && all(diff(cm_ord$values$c) > 0))
  pl_ord <- cond_plan(cm_ord)
  expect_equal(pl_ord$c$update, "mh")
  expect_lt(max(cond_check_conditionals(cm_ord, pl_ord)), 1e-10)
  set.seed(42)
  fit_ord <- cond_gibbs(cm_ord, pl_ord, n_iter = 40, n_burn = 20, moves = FALSE)
  expect_true(all(fit_ord$draws[, "c[1]"] > 0))
  expect_true(all(fit_ord$draws[, "c[1]"] < fit_ord$draws[, "c[2]"]))
  expect_true(all(fit_ord$draws[, "c[2]"] < fit_ord$draws[, "c[3]"]))

  # fix() on exact boundary of [0, 1] does not produce NaN in mh_step, and floating-point boundary collapse is rejected
  m_fix <- jaba.ir::jaba_model({
    p ~ uniform(0, 1, dim = 2) |> fix(fixp)
    x ~ uniform(100, 200)
    y ~ bernoulli(p = 0.2 + 0.6 * p[idx] + 0 * x, observed = TRUE)
  })
  cm_fix <- cond_model(m_fix, list(y = c(0L, 1L, 1L, 0L), idx = c(1L, 1L, 2L, 2L), fixp = c(0, NA)))
  pl_fix <- cond_plan(cm_fix)
  expect_false(in_open_support(from_free(-500, c(100, 200)), c(100, 200)))
  set.seed(7)
  fit_fix <- cond_gibbs(cm_fix, pl_fix, n_iter = 30, n_burn = 20, mh = "rw", moves = FALSE)
  expect_true(all(fit_fix$draws[, "p[1]"] == 0))
  expect_true(all(is.finite(fit_fix$draws)))
  expect_gt(length(unique(fit_fix$draws[, "p[2]"])), 3L)
})

test_that("coupled 1D discrete block preserves multi-element row likelihood and Engine B detects dropped children", {
  m_pair <- jaba.ir::jaba_model({
    z ~ bernoulli(p = 0.5, dim = 3)
    y ~ bernoulli(logit = 2.5 * (z[i1] == z[i2]) - 0.5, observed = TRUE)
  })
  dat <- list(y = c(1L, 1L), i1 = 1:2, i2 = 2:3)
  cm <- cond_model(m_pair, dat)
  pl <- cond_plan(cm)
  expect_true(isTRUE(pl$z$coupled))
  expect_lt(max(cond_check_conditionals(cm, pl)), 1e-11)

  # Exact posterior over all 8 states of z in {0, 1}^3
  grid <- as.matrix(expand.grid(z1 = 0:1, z2 = 0:1, z3 = 0:1))
  lp <- apply(grid, 1, \(z) {
    v <- cm$values
    v$z[] <- z
    full_logjoint(cm, v)
  })
  w <- exp(lp - max(lp))
  w <- w / sum(w)
  p_all_same <- sum(w[grid[, 1] == grid[, 2] & grid[, 2] == grid[, 3]])
  set.seed(99)
  fit <- cond_gibbs(cm, pl, n_iter = 1500, n_burn = 300, moves = FALSE)
  emp_same <- mean(fit$draws[, 1] == fit$draws[, 2] & fit$draws[, 2] == fit$draws[, 3])
  expect_lt(abs(emp_same - p_all_same), 0.05)

  # Engine B actively catches a dropped child in plan
  m_two <- jaba.ir::jaba_model({
    b ~ normal(0, 1)
    y1 ~ normal(b, 1, observed = TRUE)
    y2 ~ normal(2 * b, 1, observed = TRUE)
  })
  cm2 <- cond_model(m_two, list(y1 = 0.5, y2 = -1.2))
  pl2 <- cond_plan(cm2)
  expect_lt(max(cond_check_conditionals(cm2, pl2)), 1e-11)
  bad_pl <- pl2
  bad_pl$b$children <- bad_pl$b$children[1]
  expect_gt(max(cond_check_conditionals(cm2, bad_pl)), 0.1)
})

test_that("extreme ordinal logits, w = 0 quadrature weights, 1xL shared step disc, and extreme probit tails produce no NaN", {
  # Extreme GRM cutpoints / logits
  m_grm <- jaba.ir::jaba_model({
    theta ~ normal(0, 1, dim = 2) |> quadrature()
    a ~ lognormal(0, 0.5, dim = 2)
    cc ~ normal(0, 2, dim = c(2, 2)) |> ordered(axis = 2)
    y ~ ordered_logistic(eta = a[item] * theta[person], cutpoints = cc[item, ], observed = TRUE)
  })
  dat <- list(y = c(1L, 3L, 2L, 1L), person = c(1L, 1L, 2L, 2L), item = c(1L, 2L, 1L, 2L))
  cm <- cond_model(m_grm, dat)
  pl <- cond_plan(cm)
  setup <- ecm_setup(cm, pl, "map", n_nodes = 11)
  setup$stack_cache <- new.env(parent = emptyenv())
  vals <- cm$values
  vals$cc <- matrix(c(-900, 900, -1, 1), 2, 2, byrow = TRUE)
  vals$a <- c(1.5, 50)
  obj <- ecm_objective(cm, setup, vals)
  expect_false(any(is.nan(obj$weights)))
  W_zero <- matrix(0, 2, 11)
  W_zero[, 6] <- 1
  wl <- affine_loglik(cm, setup, setup$latent_decls[1], vals, setup$latent_children[[1]]$elem, W = W_zero)
  expect_true(all(is.finite(wl)))

  # 2PPCM with 1xL shared step discrimination matrix in C++ kernels (.ordinal_loglik_nodes & .affine_loglik)
  y_tp <- c(1, 2, 3, 2, 1, 3, 2, 2)
  eta_tp <- matrix(seq(-1.5, 1.5, length.out = 24), 8, 3)
  cut_tp <- matrix(c(-0.6, 0.7), 8, 2, byrow = TRUE)
  disc_1xL <- matrix(c(0.8, 1.4), 1, 2)
  disc_nxL <- matrix(disc_1xL, 8, 2, byrow = TRUE)
  expect_equal(.ordinal_loglik_nodes(1L, eta_tp, cut_tp, disc_1xL, y_tp),
    .ordinal_loglik_nodes(1L, eta_tp, cut_tp, disc_nxL, y_tp), tolerance = 1e-12)
  T_nodes <- array(c(-1, 0, 1), c(1L, 3L, 1L))
  unit_tp <- as.integer(rep(1:4, each = 2))
  expect_equal(
    .affine_loglik(3L, y_tp, numeric(8), matrix(1, 8, 1), unit_tp, T_nodes, numeric(0), numeric(0), 1L, cut_tp, disc_1xL, matrix(0, 0, 0), 4L, numeric(0)),
    .affine_loglik(3L, y_tp, numeric(8), matrix(1, 8, 1), unit_tp, T_nodes, numeric(0), numeric(0), 1L, cut_tp, disc_nxL, matrix(0, 0, 0), 4L, numeric(0)),
    tolerance = 1e-12
  )

  # Extreme probit tail in .affine_normal_part
  m_prob <- jaba.ir::jaba_model({
    theta ~ normal(0, 1, dim = 3) |> quadrature()
    b ~ normal(0, 2, dim = 2)
    y ~ bernoulli(probit = theta[person] - b[item], observed = TRUE)
  })
  dat_pr <- list(y = c(1L, 0L, 1L, 1L, 0L, 0L), person = rep(1:3, each = 2), item = rep(1:2, 3))
  cm_pr <- cond_model(m_prob, dat_pr)
  pl_pr <- cond_plan(cm_pr)
  s_pr <- ecm_setup(cm_pr, pl_pr, "map", n_nodes = 9)
  s_pr$stack_cache <- new.env(parent = emptyenv())
  v_pr <- cm_pr$values
  v_pr$b <- c(60, -60)
  o_pr <- ecm_objective(cm_pr, s_pr, v_pr)
  v_next <- cm_normal(cm_pr, s_pr, pl_pr$b, v_pr, o_pr$weights)
  expect_true(all(is.finite(v_next$b)))
})

test_that("cml_setup rejects 2PL initialized at slope 1 and supports LLTM with duplicate design rows", {
  m_2pl <- jaba.ir::jaba_model({
    a ~ lognormal(0, 0.3, dim = 3)
    b ~ normal(0, 2, dim = 3) |> fix(fixb)
    theta ~ normal(0, 1, dim = 10)
    y ~ bernoulli(logit = a[item] * theta[person] - b[item], observed = TRUE)
  })
  dat_2pl <- list(y = rep(c(0L, 1L), 15), person = rep(1:10, 3), item = rep(1:3, each = 10), fixb = c(0, NA, NA))
  expect_error(cond_model(m_2pl, dat_2pl, cml = "theta"), "slope 1")

  # LLTM where items 1 and 2 have identical design row
  m_lltm <- jaba.ir::jaba_model({
    beta ~ normal(0, 2, dim = 2) |> fix(fixbeta)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - (W[item, 1] * beta[1] + W[item, 2] * beta[2]), observed = TRUE)
  })
  set.seed(12)
  N <- 60
  W <- matrix(c(1, 0,  1, 0,  0, 1), 3, 2, byrow = TRUE)
  th <- stats::rnorm(N)
  b_true <- as.vector(W %*% c(0, 0.8))
  person <- rep(1:N, 3)
  item <- rep(1:3, each = N)
  y <- as.integer(stats::runif(N * 3) < stats::plogis(th[person] - b_true[item]))
  cm_lltm <- cond_model(m_lltm, list(y = y, person = person, item = item, W = W, N = N, fixbeta = c(0, NA)), cml = "theta")
  expect_equal(cm_lltm$cml$J, 3L)
  fit_lltm <- cond_ecm(cm_lltm, prior = "ml")
  expect_true(fit_lltm$converged)
  expect_true(is.finite(fit_lltm$values$beta[2]))
})

test_that("ECM aligns ML hierarchical objective, escapes NRM a=0 saddle, avoids Jacobian bias, and handles adaptive 2D GRM", {
  # Hierarchical prior under prior = "ml": hyperpriors must not move or break monotonicity
  m_hier <- jaba.ir::jaba_model({
    mu_b ~ normal(0, 2)
    tau_b ~ gamma(2, 1)
    b ~ normal(mu_b, 1 / sqrt(tau_b), dim = 4)
    theta ~ normal(0, 1, dim = 40) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  set.seed(5)
  th <- stats::rnorm(40)
  b0 <- c(-1, -0.3, 0.4, 1.1)
  dat_h <- list(
    y = as.integer(stats::runif(160) < stats::plogis(rep(th, 4) - rep(b0, each = 40))),
    person = rep(1:40, 4), item = rep(1:4, each = 40)
  )
  cm_h <- cond_model(m_hier, dat_h)
  fit_h <- cond_ecm(cm_h, prior = "ml", accelerate = FALSE, max_iter = 30, saddle = FALSE)
  expect_true(all(diff(fit_h$objective) >= -1e-10))
  expect_equal(fit_h$values$mu_b, cm_h$values$mu_b)
  expect_equal(fit_h$values$tau_b, cm_h$values$tau_b)

  # Positive bounded parameter at true MAP mode: ecm_downhill must not trigger false Jacobian saddle
  m_pos <- jaba.ir::jaba_model({
    a ~ lognormal(0, 0.5, dim = 3)
    b ~ normal(0, 2, dim = 3)
    theta ~ normal(0, 1, dim = 50) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  set.seed(19)
  th2 <- stats::rnorm(50)
  dat_p <- list(
    y = as.integer(stats::runif(150) < stats::plogis(rep(c(0.8, 1.2, 1.5), each = 50) * (rep(th2, 3) - rep(c(-0.5, 0, 0.6), each = 50)))),
    person = rep(1:50, 3), item = rep(1:3, each = 50)
  )
  cm_p <- cond_model(m_pos, dat_p)
  fit_p <- cond_ecm(cm_p, prior = "map", saddle = FALSE)
  expect_null(ecm_downhill(fit_p))

  # NRM starting from sl = 0: cat_affine_deps detects `sl` in Z1 via jittered probe
  d_nrm <- sim_poly(N = 40, J = 3, K = 3, type = "tppcm", seed = 23)
  cm_nrm <- cond_model(model_nrm, d_nrm)
  init_zero <- cm_nrm$values
  init_zero$sl[] <- 0
  fit_nrm <- cond_ecm(cm_nrm, prior = "map", init = init_zero, max_iter = 60, n_nodes = 11)
  expect_gt(max(abs(fit_nrm$values$sl)), 0.2)

  # 2D GRM with estimated covariance (adaptive quadrature routes to adapt_setup_numeric)
  m_2dgrm <- jaba.ir::jaba_model({
    Sigma ~ inv_wishart(nu = 4, Sigma = S0)
    theta ~ multi_normal(mu0, cov = Sigma, dim = 25) |> quadrature()
    cc ~ normal(0, 1.5, dim = c(4, 2)) |> ordered(axis = 2)
    y ~ ordered_logistic(eta = theta[person, dim_of[item]], cutpoints = cc[item, ], observed = TRUE)
  })
  set.seed(31)
  th2d <- matrix(stats::rnorm(50), 25, 2)
  it4 <- rep(1:4, each = 25)
  pe4 <- rep(1:25, 4)
  dim_of <- c(1L, 1L, 2L, 2L)
  y4 <- vapply(1:100, \(r) {
    eta <- th2d[pe4[r], dim_of[it4[r]]]
    1L + (eta > -0.5) + (eta > 0.6)
  }, integer(1))
  cm_2d <- cond_model(m_2dgrm, list(y = y4, person = pe4, item = it4, dim_of = dim_of,
    mu0 = c(0, 0), S0 = diag(2)))
  fit_2d <- cond_ecm(cm_2d, prior = "map", n_nodes = 5, max_iter = 15, max_phases = 2, saddle = FALSE)
  expect_true(fit_2d$adaptive)
  expect_true(all(is.finite(fit_2d$values$Sigma)))
})

test_that("gibbs_grid rejects enumerate(), handles 1 response pattern, and cond_scores / cond_se / cond_fit handle edge cases", {
  # gibbs_grid rejects enumerate()
  m_enum <- jaba.ir::jaba_model({
    z ~ bernoulli(p = 0.5, dim = 10) |> enumerate()
    p ~ beta(2, 2, dim = 2)
    y ~ bernoulli(p = p[z[person] + 1], observed = TRUE)
  })
  cm_en <- cond_model(m_enum, list(y = rep(0:1, 10), person = rep(1:10, 2)))
  # 先跑的 ECM 從等類別的起始值出發，會發「classes are identical」的警告，這裡只看錯誤訊息
  expect_error(suppressWarnings(cond_gibbs(cm_en, collapse = TRUE, n_iter = 5, n_burn = 5)), "enumerate")

  # gibbs_grid with a single collapsed response pattern (all persons identical)
  m_1pat <- jaba.ir::jaba_model({
    b ~ normal(0, 1, dim = 2)
    theta ~ normal(0, 1, dim = 6) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  dat_1pat <- list(y = rep(c(1L, 0L), each = 6), person = rep(1:6, 2), item = rep(1:2, each = 6))
  cm_1pat <- cond_model(m_1pat, dat_1pat)
  set.seed(17)
  fg <- cond_gibbs(cm_1pat, collapse = TRUE, n_iter = 15, n_burn = 15, n_nodes = 9, n_weights = 0)
  expect_equal(length(fg$eap), 6L)
  expect_equal(length(fg$psd), 6L)
  expect_null(fg$proposal)

  # cond_fit(collapse = TRUE) forwards init and n_weights = 0
  s_col <- cond_setup(cm_1pat, "gibbs", collapse = TRUE, init = list(b = c(-0.4, 0.4)), n_weights = 0, n_nodes = 9)
  expect_equal(nrow(cond_steps(s_col)), 1L)
  fc <- cond_fit(s_col, n_iter = 10, n_burn = 10)
  expect_null(fc$proposal)

  # cond_scores handles extreme probit items (p == 0 and I == 0 in tail) and 1D multiple-group joint setup
  m_mg <- jaba.ir::jaba_model({
    mu ~ normal(0, 1, dim = 2) |> fix(fixmu)
    b ~ normal(0, 2, dim = 3)
    theta ~ normal(mu[grp], 1, dim = 10) |> quadrature()
    y ~ bernoulli(probit = 8 * (theta[person] - b[item]), observed = TRUE)
  })
  dat_mg <- list(
    y = c(rep(1L, 3), rep(0L, 3), rep(c(1L, 0L), 12)),
    person = rep(1:10, each = 3), item = rep(1:3, 10), grp = rep(1:2, each = 5),
    fixmu = c(0, NA)
  )
  cm_mg <- cond_model(m_mg, dat_mg)
  fit_mg <- cond_ecm(cm_mg, prior = "map", n_nodes = 11, max_iter = 20, saddle = FALSE)
  for (mth in c("eap", "map", "wle", "jeffreys")) {
    sc <- cond_scores(fit_mg, method = mth)
    expect_equal(nrow(sc), 10L)
  }

  # cond_se handles p == 0 (all fixed) and p == 1 without seq_len(-1) crash
  m_p0 <- jaba.ir::jaba_model({
    b ~ normal(0, 1, dim = 2) |> fix(fixb)
    theta ~ normal(0, 1, dim = 8) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  cm_p0 <- cond_model(m_p0, list(y = rep(0:1, 8), person = rep(1:8, 2), item = rep(1:2, each = 8), fixb = c(0, 0.5)))
  fit_p0 <- cond_ecm(cm_p0, prior = "map", saddle = FALSE)
  se_p0 <- cond_se(fit_p0)
  expect_true(all(is.na(se_p0$se$b)))

  cm_p1 <- cond_model(m_p0, list(y = rep(0:1, 8), person = rep(1:8, 2), item = rep(1:2, each = 8), fixb = c(0, NA)))
  fit_p1 <- cond_ecm(cm_p1, prior = "map", saddle = FALSE)
  se_p1 <- cond_se(fit_p1)
  expect_true(is.na(se_p1$se$b[1]) && is.finite(se_p1$se$b[2]))
})
