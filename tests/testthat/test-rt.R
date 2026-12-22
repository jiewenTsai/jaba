# 反應時間、testlet、條件相依、設限、MNLFA、rank-1 TPPCM：盤點 birt、birtRcpp、tppcm 後補的模型。
# ECM 的參考值：birtRcpp（有裝時），或測試裡另外寫的梯形積分（引擎 B）

sim_joint <- function(N = 200, J = 6, seed = 101) {
  set.seed(seed)
  x <- rnorm(N)
  theta <- rnorm(N)
  zeta <- 0.3 * theta + rnorm(N, 0, 0.5)
  a <- runif(J, 0.8, 1.5)
  b <- rnorm(J, 0, 0.5)
  lam <- rnorm(J, 3, 0.3)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  list(N = N, J = J, person = person, item = item, x = x,
    y = rbinom(N * J, 1, plogis(a[item] * (theta[person] - b[item]))),
    lt = rnorm(N * J, lam[item] - zeta[person], 0.5))
}

pick <- function(d, ...) d[c("N", "J", "person", "item", ...)]
last <- function(fit) utils::tail(fit$objective, 1)

# 每人的對數概似 f(節點) 對標準常態積分：等距格點
log_int <- function(f, z = seq(-8, 8, length.out = 401)) {
  L <- vapply(z, \(q) f(q) + dnorm(q, log = TRUE), numeric(length(f(0))))
  m <- apply(L, 1, max)
  sum(m + log(rowSums(exp(L - m)) * (z[2] - z[1])))
}

m_joint <- list(
  null = jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 2, dim = J)
    lam ~ normal(3, 2, dim = J)
    s2 ~ inv_gamma(2, 0.5, dim = J)
    cc ~ normal(0, 1)
    v ~ inv_gamma(2, 0.5)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    zeta ~ normal(cc * theta, sqrt(v), dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
    lt ~ normal(lam[item] - zeta[person], sqrt(s2[item]), observed = TRUE)
  }),
  latreg = jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 2, dim = J)
    lam ~ normal(3, 2, dim = J)
    s2 ~ inv_gamma(2, 0.5, dim = J)
    cc ~ normal(0, 1)
    v ~ inv_gamma(2, 0.5)
    b1 ~ normal(0, 1)
    b2 ~ normal(0, 1)
    theta ~ normal(b1 * x, 1, dim = N) |> quadrature()
    zeta ~ normal(b2 * x + cc * theta, sqrt(v), dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
    lt ~ normal(lam[item] - zeta[person], sqrt(s2[item]), observed = TRUE)
  }),
  cross = jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 2, dim = J)
    lam ~ normal(3, 2, dim = J)
    s2 ~ inv_gamma(2, 0.5, dim = J)
    rho ~ normal(0, 1, dim = J)
    v ~ inv_gamma(2, 0.5)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    zeta ~ normal(0, sqrt(v), dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
    lt ~ normal(lam[item] - zeta[person] - rho[item] * theta[person], sqrt(s2[item]), observed = TRUE)
  })
)

test_that("joint response time models match birtRcpp", {
  skip_if_not_installed("birtRcpp")
  B <- asNamespace("birtRcpp")
  for (w in names(m_joint)) {
    set.seed(11)
    cond <- B$set_cond(n_subj = 200, n_item = 6, n_feat = 1)
    sim <- B$sim_data(cond, B$sim_para(cond, w), w)
    ref <- suppressWarnings(B$ecm(sim, model = w))
    d <- list(N = 200, J = 6, person = rep(1:200, 6), item = rep(1:6, each = 200), y = c(sim$Y), lt = c(sim$log_t))
    if (w == "latreg") d$x <- c(sim$X)
    fit <- cond_ecm(cond_model(m_joint[[w]], d), prior = "ml", n_nodes = 21, tol = 1e-9)
    expect_true(fit$converged)
    expect_close(last(fit), as.numeric(logLik(ref)), 1e-3)
  }
})

test_that("the cross model finds all four moves and passes the Geweke test", {
  cm <- cond_model(m_joint$cross, pick(sim_joint(N = 30, J = 3), "y", "lt"))
  err <- cond_check_mixing(cm)
  expect_true(all(c("shift(theta)", "scale(theta)", "shift(zeta)", "shear(zeta, theta)") %in% names(err)))
  expect_lt(max(err), 1e-7)
  skip_on_cran()
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 0.5, dim = J, lower = 0)
    lam ~ normal(0, 1, dim = J)
    rho ~ normal(0, 0.7, dim = J)
    theta ~ normal(0, 1, dim = N)
    zeta ~ normal(0, 0.8, dim = N)
    y ~ bernoulli(logit = a[item] * theta[person], observed = TRUE)
    lt ~ normal(lam[item] - zeta[person] - rho[item] * theta[person], 1, observed = TRUE)
  })
  set.seed(12)
  res <- cond_geweke(cond_model(m, pick(sim_joint(N = 12, J = 2), "y", "lt")), n_iter = 20000, n_forward = 20000)
  expect_lt(max(abs(res$z)), z_max)
})

test_that("the testlet model matches direct integration and samples its variances", {
  d <- c(pick(sim_joint(N = 300), "y"), list(D = 2, testlet = rep(1:2, each = 3)))
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 2, dim = J)
    sd_t ~ normal(0, 1, dim = D, lower = 0)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    gam ~ normal(0, 1, dim = c(N, D)) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item] - sd_t[testlet[item]] * gam[person, testlet[item]]),
      observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, d), n_nodes = 21)
  v <- fit$values
  Y <- matrix(d$y, d$N)
  z <- seq(-6, 6, length.out = 61)
  lz <- dnorm(z, log = TRUE) + log(z[2] - z[1])
  group <- function(th, t) {
    items <- which(d$testlet == t)
    L <- vapply(z, \(g) rowSums(vapply(items, \(j) plogis((2 * Y[, j] - 1) * v$a[j] * (th - v$b[j] - v$sd_t[t] * g),
      log.p = TRUE), numeric(d$N))), numeric(d$N))
    log(rowSums(exp(sweep(L, 2, lz, "+"))))
  }
  ref <- log_int(\(th) group(th, 1) + group(th, 2), z)
  prior <- sum(dnorm(v$a, 1, 1, log = TRUE) - pnorm(1, log.p = TRUE)) + sum(dnorm(v$b, 0, 2, log = TRUE)) +
    sum(dnorm(v$sd_t, log = TRUE) + log(2))
  expect_close(last(fit), ref + prior, 1e-3)

  # 變異數寫法：gam 的標準差依 testlet（具名軸）
  mg <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 2, dim = J)
    s2 ~ inv_gamma(2, 0.5, dim = c(d = D))
    theta ~ normal(0, 1, dim = N)
    gam ~ normal(0, sqrt(s2), dim = c(p = N, d = D))
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item] - gam[person, testlet[item]]), observed = TRUE)
  })
  cm <- cond_model(mg, d)
  plan <- cond_plan(cm)
  expect_false("mh" %in% vapply(plan, `[[`, "", "update"))
  expect_lt(max(cond_check_conditionals(cm, plan)), tol_constant_spread)
})

test_that("residual time in the response model (conditional dependence) is conjugate throughout", {
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    b ~ normal(0, 2, dim = J)
    lam ~ normal(3, 2, dim = J)
    s2 ~ inv_gamma(2, 0.5, dim = J)
    phi ~ normal(0, 1, dim = J)
    cc ~ normal(0, 1)
    v ~ inv_gamma(2, 0.5)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    zeta ~ normal(cc * theta, sqrt(v), dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]) + phi[item] * (lt - lam[item] + zeta[person]),
      observed = TRUE)
    lt ~ normal(lam[item] - zeta[person], sqrt(s2[item]), observed = TRUE)
  })
  cm <- cond_model(m, pick(sim_joint(), "y", "lt"))
  plan <- cond_plan(cm)
  expect_false("mh" %in% vapply(plan, `[[`, "", "update"))
  expect_lt(max(cond_check_conditionals(cm, plan)), tol_constant_spread)
  fit <- cond_ecm(cm, plan, prior = "ml")
  ck <- cond_check_ecm(fit)
  expect_true(fit$converged)
  expect_lt(ck$optim_gain, 1e-5)
})

test_that("right-censored log times enter as a probit term", {
  d <- pick(sim_joint(), "lt")
  lim <- 3.6
  o <- d$lt < lim
  dd <- list(N = d$N, J = d$J, lim = lim, lt_o = d$lt[o], item_o = d$item[o], person_o = d$person[o],
    one = rep(1, sum(!o)), item_c = d$item[!o], person_c = d$person[!o])
  m <- jaba.ir::jaba_model({
    lam ~ normal(3, 2, dim = J)
    s ~ gamma(2, 4, dim = J)
    v ~ inv_gamma(2, 0.5)
    zeta ~ normal(0, sqrt(v), dim = N) |> quadrature()
    lt_o ~ normal(lam[item_o] - zeta[person_o], s[item_o], observed = TRUE)
    one ~ bernoulli(probit = (lam[item_c] - zeta[person_c] - lim) / s[item_c], observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, dd), prior = "ml", tol = 1e-9)
  v <- fit$values
  LT <- matrix(d$lt, d$N)
  ref <- log_int(\(z) rowSums(vapply(seq_len(d$J), \(j) {
    mu <- v$lam[j] - sqrt(c(v$v)) * z
    ifelse(LT[, j] < lim, dnorm(LT[, j], mu, v$s[j], log = TRUE), pnorm(lim, mu, v$s[j], lower.tail = FALSE, log.p = TRUE))
  }, numeric(d$N))))
  expect_close(last(fit), ref, 1e-3)
  expect_lt(cond_check_ecm(fit)$optim_gain, 1e-5)
})

test_that("MNLFA: item parameters and the latent moments moderated by a covariate", {
  d <- pick(sim_joint(N = 400), "y", "x")
  m <- jaba.ir::jaba_model({
    a0 ~ normal(0, 0.5, dim = J)
    b0 ~ normal(0, 2, dim = J)
    b1 ~ normal(0, 1, dim = J) |> fix(anchor)
    m1 ~ normal(0, 1)
    v1 ~ normal(0, 0.5)
    theta ~ normal(m1 * x, exp(v1 * x), dim = N) |> quadrature()
    y ~ bernoulli(logit = exp(a0[item]) * theta[person] - b0[item] - b1[item] * x[person], observed = TRUE)
  })
  d$anchor <- c(0, 0, 0, NA, NA, NA)
  fit <- cond_ecm(cond_model(m, d), prior = "ml", tol = 1e-9)
  v <- fit$values
  Y <- matrix(d$y, d$N)
  ref <- log_int(\(z) {
    th <- c(v$m1) * d$x + exp(c(v$v1) * d$x) * z
    rowSums(vapply(seq_len(d$J), \(j) plogis((2 * Y[, j] - 1) * (exp(v$a0[j]) * th - v$b0[j] - v$b1[j] * d$x),
      log.p = TRUE), numeric(d$N)))
  })
  expect_close(last(fit), ref, 1e-3)
  expect_lt(cond_check_ecm(fit)$optim_gain, 1e-5)
})

test_that("rank-1 TPPCM: step slopes are an item slope times a category slope", {
  d <- sim_poly(N = 400, J = 5, type = "tppcm")
  d <- c(d[c("y", "person", "item", "N", "J", "L")], list(first = c(1, NA, NA)))
  m <- jaba.ir::jaba_model({
    al ~ normal(1, 1, dim = J, lower = 0)
    g ~ normal(1, 0.5, dim = L, lower = 0) |> fix(first)
    d ~ normal(0, 2, dim = c(J, L))
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = al[item] * g[1:L], observed = TRUE)
  })
  fit <- cond_ecm(cond_model(m, d), prior = "ml", n_nodes = 41, tol = 1e-9)
  v <- fit$values
  D <- matrix(v$d, d$J)
  Y <- matrix(d$y, d$N)
  ref <- log_int(\(th) rowSums(vapply(seq_len(d$J), \(j) {
    e <- c(0, cumsum(v$al[j] * v$g * (th - D[j, ])))
    (e - max(e) - log(sum(exp(e - max(e)))))[Y[, j]]
  }, numeric(d$N))))
  expect_equal(v$g[1], 1)
  expect_close(last(fit), ref, 1e-3)
  expect_lt(cond_check_ecm(fit)$optim_gain, 1e-5)
})

test_that("the LNIRT model (item vectors multivariate normal) agrees with the LNIRT package", {
  skip_if_not_installed("LNIRT")
  skip_on_cran()
  d <- sim_joint(N = 400, J = 10, seed = 3)
  m <- jaba.ir::jaba_model({
    muI ~ normal(mu0, 1, dim = 4)
    SI ~ inv_wishart(nu = 6, Sigma = I4)
    xi ~ multi_normal(muI, cov = SI, dim = J)
    s2 ~ inv_gamma(2, 0.5, dim = J)
    P ~ inv_wishart(nu = 4, Sigma = I2)
    eta ~ multi_normal(zero, cov = P, dim = N)
    y ~ bernoulli(probit = xi[item, 1] * eta[person, 1] - xi[item, 2], observed = TRUE)
    lt ~ normal(xi[item, 4] - xi[item, 3] * eta[person, 2], sqrt(s2[item]), observed = TRUE)
  })
  cm <- cond_model(m, c(pick(d, "y", "lt"), list(mu0 = c(1, 0, 1, 3), I4 = 0.3 * diag(4), I2 = diag(2), zero = c(0, 0))))
  plan <- cond_plan(cm)
  expect_false("mh" %in% vapply(plan, `[[`, "", "update"))
  expect_lt(max(cond_check_conditionals(cm, plan)), tol_constant_spread)
  set.seed(5)
  g <- cond_gibbs(cm, plan, n_iter = 4000, n_burn = 1000, monitor = c("P", "xi"))
  r <- mean(g$draws[, "P[2]"] / sqrt(g$draws[, "P[1]"] * g$draws[, "P[4]"]))
  set.seed(5)
  utils::capture.output(ref <- LNIRT::LNIRT(RT = matrix(d$lt, d$N), Y = matrix(d$y, d$N), XG = 4000))
  S <- ref$MSP[-(1:1000), , ]
  expect_close(r, mean(S[, 1, 2] / sqrt(S[, 1, 1] * S[, 2, 2])), 0.06)
})
