# 多維 GRM（Fu 與 Lu 2023 的模型形式：累積 logit，eta = sum_d a_jd theta_d）

sim_mgrm <- function(N = 500, J = 6, K = 4, seed = 8) {
  set.seed(seed)
  R <- matrix(c(1, 0.5, 0.5, 1), 2)
  th <- matrix(stats::rnorm(N * 2), N) %*% chol(R)
  A <- matrix(0, J, 2)
  A[1:(J / 2), 1] <- stats::runif(J / 2, 0.8, 1.8)
  A[(J / 2 + 1):J, 2] <- stats::runif(J / 2, 0.8, 1.8)
  A[2, 2] <- 0.6
  L <- K - 1
  cc <- t(apply(matrix(stats::rnorm(J * L, 0, 0.5), J), 1, sort)) + matrix(seq(-1.5, 1.5, length.out = L), J, L, byrow = TRUE)
  person <- rep(seq_len(N), times = J)
  item <- rep(seq_len(J), each = N)
  eta <- rowSums(A[item, ] * th[person, ])
  y <- vapply(seq_along(eta), \(r) 1L + sum(stats::runif(1) > c(stats::plogis(cc[item[r], ] - eta[r]), 1)), integer(1))
  free <- matrix(NA, J, 2)
  free[A == 0] <- 0
  list(y = y, person = person, item = item, N = N, J = J, L = L, R = R, zero = c(0, 0), fa = free, A = A)
}

model_mgrm <- jaba.ir::jaba_model({
  a ~ normal(1, 1, dim = c(J, 2)) |> fix(fa)
  cc ~ normal(0, 3, dim = c(J, L)) |> ordered(axis = 2)
  theta ~ multi_normal(zero, cov = R, dim = N) |> quadrature()
  y ~ ordered_logistic(eta = a[item, 1] * theta[person, 1] + a[item, 2] * theta[person, 2], cutpoints = cc[item, ],
    observed = TRUE)
})

test_that("multidimensional GRM: ECM matches mirt graded with the factor correlation fixed", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  skip_if_not_installed("mirt")
  d <- sim_mgrm()
  cm <- cond_model(model_mgrm, d)
  init <- cm$values
  init$a[] <- ifelse(is.na(d$fa), 1, 0)
  fit <- cond_ecm(cm, prior = "ml", tol = 1e-9, n_nodes = 31, init = init)
  expect_true(fit$converged)
  Y <- as.data.frame(matrix(d$y, d$N, d$J))
  spec <- mirt::mirt.model("F1 = 1-3\nF2 = 2, 4-6\nCOV = F1*F2")
  sv <- mirt::mirt(Y, spec, itemtype = "graded", pars = "values")
  sv$value[sv$name == "COV_21"] <- 0.5
  sv$est[sv$name == "COV_21"] <- FALSE
  mm <- mirt::mirt(Y, spec, itemtype = "graded", pars = sv, quadpts = 31, TOL = 1e-8, verbose = FALSE)
  co <- mirt::coef(mm, simplify = TRUE)$items
  # mirt：P(y >= k) = plogis(a theta + d_k)，所以 cc = -d
  expect_close(fit$values$a, co[, c("a1", "a2")], 0.02)
  expect_close(fit$values$cc, -co[, grep("^d", colnames(co))], 0.02)
  expect_lt(abs(utils::tail(fit$objective, 1) - mirt::extract.mirt(mm, "logLik")), 0.05)
  chk <- cond_check_ecm(fit)
  expect_gt(chk$monotone, -1e-8)
  expect_lt(chk$optim_gain, 1e-5)
})

test_that("multidimensional GRM uses the fast affine path (no node-by-node fallback)", {
  d <- sim_mgrm(N = 60)
  cm <- cond_model(model_mgrm, d)
  init <- cm$values
  init$a[] <- ifelse(is.na(d$fa), 1, 0)
  fit <- cond_ecm(cm, prior = "ml", max_iter = 2, init = init)
  keys <- ls(fit$setup$stack_cache)
  expect_true(any(startsWith(keys, "aff:")))
  expect_true(all(unlist(mget(keys[startsWith(keys, "aff:")], envir = fit$setup$stack_cache))))
})
