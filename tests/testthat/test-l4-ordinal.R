# dordlogit（序位 logit）與 jaba(method = )：參考值是 ordinal::clm()／clmm() 在 wine 資料上的結果
# （事先算好；clmm 用 nAGQ = 20）

wine_dat <- function() {
  rating <- c(2L, 3L, 3L, 4L, 4L, 4L, 5L, 5L, 1L, 2L, 1L, 3L, 2L, 3L, 5L,
    4L, 2L, 3L, 3L, 2L, 5L, 5L, 4L, 4L, 3L, 2L, 3L, 2L, 3L, 2L, 5L,
    3L, 2L, 3L, 4L, 3L, 3L, 3L, 3L, 3L, 3L, 2L, 3L, 2L, 2L, 4L, 5L,
    4L, 1L, 1L, 2L, 2L, 2L, 3L, 2L, 3L, 2L, 2L, 2L, 3L, 3L, 3L, 3L,
    4L, 1L, 2L, 3L, 2L, 3L, 2L, 4L, 4L)
  list(y = rating, temp = rep(rep(0:1, each = 4), 9), contact = rep(rep(0:1, each = 2), 18),
    judge = rep(1:9, each = 8), N = 72L, J = 9L)
}

test_that("dordlogit log probabilities sum to one and match plogis differences", {
  cut <- c(-1, 0.5, 2)
  eta <- c(-3, 0, 0.7, 40)
  lp <- sapply(1:4, \(k) ordlogit_cols(rep(k, 4), eta, cut[1], cut[2], cut[3]))
  expect_equal(rowSums(exp(lp)), rep(1, 4))
  cum <- cbind(0, plogis(outer(eta, cut, \(e, c) c - e)), 1)
  expect_equal(exp(lp[1:3, ]), (cum[, -1] - cum[, -5])[1:3, ], tolerance = 1e-12)
  # 遠端：相減會捨入成 0，log 尺度仍有限
  expect_true(all(is.finite(lp)))
})

test_that("dordlogit with fixed effects equals clm", {
  dat <- wine_dat()
  code <- nimbleCode({
    for (i in 1:N) {
      y[i] ~ dordlogit(b1 * temp[i] + b2 * contact[i], cut[1:4])
    }
  })
  fit <- suppressMessages(jaba_ml(code, dat))
  expect_equal(-fit$nll, -86.49192337, tolerance = 1e-6)
  v <- jaba_values(fit)
  expect_equal(c(v$b1, v$b2), c(2.5031020, 1.5277977), tolerance = 1e-4)
  expect_equal(as.vector(v$cut), c(-1.3443834, 1.2508088, 3.4668869, 5.0064042), tolerance = 1e-4)
})

test_that("cut points without priors get an ordered default and per-item cuts vectorize", {
  dat <- wine_dat()
  dat$g <- dat$temp + 1L
  code <- nimbleCode({
    for (i in 1:N) {
      y[i] ~ dordlogit(b2 * contact[i], cut[g[i], 1:4])
    }
  })
  model <- suppressMessages(jaba(code, dat))
  expect_match(paste(model$auto$priors, collapse = " "), "ordered cut points")
  expect_equal(unname(model$size["row_loops"]), 0)
  fit <- suppressMessages(jaba_ml(model))
  expect_equal(-fit$nll, -84.90443482, tolerance = 1e-6)
})

test_that("random judge intercepts by quadrature equal clmm with nAGQ = 20", {
  dat <- wine_dat()
  code <- nimbleCode({
    for (i in 1:N) {
      y[i] ~ dordlogit(b1 * temp[i] + b2 * contact[i] + u[judge[i]], cut[1:4])
    }
    for (j in 1:J) {
      u[j] ~ dnorm(0, sd = s_u)
    }
  })
  fit <- suppressMessages(jaba(code, dat, method = "ml"))
  expect_s3_class(fit, "jaba_fit")
  expect_equal(-fit$nll, -81.53246071, tolerance = 1e-5)
  v <- jaba_values(fit)
  expect_equal(c(v$b1, v$b2), c(3.0618910, 1.8334334), tolerance = 1e-3)
})

test_that("jaba(method = ) estimates in one step and checks its arguments", {
  dat <- wine_dat()
  code <- nimbleCode({
    for (i in 1:N) {
      y[i] ~ dordlogit(b1 * temp[i] + b2 * contact[i], cut[1:4])
    }
  })
  expect_error(jaba(code, dat, method = "laplace"), "must be one of")
  expect_error(jaba(code, dat, k = 3), "need `method`")
  post <- suppressMessages(jaba(code, dat, method = "bayes", k = 1))
  expect_s3_class(post, "jaba_bayes")
  # 先驗是預設的寬先驗：後驗眾數在 clm 附近
  b1_mean <- post$summary$mean[post$summary$par == "b1"]
  expect_equal(b1_mean, 2.50, tolerance = 0.05)
})

# dordprobit（序位 probit，Blimp 的 ORDINAL）：參考值是 ordinal::clm(link = "probit")
test_that("dordprobit log probabilities sum to one and match pnorm differences", {
  cut <- c(-1, 0.5, 2)
  eta <- c(-3, 0, 0.7, 9)
  lp <- sapply(1:4, \(k) ordprobit_cols(rep(k, 4), eta, cut[1], cut[2], cut[3]))
  expect_equal(rowSums(exp(lp)), rep(1, 4))
  cum <- cbind(0, pnorm(outer(eta, cut, \(e, c) c - e)), 1)
  expect_equal(exp(lp[1:3, ]), (cum[, -1] - cum[, -5])[1:3, ], tolerance = 1e-10)
  expect_true(all(is.finite(lp)))
})

test_that("dordprobit with fixed effects equals clm with a probit link", {
  dat <- wine_dat()
  code <- nimbleCode({
    for (i in 1:N) {
      y[i] ~ dordprobit(b1 * temp[i] + b2 * contact[i], cut[1:4])
    }
  })
  fit <- suppressMessages(jaba_ml(code, dat))
  expect_equal(-fit$nll, -85.7611483648, tolerance = 1e-6)
  v <- jaba_values(fit)
  expect_equal(c(v$b1, v$b2), c(1.4993745784, 0.8677435389), tolerance = 1e-4)
  expect_equal(as.vector(v$cut), c(-0.7732627288, 0.7360214898, 2.0446804639, 2.9413449823), tolerance = 1e-4)
})
