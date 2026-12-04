# 缺失值的處理（Blimp 範例改寫時找到的問題）：
# 1. 沒有下游的缺失結果直接略過（dbern 之前會被當成離散潛在變數而報錯）
# 2. 部分觀測的離散預測變項：只對缺失的單位加總類別
# 3. 只有部分元素有先驗時報錯（之前其餘元素靜靜地固定在 inits）
# 4. 同一單位的潛在變數不拆成求積與 Laplace
# 參考值：直接寫出的觀測資料概似，用 optim 求最大值

make_missing_data <- function() {
  set.seed(2)
  n <- 300
  x <- rnorm(n)
  d <- rbinom(n, 1, plogis(-0.2 + 0.8 * x))
  y <- 1 + 0.5 * x + 0.7 * d + rnorm(n)
  d_obs <- d
  d_obs[sample(n, 80)] <- NA
  list(n = n, x = x, y = y, d = d_obs)
}

test_that("a missing binary outcome with no dependents is skipped", {
  dat <- make_missing_data()
  yb <- rbinom(dat$n, 1, plogis(0.3 + dat$x))
  yb_na <- yb
  yb_na[1:20] <- NA
  code <- nimble::nimbleCode({
    for (i in 1:n) {
      yb[i] ~ dbern(ilogit(b0 + b1 * x[i]))
    }
  })
  fit <- jaba_ml(code, list(yb = yb_na, x = dat$x, n = dat$n))
  ref <- glm(yb_na ~ dat$x, family = binomial)
  est <- unlist(jaba_values(fit)[c("b0", "b1")])
  expect_equal(unname(est), unname(coef(ref)), tolerance = 1e-5)
  expect_equal(fit$nll, -as.numeric(logLik(ref)), tolerance = 1e-6)
})

test_that("a partly observed binary predictor is summed over its two values", {
  dat <- make_missing_data()
  code <- nimble::nimbleCode({
    for (i in 1:n) {
      d[i] ~ dbern(ilogit(a0 + a1 * x[i]))
      y[i] ~ dnorm(b0 + b1 * x[i] + b2 * d[i], sd = s)
    }
  })
  fit <- jaba_ml(code, dat)
  nll <- function(p) {
    pd <- plogis(p[1] + p[2] * dat$x)
    s <- exp(p[6])
    f1 <- dnorm(dat$y, p[3] + p[4] * dat$x + p[5], s) * pd
    f0 <- dnorm(dat$y, p[3] + p[4] * dat$x, s) * (1 - pd)
    lik <- ifelse(is.na(dat$d), f1 + f0, ifelse(dat$d == 1, f1, f0))
    -sum(log(lik))
  }
  opt <- optim(rep(0, 6), nll, method = "BFGS", control = list(reltol = 1e-12, maxit = 1000))
  expect_equal(fit$nll, opt$value, tolerance = 1e-6)
  est <- unlist(jaba_values(fit)[c("a0", "a1", "b0", "b1", "b2")])
  expect_equal(unname(est), opt$par[1:5], tolerance = 1e-4)
})

test_that("a partly observed dcat predictor is summed over its classes", {
  dat <- make_missing_data()
  set.seed(5)
  g <- sample(1:3, dat$n, replace = TRUE, prob = c(0.5, 0.3, 0.2))
  y2 <- c(0, 1, -1)[g] + 0.5 * dat$x + rnorm(dat$n)
  g[sample(dat$n, 60)] <- NA
  code <- nimble::nimbleCode({
    for (i in 1:n) {
      g[i] ~ dcat(pg[1:3])
      y2[i] ~ dnorm(mu[g[i]] + b1 * x[i], sd = s)
    }
    pg[1:3] ~ ddirch(alpha[1:3])
    for (k in 1:3) {
      mu[k] ~ dnorm(0, sd = 10)
    }
  })
  fit <- jaba_ml(code, list(y2 = y2, x = dat$x, g = g, n = dat$n, alpha = c(1, 1, 1)))
  nll <- function(p) {
    pg <- exp(c(0, p[1:2]))
    pg <- pg / sum(pg)
    s <- exp(p[7])
    f <- sapply(1:3, \(k) dnorm(y2, p[2 + k] + p[6] * dat$x, s) * pg[k])
    obs_f <- f[cbind(seq_len(dat$n), ifelse(is.na(g), 1, g))]
    -sum(log(ifelse(is.na(g), rowSums(f), obs_f)))
  }
  opt <- optim(rep(0, 7), nll, method = "BFGS", control = list(reltol = 1e-12, maxit = 2000))
  expect_equal(fit$nll, opt$value, tolerance = 1e-6)
})

test_that("a vector with priors on only some elements stops", {
  dat <- make_missing_data()
  code <- nimble::nimbleCode({
    b[1] ~ dnorm(0, sd = 10)
    for (i in 1:n) {
      y[i] ~ dnorm(b[1] + b[2] * x[i], sd = s)
    }
  })
  expect_error(jaba_ml(code, list(y = dat$y, x = dat$x, n = dat$n)), "b\\[2\\] is used in the model but has no prior")
})

test_that("latent variables of one cluster are not split between quadrature and Laplace", {
  set.seed(7)
  n_cl <- 30
  n_per <- 8
  cl <- rep(seq_len(n_cl), each = n_per)
  n <- length(cl)
  a <- rnorm(n_cl, 0, 0.5)
  bslope <- rnorm(n_cl, 0.5, 0.3)
  m <- rnorm(n)
  y <- a[cl] + bslope[cl] * m + rnorm(n)
  # 每群 3 個效果：u0、u1 進 y，w 只透過 u1 的先驗相連（Blimp 6.12 的結構）
  code <- nimble::nimbleCode({
    for (j in 1:J) {
      w[j] ~ dnorm(mu_w, sd = s_w)
      u0[j] ~ dnorm(mu0, sd = s0)
      u1[j] ~ dnorm(mu1 + k * (w[j] - mu_w), sd = s1)
    }
    for (i in 1:N) {
      y[i] ~ dnorm(u0[cl[i]] + u1[cl[i]] * m[i], sd = s_y)
      mm[i] ~ dnorm(w[cl[i]], sd = s_m)
    }
  })
  dat <- list(y = y, m = m, mm = m + rnorm(n, 0, 0.5), cl = cl, N = n, J = n_cl)
  fit <- jaba_ml(code, dat)
  expect_true(length(fit$model$layers$sr) == 0 || length(fit$model$layers$random) == 0)
})

test_that("a fit with adaptive quadrature can be restarted from its estimate", {
  set.seed(4)
  n <- 200
  b <- seq(-1, 1, length.out = 5)
  y <- matrix(rbinom(n * 5, 1, plogis(outer(rnorm(n), b, "-"))), n, 5)
  code <- nimble::nimbleCode({
    for (i in 1:N) {
      theta[i] ~ dnorm(0, sd = s)
      for (j in 1:J) {
        y[i, j] ~ dbern(ilogit(theta[i] - b[j]))
      }
    }
  })
  fit <- jaba_ml(code, list(y = y, N = n, J = 5))
  fit2 <- jaba_ml(fit$model, start = fit$par)
  expect_equal(fit2$nll, fit$nll, tolerance = 1e-6)
})
