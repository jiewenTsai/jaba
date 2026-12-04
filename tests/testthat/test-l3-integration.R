test_that("SR equals direct midpoint-grid summation", {
  y <- lsat7_y()
  grid <- seq(-7, 7, 0.1)
  mod <- make_2pl(y, grid = grid)
  test_par <- mod$obj$par + 0.1
  a <- exp(test_par[names(test_par) == "a"])
  b <- test_par[names(test_par) == "b"]
  nll_sr <- mod$obj$fn(test_par)
  nll_grid <- -loglik_2pl_grid(y, a, b, grid)
  expect_equal(nll_sr, nll_grid, tolerance = 1e-10)
})

test_that("marginalize equals brute-force summation over classes", {
  dat <- lca_data()
  mod <- make_lca(dat)
  test_par <- mod$obj$par + 0.05
  lp <- matrix(test_par[names(test_par) == "lp"], 3, 4)
  a_logit <- test_par[names(test_par) == "a_logit"]
  expect_equal(mod$obj$fn(test_par), -loglik_lca_brute(dat$y, lp, a_logit), tolerance = 1e-10)
})

test_that("Laplace for theta is worse than SR (regression record, not a pass condition on size)", {
  y <- lsat7_y()
  fit_sr <- jaba_ml(make_2pl(y, "sr"))
  fit_lap <- jaba_ml(make_2pl(y, "random"))
  gap <- fit_lap$nll - fit_sr$nll
  # 方向固定：Laplace 對 θ 的近似讓 -logLik 變大；大小只作記錄
  expect_gt(gap, 1e-3)
})

test_that("a mixture with an sr effect inside marginalize equals the analytic dmnorm form", {
  # 2 類成長混合，只有隨機截距：給定類別，y_i ~ MVN(m_k, s00 J + sigma2 I)
  set.seed(11)
  n_sub <- 60
  n_time <- 4
  time <- 0:3
  cls <- rbinom(n_sub, 1, 0.4) + 1
  y <- t(sapply(seq_len(n_sub), \(i) c(0, 2)[cls[i]] + rnorm(1, 0, 0.8) + c(0.2, -0.5)[cls[i]] * time +
    rnorm(n_time, 0, 0.5)))
  code_sr <- nimbleCode({
    e[1] <- exp(0)
    e[2] <- exp(alpha)
    for (k in 1:2) {
      pr[k] <- e[k] / sum(e[1:2])
    }
    for (i in 1:N) {
      z[i] ~ dcat(pr[1:2])
      u[i] ~ dnorm(0, sd = 1)
      for (t in 1:T) {
        y[i, t] ~ dnorm(b0[z[i]] + tau * u[i] + b1[z[i]] * time[t], sd = sigma)
      }
    }
  })
  code_mvn <- nimbleCode({
    e[1] <- exp(0)
    e[2] <- exp(alpha)
    for (k in 1:2) {
      pr[k] <- e[k] / sum(e[1:2])
      for (t in 1:T) {
        m[k, t] <- b0[k] + b1[k] * time[t]
      }
    }
    for (t in 1:T) {
      for (s in 1:T) {
        V[t, s] <- tau * tau + sigma * sigma * (t == s)
      }
    }
    for (i in 1:N) {
      z[i] ~ dcat(pr[1:2])
      y[i, 1:T] ~ dmnorm(m[z[i], 1:T], cov = V[1:T, 1:T])
    }
  })
  args <- list(constants = list(N = n_sub, T = n_time, time = time), data = list(y = y),
    inits = list(alpha = 0, b0 = c(0, 2), b1 = c(0, -0.3), tau = 0.7, sigma = 0.5),
    fixed = c("alpha", "b0", "b1", "tau", "sigma"), log_par = c("tau", "sigma"), marginalize = "z")
  md_sr <- do.call(jaba, c(list(code = code_sr, sr = "u", sr_grid = seq(-8, 8, 0.1)), args), quote = TRUE)
  md_mvn <- do.call(jaba, c(list(code = code_mvn), args), quote = TRUE)
  par <- c(-0.5, 0.1, 2.2, 0.25, -0.5, log(0.75), log(0.5))
  expect_equal(md_sr$obj$fn(par), md_mvn$obj$fn(par), tolerance = 1e-6)
  # 同一個效果放 random（Laplace）會在多峰的混合上出錯，jaba 直接拒絕
  expect_error(do.call(jaba, c(list(code = code_sr, random = "u"), args), quote = TRUE),
    "Laplace approximation can be badly wrong")
})

test_that("joint marginalization of K dbern attributes equals the 2^K-profile dcat form", {
  set.seed(5)
  n_obs <- 80
  q_mat <- rbind(c(1, 0), c(0, 1), c(1, 1), c(1, 0), c(0, 1))
  att <- as.matrix(expand.grid(0:1, 0:1))
  dimnames(att) <- NULL
  y <- matrix(rbinom(n_obs * nrow(q_mat), 1, 0.6), n_obs)
  code_attr <- nimbleCode({
    for (i in 1:N) {
      for (k in 1:K) {
        alpha[i, k] ~ dbern(ilogit(lpa[k]))
      }
      for (j in 1:J) {
        eta[i, j] <- prod(pow(alpha[i, 1:K], Q[j, 1:K]))
        y[i, j] ~ dbern(eta[i, j] * ilogit(s1[j]) + (1 - eta[i, j]) * ilogit(g[j]))
      }
    }
  })
  code_prof <- nimbleCode({
    for (l in 1:L) {
      pr[l] <- prod(pow(ilogit(lpa[1:K]), att[l, 1:K]) * pow(1 - ilogit(lpa[1:K]), 1 - att[l, 1:K]))
      for (j in 1:J) {
        eta[l, j] <- prod(pow(att[l, 1:K], Q[j, 1:K]))
      }
    }
    for (i in 1:N) {
      z[i] ~ dcat(pr[1:L])
      for (j in 1:J) {
        y[i, j] ~ dbern(eta[z[i], j] * ilogit(s1[j]) + (1 - eta[z[i], j]) * ilogit(g[j]))
      }
    }
  })
  inits <- list(lpa = c(0.2, -0.3), g = rep(-1, 5), s1 = rep(1, 5))
  md_attr <- jaba(code_attr, constants = list(N = n_obs, J = 5, K = 2, Q = q_mat), data = list(y = y),
    inits = inits, fixed = c("lpa", "g", "s1"), marginalize = "alpha")
  md_prof <- jaba(code_prof, constants = list(N = n_obs, J = 5, K = 2, L = 4, Q = q_mat, att = att),
    data = list(y = y), inits = inits, fixed = c("lpa", "g", "s1"), marginalize = "z")
  par <- c(0.4, -0.7, seq(-1.5, -0.5, length.out = 5), seq(0.5, 1.5, length.out = 5))
  expect_equal(md_attr$obj$fn(par), md_prof$obj$fn(par), tolerance = 1e-10)
  expect_equal(md_attr$obj$gr(par), md_prof$obj$gr(par), tolerance = 1e-8)
  expect_equal(dim(md_attr$obj$report()$post_class), c(n_obs, 4L))
})
