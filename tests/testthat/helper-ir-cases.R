# 前端（bugs_ir()）與分配翻譯的對照例子。nimble 對同樣例子的結果（節點、節點圖、分配、標準化後的參數值、
# 各變數的值、calculate() 的 log 機率）由 bench/golden/make_nimble_reference.R 算好，存在
# testdata/nimble_reference.rds，所以測試不需要 nimble。例子改了要重跑那個腳本

ir_cases <- function() {
  set.seed(3)
  n_person <- 6
  n_item <- 3
  y <- matrix(rbinom(n_person * n_item, 1, 0.5), n_person, n_item)
  irt_inits <- list(a = c(1.1, 0.8, 1.4), b = c(-0.5, 0, 0.7), theta = rnorm(n_person))
  list(
    seeds = list(
      code = quote({
        alpha0 ~ dnorm(0, sd = 10)
        alpha1 ~ dnorm(0, 1.0E-6)
        sigma ~ dunif(0, 10)
        for (i in 1:N) {
          b[i] ~ dnorm(0, sd = sigma)
          logit(p[i]) <- alpha0 + alpha1 * x1[i] + b[i]
          r[i] ~ dbin(p[i], n[i])
        }
      }),
      data = list(r = c(10, 23, 23, 26, 17), n = c(39, 62, 81, 51, 39)),
      constants = list(N = 5, x1 = c(0, 0, 1, 1, 1)),
      inits = list(alpha0 = 0.2, alpha1 = -0.3, sigma = 0.7, b = c(0.1, -0.2, 0.3, 0, 0.5))),
    parameterizations = list(
      code = quote({
        g1 ~ dgamma(2, 0.5)
        g2 ~ dgamma(shape = 2, scale = 3)
        e1 ~ dexp(scale = 2)
        t1 ~ dt(1, 4, 3)
        w1 ~ dweib(2, 0.5)
        w2 ~ dweib(shape = 2, rate = 0.25)
        l1 ~ dlnorm(0, varlog = 4)
        l2 ~ dlogis(0, 2)
        ig ~ dinvgamma(3, 2)
        for (i in 1:N) {
          y[i] ~ dnorm(mu, var = s2)
        }
        mu ~ dnorm(0, 0.01)
        s2 ~ dgamma(1, 1)
      }),
      data = list(y = c(1.2, -0.3, 0.8)), constants = list(N = 3),
      inits = list(g1 = 1, g2 = 2, e1 = 0.5, t1 = 0.3, w1 = 1.2, w2 = 0.8, l1 = 1.5, l2 = -0.4, ig = 0.9,
        mu = 0.4, s2 = 2.5)),
    irt_wide = list(
      code = quote({
        for (j in 1:J) {
          a[j] ~ dlnorm(0, sdlog = 1)
          b[j] ~ dnorm(0, sd = 2)
        }
        for (p in 1:P) {
          theta[p] ~ dnorm(0, 1)
          for (j in 1:J) {
            y[p, j] ~ dbern(ilogit(a[j] * (theta[p] - b[j])))
          }
        }
      }),
      data = list(y = y), constants = list(P = n_person, J = n_item), inits = irt_inits),
    irt_long = list(
      code = quote({
        for (j in 1:J) {
          a[j] ~ dlnorm(0, 1)
          b[j] ~ dnorm(0, 0.25)
        }
        for (p in 1:P) {
          theta[p] ~ dnorm(0, 1)
        }
        for (k in 1:K) {
          logit(pr[k]) <- a[item[k]] * (theta[person[k]] - b[item[k]])
          y[k] ~ dbern(pr[k])
        }
      }),
      data = list(y = as.vector(y)),
      constants = list(K = length(y), P = n_person, J = n_item, person = rep(seq_len(n_person), n_item),
        item = rep(seq_len(n_item), each = n_person)),
      inits = irt_inits),
    triangle = list(
      code = quote({
        for (i in 1:N) {
          for (j in 1:i) {
            L[i, j] ~ dnorm(0, sd = 1)
          }
        }
      }),
      data = list(), constants = list(N = 3), inits = list(L = matrix(0.1, 3, 3))),
    self_reference = list(
      code = quote({
        x[1] ~ dnorm(0, sd = 1)
        for (t in 2:T) {
          x[t] ~ dnorm(rho * x[t - 1], sd = s)
        }
        eta[1] <- 0
        for (k in 2:K) {
          eta[k] <- eta[k - 1] + d[k]
        }
        for (k in 1:K) {
          d[k] ~ dnorm(0, 1)
          y[k] ~ dpois(exp(eta[k] + x[k]))
        }
        rho ~ dunif(-1, 1)
        s ~ dexp(1)
      }),
      data = list(y = c(1, 0, 3, 2)), constants = list(T = 4, K = 4),
      inits = list(x = c(0.1, -0.2, 0.3, 0), d = c(0, 0.2, -0.1, 0.4), rho = 0.5, s = 0.8))
  )
}

# 每個分配一個例子：bayes = TRUE、沒有內層時 -fn 就是 nimble 的 logProb 總和。
# 模式都是「一個先驗 + 10 筆資料」：{ prior; for (i in 1:10) lik }
density_cases <- function() {
  set.seed(1)
  x <- rgamma(10, 2, 1)
  counts <- rpois(10, 3)
  y_bin <- rbinom(10, 5, 0.3)
  case <- function(prior, lik, data, inits) {
    code <- bquote({
      .(prior)
      for (i in 1:10) .(lik)
    })
    list(code = code, data = data, inits = inits, fixed = names(inits))
  }
  list(
    dgamma_rate = case(quote(s ~ dexp(1)), quote(y[i] ~ dgamma(2, s)), list(y = x), list(s = 1.3)),
    dgamma_scale = case(quote(s ~ dexp(1)), quote(y[i] ~ dgamma(2, scale = s)), list(y = x), list(s = 1.3)),
    dinvgamma_scale = case(quote(s ~ dexp(1)), quote(y[i] ~ dinvgamma(2, scale = s)), list(y = x), list(s = 1.3)),
    dinvgamma_rate = case(quote(s ~ dexp(1)), quote(y[i] ~ dinvgamma(2, rate = s)), list(y = x), list(s = 1.3)),
    dnorm = case(quote(m ~ dnorm(0, 0.01)), quote(y[i] ~ dnorm(m, 4)), list(y = x), list(m = 1)),
    dlnorm = case(quote(m ~ dnorm(0, 0.01)), quote(y[i] ~ dlnorm(m, 4)), list(y = x), list(m = 0.2)),
    dweib = case(quote(s ~ dexp(1)), quote(y[i] ~ dweib(1.7, s)), list(y = x), list(s = 0.6)),
    dt = case(quote(m ~ dnorm(0, 1)), quote(y[i] ~ dt(m, 2, 4)), list(y = x), list(m = 0.5)),
    dlogis = case(quote(m ~ dnorm(0, 1)), quote(y[i] ~ dlogis(m, 2)), list(y = x), list(m = 0.5)),
    dnegbin = case(quote(p ~ dbeta(1, 1)), quote(y[i] ~ dnegbin(p, 3)), list(y = counts), list(p = 0.4)),
    dexp = case(quote(r ~ dgamma(1, 1)), quote(y[i] ~ dexp(r)), list(y = x), list(r = 0.7)),
    dpois = case(quote(l ~ dunif(0, 10)), quote(y[i] ~ dpois(l)), list(y = counts), list(l = 2.5)),
    dbin = case(quote(p ~ dbeta(2, 3)), quote(y[i] ~ dbin(p, 5)), list(y = y_bin), list(p = 0.3))
  )
}

nimble_reference_data <- function() readRDS(test_path("testdata", "nimble_reference.rds"))
