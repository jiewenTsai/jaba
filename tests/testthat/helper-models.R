# 共用的小模型：每層測試都用同一個建立函數，確保測的是同一個模型

lsat7_y <- function() {
  as.matrix(mirt::expand.table(mirt::LSAT7))
}

code_2pl <- nimble::nimbleCode({
  for (j in 1:J) {
    a[j] ~ dlnorm(0, sdlog = 1)
    b[j] ~ dnorm(0, sd = 2)
  }
  for (p in 1:P) {
    theta[p] ~ dnorm(0, sd = 1)
    for (j in 1:J) {
      y[p, j] ~ dbern(ilogit(a[j] * (theta[p] - b[j])))
    }
  }
})

make_2pl <- function(y, layer = c("sr", "random"), grid = seq(-7, 7, 0.1)) {
  layer <- match.arg(layer)
  n_person <- nrow(y)
  n_item <- ncol(y)
  inits <- list(a = rep(1, n_item), b = rep(0, n_item), theta = rep(0, n_person))
  sr <- if (layer == "sr") "theta" else character()
  random <- if (layer == "random") "theta" else character()
  jaba_model(code_2pl, data = list(y = y), constants = list(P = n_person, J = n_item), inits = inits,
    fixed = c("a", "b"), sr = sr, random = random, log_par = "a", sr_grid = grid)
}

# 2PL 的邊際對數概似：同一組中點格點直接加總（SR 的對照）
loglik_2pl_grid <- function(y, a, b, grid) {
  step <- diff(grid)[1]
  nodes <- grid[-1] - step / 2
  log_w <- dnorm(nodes, log = TRUE) + log(step)
  eta <- outer(nodes, b, "-") * rep(a, each = length(nodes))
  log_p1 <- plogis(eta, log.p = TRUE)
  log_p0 <- plogis(-eta, log.p = TRUE)
  ll_node <- y %*% t(log_p1) + (1 - y) %*% t(log_p0)
  ll_node <- sweep(ll_node, 2, log_w, "+")
  row_max <- apply(ll_node, 1, max)
  sum(row_max + log(rowSums(exp(ll_node - row_max))))
}

lca_data <- function(n = 300, seed = 1) {
  set.seed(seed)
  lp_true <- rbind(c(-2, -2, -1, -2), c(0, 1, 0, 0), c(2, 2, 1, 2))
  cls <- sample(1:3, n, TRUE, c(0.5, 0.3, 0.2))
  y <- matrix(rbinom(n * 4, 1, plogis(lp_true[cls, ])), n)
  list(y = y, lp_true = lp_true)
}

code_lca <- nimble::nimbleCode({
  for (k in 1:K) {
    for (j in 1:J) lp[k, j] ~ dnorm(0, sd = 10)
  }
  for (g in 1:2) a_logit[g] ~ dnorm(0, sd = 10)
  ea[1] <- exp(a_logit[1])
  ea[2] <- exp(a_logit[2])
  ea[3] <- 1
  for (k in 1:K) alpha[k] <- ea[k] / (ea[1] + ea[2] + ea[3])
  for (i in 1:N) {
    cls[i] ~ dcat(alpha[1:K])
    for (j in 1:J) {
      y[i, j] ~ dbern(ilogit(lp[cls[i], j]))
    }
  }
})

make_lca <- function(dat) {
  n <- nrow(dat$y)
  jaba_model(code_lca, data = list(y = dat$y), constants = list(N = n, J = 4, K = 3),
    inits = list(lp = dat$lp_true * 0.5, a_logit = c(0, 0), cls = rep(1, n)),
    fixed = c("lp", "a_logit"), marginalize = "cls")
}

# 潛在類別的邊際對數概似：直接對類別加總（marginalize 的對照）
loglik_lca_brute <- function(y, lp, a_logit) {
  ea <- c(exp(a_logit), 1)
  alpha <- ea / sum(ea)
  ll_class <- sapply(1:3, \(k) {
    p <- plogis(lp[k, ])
    log(alpha[k]) + y %*% log(p) + (1 - y) %*% log(1 - p)
  })
  row_max <- apply(ll_class, 1, max)
  sum(row_max + log(rowSums(exp(ll_class - row_max))))
}

test_level <- function() {
  as.integer(Sys.getenv("JABA_TEST_LEVEL", "4"))
}

# 常態平均數、先驗共軛：後驗與邊際概似都有封閉解（AGHQ 的對照）
conj_data <- function(n = 20, seed = 2) {
  set.seed(seed)
  rnorm(n, 1.5, 1)
}

code_conj <- nimble::nimbleCode({
  mu ~ dnorm(0, sd = 10)
  for (i in 1:N) {
    y[i] ~ dnorm(mu, sd = 1)
  }
})

make_conj <- function(y) {
  jaba_model(code_conj, data = list(y = y), constants = list(N = length(y)), inits = list(mu = 0),
    fixed = "mu", bayes = TRUE)
}

# 2 × 2 Wishart 先驗的精確度矩陣（pd_par 的 Jacobian 測試）
code_wish <- nimble::nimbleCode({
  W[1:2, 1:2] ~ dwish(R[1:2, 1:2], 5)
  for (i in 1:N) {
    y[i, 1:2] ~ dmnorm(mu[1:2], prec = W[1:2, 1:2])
  }
})

make_wish <- function(bayes) {
  set.seed(3)
  y <- matrix(rnorm(60), 30, 2)
  jaba_model(code_wish, data = list(y = y), constants = list(N = 30, R = diag(2), mu = c(0, 0)),
    inits = list(W = diag(2)), fixed = "W", pd_par = "W", bayes = bayes)
}

# log-Cholesky 參數 → W 的下三角元素（2 × 2）
wish_vech <- function(th) {
  th[c(1, 3)] <- exp(th[c(1, 3)])
  low <- matrix(0, 2, 2)
  low[lower.tri(low, diag = TRUE)] <- th
  w_mat <- low %*% t(low)
  w_mat[lower.tri(w_mat, diag = TRUE)]
}

# y ~ N(0, I + 100 J) 的對數密度（共軛模式的邊際概似）
mvtnorm_free_logml <- function(y) {
  n <- length(y)
  sig <- diag(n) + 100
  ch <- chol(sig)
  z <- backsolve(ch, y, transpose = TRUE)
  -0.5 * n * log(2 * pi) - sum(log(diag(ch))) - 0.5 * sum(z^2)
}
