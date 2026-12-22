# 向量切片 g[1:L] 和逐列的量一起出現時，每一列都要讀整段，不能沿著列循環

test_that("vector slices are read row by row, whatever the number of rows", {
  for (N in c(6, 7)) {
    set.seed(N)
    d <- list(N = N, X = matrix(rnorm(3 * N), N), y = rnorm(N))
    m <- jaba.ir::jaba_model({
      b ~ normal(0, 1, dim = 3)
      y ~ normal(sum(b[1:3] * X[row, ]), 1, observed = TRUE)
    })
    d$row <- seq_len(N)
    cm <- cond_model(m, d)
    v <- cm$values
    v$b[] <- c(0.5, -1, 2)
    k <- length(cm$ir$decls)
    expect_equal(decl_loglik(cm, k, v), dnorm(d$y, c(d$X %*% v$b), 1, log = TRUE))
  }
})

test_that("the slope of a rank-1 TPPCM is item slope times category slope", {
  for (N in c(6, 7)) {
    d <- list(N = N, J = 1, L = 3, y = rep_len(1:4, N), person = seq_len(N), item = rep(1, N))
    m <- jaba.ir::jaba_model({
      al ~ normal(1, 1, dim = J, lower = 0)
      g ~ normal(1, 0.5, dim = L, lower = 0)
      d ~ normal(0, 2, dim = c(J, L))
      theta ~ normal(0, 1, dim = N)
      y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = al[item] * g[1:L], observed = TRUE)
    })
    cm <- cond_model(m, d)
    v <- cm$values
    v$al[] <- 1.3
    v$g[] <- c(0.6, 1.1, 1.9)
    v$d[] <- c(-0.5, 0.2, 0.9)
    v$theta[] <- seq(-1, 1, length.out = N)
    ref <- vapply(seq_len(N), \(i) {
      e <- c(0, cumsum(1.3 * v$g * (v$theta[i] - v$d)))
      (e - log(sum(exp(e))))[d$y[i]]
    }, numeric(1))
    expect_equal(decl_loglik(cm, length(cm$ir$decls), v), ref)
  }
})
