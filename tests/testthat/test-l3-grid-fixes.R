# 讀書後第 1 階段的修正（doc2 §6）：稀疏格點去重複與負總和（E53、E54）、aghq 邊際分位數（E1、E49）、
# 多個 SR 變數的 integrate 分組（E65）

gauss_optres <- function(d) {
  list(mode = rep(0, d), hessian = diag(d), ff = list(fn = function(u) -sum(u^2) / 2))
}

test_that("the sparse grid merges repeated nodes and drops zero weights, log p(y) unchanged", {
  skip_if_not_installed("mvQuad")
  d <- 5
  # 標準常態的正規化常數是精確的；去重複前後應該都等於它
  exact <- d / 2 * log(2 * pi)
  for (lev in 3:4) {
    raw <- suppressMessages(mvQuad::createNIGrid(d, "GHe", lev, "sparse"))
    n_raw <- nrow(mvQuad::getNodes(raw))
    q <- suppressMessages(grid_normalize(gauss_optres(d), k = lev, basegrid = raw))
    expect_lt(nrow(q$nodesandweights), n_raw)
    expect_equal(q$lognormconst, exact, tolerance = 1e-10)
  }
  q4 <- suppressMessages(grid_normalize(gauss_optres(d), k = 4,
    basegrid = suppressMessages(mvQuad::createNIGrid(d, "GHe", 4, "sparse"))))
  # d = 5：level 3 是 66 → 61 點，level 4 是 286 → 241 點（doc2 E53）
  expect_equal(nrow(q4$nodesandweights), 241)
})

test_that("a non-positive signed sum stops with an explanation", {
  skip_if_not_installed("mvQuad")
  d <- 3
  raw <- suppressMessages(mvQuad::createNIGrid(d, "GHe", 4, "sparse"))
  nodes <- matrix(mvQuad::getNodes(raw), ncol = d)
  w <- as.vector(mvQuad::getWeights(raw))
  # 人造的後驗：負權重的節點上密度很大，帶號總和變成負的
  fn <- function(u) {
    i <- which(rowSums(abs(sweep(nodes, 2, u))) < 1e-8)[1]
    if (!is.na(i) && w[i] < 0) 10 else 0
  }
  optres <- list(mode = rep(0, d), hessian = diag(d), ff = list(fn = fn))
  expect_error(suppressMessages(grid_normalize(optres, k = 4, basegrid = raw)), "signed sum")
})

test_that("aghq marginal quantiles come from a CDF that ends at 1", {
  skip_if_not_installed("aghq")
  # u = log λ，λ ~ Gamma(2, 1)：分位數是 log(qgamma(p, 2, 1))
  a <- 2
  ff <- list(
    fn = function(u) a * u - exp(u),
    gr = function(u) a - exp(u),
    he = function(u) matrix(-exp(u), 1, 1)
  )
  probs <- c(0.025, 0.5, 0.975)
  truth <- log(qgamma(probs, a, 1))
  quad <- aghq::aghq(ff, k = 5, startingvalue = 0, control = aghq::default_control(method_summaries = "correct"))
  qs <- marginal_quantiles(quad$marginals[[1]], probs)
  # 正規化之前 k = 5 的最大誤差是 0.24（上尾 1.48 對 1.72）；之後約 0.06
  expect_lt(max(abs(qs - truth)), 0.1)
  expect_true(all(diff(qs) > 0))
})

test_that("two SR layers integrate together whatever their order", {
  code_nest <- quote({
    mu ~ dnorm(0, sd = 5)
    su ~ dunif(0, 5)
    sv ~ dunif(0, 5)
    for (s in 1:S) u[s] ~ dnorm(0, sd = su)
    for (i in 1:N) theta[i] ~ dnorm(0, sd = sv)
    for (r in 1:R) {
      y[r] ~ dbern(ilogit(mu + u[school[r]] + theta[student[r]]))
    }
  })
  set.seed(1)
  n_school <- 10
  n_per <- 4
  n_student <- n_school * n_per
  student <- rep(seq_len(n_student), each = 3)
  school <- rep(seq_len(n_school), each = n_per)[student]
  y <- rbinom(length(student), 1, plogis(0.2 + rnorm(n_school, 0, 0.8)[school] + rnorm(n_student)[student]))
  build <- function(ord) {
    jaba(code_nest, data = list(y = y), constants = list(S = n_school, N = n_student, R = length(y),
      school = school, student = student), inits = list(mu = 0.2, su = 0.8, sv = 1, u = numeric(n_school),
      theta = numeric(n_student)), fixed = c("mu", "su", "sv"), sr = ord, sr_grid = seq(-5.5, 5.5, length.out = 12))
  }
  m_school_first <- build(c("u", "theta"))
  m_student_first <- build(c("theta", "u"))
  expect_equal(m_school_first$obj$fn(m_school_first$obj$par), m_student_first$obj$fn(m_student_first$obj$par),
    tolerance = 1e-10)
  # 學校先消去時這個例子的磁帶是 6.5e6 個運算（每校人數的指數）；元素多的（學生）排前面約 7e3
  tape <- TMB:::info(m_school_first$obj$env$ADFun)$opstack_size
  expect_lt(tape, 1e5)
})
