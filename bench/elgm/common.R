# ELGM 基準測試的共用模式與資料。從套件根目錄執行：Rscript bench/elgm/grids.R
# 四個例子涵蓋外層維度 d = 2、7、16 與三種內層（無、Laplace、適應性求積）
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
suppressMessages(pkgload::load_all(".", quiet = TRUE))

bench_cores <- as.integer(Sys.getenv("BENCH_CORES", "6"))

# eight schools（Rubin, 1981）：d = 2，tau 的後驗偏斜、原尺度眾數在邊界 0。參考值用 (mu, tau) 細格點暴力積分
bench_eight <- function() {
  src <- readLines("tests/testthat/test-l3-latent.R")
  env <- new.env()
  eval(parse(text = src[1:grep("^test_that", src)[1] - 1]), env)
  dat <- env$eight_schools()
  ref <- env$eight_reference(dat)
  list(name = "eight schools", d = 2, model = jaba(env$eight_code, dat, bayes = TRUE),
    ref = c(mu = ref$mu, tau = ref$tau))
}

# logistic GLMM，隨機截距用 Laplace：d = 7（截距、5 個斜率、tau），25 群、每群 6 到 16 筆
bench_glmm <- function() {
  set.seed(3)
  n_g <- 25
  g <- rep(seq_len(n_g), sample(6:16, n_g, replace = TRUE))
  n <- length(g)
  xm <- matrix(rnorm(n * 5), n)
  y <- rbinom(n, 1, plogis(-0.5 + xm %*% c(1, -0.5, 0.3, 0, 0.6) + rnorm(n_g, 0, 1)[g]))
  glmm <- jaba_model({
    b0 ~ normal(0, 5)
    b ~ normal(0, 5, dim = 5)
    tau ~ half_normal(2)
    u ~ normal(0, tau, dim = n_g) |> laplace()
    y ~ bernoulli(logit = b0 + X %*% b + u[g])
  })
  list(name = "GLMM", d = 7, model = jaba(glmm, data = list(y = y, X = xm, g = g, n_g = n_g), bayes = TRUE))
}

# 2PL，theta 用適應性 Gauss–Hermite（10 點）：d = 16，3000 人 8 題
bench_2pl <- function() {
  twopl <- jaba_model({
    a ~ lognormal(0, 1, dim = n_item)
    b ~ normal(0, 5, dim = n_item)
    theta ~ normal(0, 1, dim = n) |> quadrature()
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]))
  })
  set.seed(2)
  n <- 3000
  j <- 8
  th <- rnorm(n)
  a <- runif(j, 0.7, 2)
  b <- rnorm(j)
  yy <- matrix(rbinom(n * j, 1, plogis(outer(th, b, "-") * rep(a, each = n))), n)
  dat <- list(y = as.vector(yy), person = rep(seq_len(n), j), item = rep(seq_len(j), each = n), n = n, n_item = j)
  list(name = "2PL", d = 16, model = jaba(twopl, data = dat, bayes = TRUE))
}

tic <- function() proc.time()[["elapsed"]]
