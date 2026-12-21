# 個人分數：Warm WLE、Jeffreys MAP、MAP

# 只要 setup：跑一次迭代，再把題目參數換成外部套件的估計值
shell_fit <- function(m, d) cond_ecm(cond_model(m, d), prior = "ml", max_iter = 1)

test_that("PCM WLE and its SE equal TAM::tam.wle(), and equal the Jeffreys MAP", {
  skip_if_not_installed("TAM")
  d <- sim_poly(N = 300, type = "pcm")
  tam <- TAM::tam.mml(d$wide, verbose = FALSE)
  f <- shell_fit(model_pcm, d)
  # TAM：θ ~ N(0, σ²)，相鄰類別 logit θ - δ。本模型 s (θ' - d)，θ = s θ'
  s <- sqrt(tam$variance[1])
  ax <- as.matrix(tam$item[, grep("AXsi_.Cat", names(tam$item))])
  f$values$s <- s
  f$values$d[] <- t(apply(ax, 1, \(r) diff(c(0, r)))) / s
  invisible(utils::capture.output(tw <- TAM::tam.wle(tam, progress = FALSE)))
  wle <- cond_scores(f, "wle")
  expect_close(wle$theta * s, tw$theta, 1e-5)
  expect_close(wle$se * s, tw$error, 1e-4)
  expect_close(cond_scores(f, "jeffreys")$theta, wle$theta, 1e-6)
})

test_that("GRM and GPCM WLE and MAP equal mirt::fscores()", {
  skip_if_not_installed("mirt")
  for (w in c("grm", "gpcm")) {
    d <- sim_poly(N = 300, type = w)
    mm <- mirt::mirt(as.data.frame(d$wide), 1, c(grm = "graded", gpcm = "gpcm")[[w]], verbose = FALSE)
    pars <- mirt::coef(mm, IRTpars = TRUE, simplify = TRUE)$items
    b <- pars[, grep("^b", colnames(pars))]
    f <- shell_fit(get(paste0("model_", w)), d)
    f$values$a[] <- pars[, "a"]
    if (w == "grm") f$values$cc[] <- pars[, "a"] * b else f$values$d[] <- b
    expect_close(cond_scores(f, "wle")$theta, mirt::fscores(mm, method = "WLE")[, 1], 1e-4)
    expect_close(cond_scores(f, "map")$theta, mirt::fscores(mm, method = "MAP")[, 1], 1e-4)
    # logit 累積模型：Jeffreys MAP 和 Warm WLE 相同（Σ p l' l'' = 0）
    expect_close(cond_scores(f, "jeffreys")$theta, cond_scores(f, "wle")$theta, 1e-6)
  }
})

test_that("probit cumulative responses: Jeffreys MAP differs from Warm WLE", {
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 1, dim = J, lower = 0)
    cc ~ normal(0, 3, dim = c(J, L)) |> ordered(axis = 2)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ ordered_probit(eta = a[item] * theta[person], cutpoints = cc[item, ], observed = TRUE)
  })
  d <- sim_poly(N = 40, type = "grm")
  f <- shell_fit(m, d)
  f$values$a[] <- 1.3
  f$values$cc[] <- matrix(c(-1, 0.2, 1), d$J, d$L, byrow = TRUE)
  expect_gt(max(abs(cond_scores(f, "jeffreys")$theta - cond_scores(f, "wle")$theta)), 1e-3)
})
