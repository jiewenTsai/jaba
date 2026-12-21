# ECM 之後的標準誤（觀察資訊）

model_2pl_si <- jaba.ir::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  d ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
})

test_that("2PL standard errors match mirt's observed information (Oakes)", {
  skip_if_not_installed("mirt")
  d <- sim_2pl(N = 500, J = 6, seed = 3)
  fit <- cond_ecm(cond_model(model_2pl_si, d), prior = "ml", tol = 1e-11, n_nodes = 61)
  se <- cond_se(fit)
  Y <- matrix(d$y, d$N, d$J)
  mm <- mirt::mirt(as.data.frame(Y), 1, itemtype = "2PL", SE = TRUE, SE.type = "Oakes", verbose = FALSE,
    quadpts = 61, TOL = 1e-10)
  co <- mirt::coef(mm, printSE = TRUE)
  a_se <- sapply(1:d$J, \(j) co[[j]]["SE", "a1"])
  d_se <- sapply(1:d$J, \(j) co[[j]]["SE", "d"])
  a_est <- sapply(1:d$J, \(j) co[[j]]["par", "a1"])
  expect_close(fit$values$a, a_est, 1e-4)
  expect_lt(max(abs(se$se$a / a_se - 1)), 2e-3)
  expect_lt(max(abs(se$se$d / d_se - 1)), 2e-3)
  # 外積近似：同一個量級
  x <- cond_se(fit, method = "xpd")
  expect_lt(max(abs(x$se$a / se$se$a - 1)), 0.3)
  expect_equal(x$n_eval, 2 * 12 + 1)
})

test_that("fixed elements get NA and MAP uses the log posterior", {
  m <- jaba.ir::jaba_model({
    a ~ normal(1, 0.5, dim = J, lower = 0) |> fix(fa)
    d ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = a[item] * theta[person] + d[item], observed = TRUE)
  })
  dd <- sim_2pl(N = 200, J = 4, seed = 4)
  dd$fa <- c(1, NA, NA, NA)
  ml <- cond_ecm(cond_model(m, dd), prior = "ml", tol = 1e-10)
  map <- cond_ecm(cond_model(m, dd), prior = "map", tol = 1e-10)
  s_ml <- cond_se(ml)
  s_map <- cond_se(map)
  expect_true(is.na(s_ml$se$a[1]))
  expect_true(all(is.finite(s_ml$se$a[-1])))
  # 引擎 B：optimHess（梯度差分）在同一個目標函數上的共變數
  setup <- map$setup
  blocks <- map$plan[setup$params]
  u <- jaba.cond:::ecm_pack(blocks, map$values)
  free <- is.finite(u) & unlist(lapply(blocks, \(b) if (is.null(b$free)) rep(TRUE, jaba.cond:::block_n_free(b)) else b$free))
  f <- function(v) {
    w <- u
    w[free] <- v
    jaba.cond:::ecm_objective(map$cm, setup, jaba.cond:::ecm_unpack(blocks, w, map$values))$value
  }
  H <- stats::optimHess(u[free], f)
  expect_lt(max(abs(solve(-H) - s_map$vcov_free) / sqrt(outer(diag(solve(-H)), diag(solve(-H))))), 1e-3)
  expect_error(cond_se(map, method = "xpd"), "prior = \"ml\"")
})

test_that("CFA standard errors match lavaan's observed information", {
  skip_if_not_installed("lavaan")
  d <- sim_cfa(N = 300)
  d$mk <- c(1, 0, 0, 1, 0, 0)
  fit <- cond_ecm(cond_model(model_cfa_q, d), prior = "ml", tol = 1e-10, n_nodes = 5)
  se <- cond_se(fit)
  Y <- as.data.frame(matrix(d$y, d$N, d$J))
  names(Y) <- paste0("y", 1:6)
  lv <- lavaan::cfa("f1 =~ y1 + y2 + y3\nf2 =~ y4 + y5 + y6", Y, meanstructure = TRUE,
    information = "observed", likelihood = "normal")
  pe <- lavaan::parameterEstimates(lv)
  lam <- pe[pe$op == "=~" & pe$se > 0, ]
  expect_close(fit$values$lam[c(2, 3, 5, 6)], lam$est, 2e-3)
  expect_lt(max(abs(se$se$lam[c(2, 3, 5, 6)] / lam$se - 1)), 0.02)
  res <- pe[pe$op == "~~" & pe$lhs == pe$rhs & grepl("^y", pe$lhs), ]
  expect_lt(max(abs(se$se$psi / res$se - 1)), 0.02)
  nu <- pe[pe$op == "~1" & grepl("^y", pe$lhs), ]
  expect_lt(max(abs(se$se$nu / nu$se - 1)), 0.02)
  # 共變數矩陣：對角元素與共變數
  ph <- pe[pe$op == "~~" & pe$lhs %in% c("f1", "f2"), ]
  phi_se <- c(ph$se[ph$lhs == "f1" & ph$rhs == "f1"], ph$se[ph$lhs == "f1" & ph$rhs == "f2"],
    ph$se[ph$lhs == "f2" & ph$rhs == "f2"])
  expect_lt(max(abs(se$se$Phi[c(1, 2, 4)] / phi_se - 1)), 0.02)
})
