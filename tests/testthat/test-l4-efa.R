test_that("EFA: ML fit, geomin rotation and delta-method SEs match lavaan::efa", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("GPArotation")
  hs <- lavaan::HolzingerSwineford1939
  y <- as.matrix(hs[, paste0("x", 1:9)])
  code <- nimbleCode({
    lam[1, 2] <- 0
    for (i in 1:N) {
      for (k in 1:2) {
        f[i, k] ~ dnorm(0, sd = 1)
      }
      for (j in 1:J) {
        y[i, j] ~ dnorm(nu[j] + lam[j, 1] * f[i, 1] + lam[j, 2] * f[i, 2], sd = s[j])
      }
    }
  })
  lam0 <- matrix(0.4, 9, 2)
  lam0[1, 2] <- NA
  md <- jaba(code, constants = list(N = nrow(y), J = 9), data = list(y = y),
    inits = list(nu = colMeans(y), lam = lam0, s = rep(0.8, 9)), fixed = c("nu", "lam", "s"), log_par = "s",
    random = "f")
  fit <- jaba_ml(md)
  rt <- jaba_rotate(fit, "lam", resid_sd = "s", method = "geomin", eps = 0.001)
  # jaba 的 SE 來自觀察資訊（Hessian），和 Mplus 相同；lavaan 預設用期望資訊
  ref <- suppressWarnings(lavaan::efa(data = hs[, paste0("x", 1:9)], nfactors = 2, rotation = "geomin",
    rotation.args = list(geomin.epsilon = 0.001), information = "observed", output = "lavaan"))
  std <- lavaan::standardizedSolution(ref)
  lam_ref <- matrix(std$est.std[std$op == "=~"], 9, 2)
  se_ref <- matrix(std$se[std$op == "=~"], 9, 2)
  # 因素的順序與符號由轉軸決定：依負荷的相關對齊
  perm <- apply(abs(cor(rt$loadings, lam_ref)), 2, which.max)
  sgn <- sign(diag(cor(rt$loadings[, perm], lam_ref)))
  expect_equal(-fit$nll, as.numeric(lavaan::fitMeasures(ref, "logl")), tolerance = 1e-6)
  expect_lt(max(abs(sweep(rt$loadings[, perm], 2, sgn, `*`) - lam_ref)), 2e-3)
  expect_lt(max(abs(rt$se_loadings[, perm] - se_ref)), 3e-3)
  phi_ref <- std$est.std[std$op == "~~" & std$lhs != std$rhs & std$lhs %in% c("f1", "f2")]
  expect_lt(abs(rt$phi[1, 2] * prod(sgn) - phi_ref), 2e-3)
})
