# Blimp UG 5.7：兩因素 CFA，連續指標，因素變異數固定為 1，因素相關
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.7")
X <- as.matrix(d[, paste0("x", 1:6)])
Y <- as.matrix(d[, paste0("y", 1:6)])
dat <- list(X = X, Y = Y, N = nrow(d), J = 6)

code <- nimbleCode({
  for (i in 1:N) {
    # 非中心化：z1、z2 獨立標準常態，eta_x = z1，eta_y 與 eta_x 相關 rho
    z1[i] ~ dnorm(0, sd = 1)
    z2[i] ~ dnorm(0, sd = 1)
    eta_x[i] <- z1[i]
    eta_y[i] <- rho * z1[i] + sqrt(1 - rho^2) * z2[i]
    for (j in 1:J) {
      X[i, j] ~ dnorm(nu_x[j] + lam_x[j] * eta_x[i], sd = s_x[j])
      Y[i, j] ~ dnorm(nu_y[j] + lam_y[j] * eta_y[i], sd = s_y[j])
    }
  }
  # 第一個負荷量為正（Blimp 的 truncate(0, Inf) 先驗），固定因素的正負號
  lam_x[1] ~ dunif(0, 20)
  lam_y[1] ~ dunif(0, 20)
  for (j in 2:J) {
    lam_x[j] ~ dnorm(0, sd = 10)
    lam_y[j] ~ dnorm(0, sd = 10)
  }
  for (j in 1:J) {
    nu_x[j] ~ dnorm(0, sd = 100)
    nu_y[j] ~ dnorm(0, sd = 100)
    s_x[j] ~ dunif(0, 100)
    s_y[j] ~ dunif(0, 100)
  }
  rho ~ dunif(-1, 1)
})

inits <- list(lam_x = rep(1, 6), lam_y = rep(1, 6), nu_x = colMeans(X, na.rm = TRUE),
  nu_y = colMeans(Y, na.rm = TRUE), s_x = rep(1, 6), s_y = rep(1, 6), rho = 0.2)
t0 <- tic()
fit <- jaba_ml(code, dat, latent = c("z1", "z2"), inits = inits)
sec <- tic() - t0
print(fit)
ml <- ml_table(fit, \(p) c(stats::setNames(p$s_x^2, sprintf("s_x2[%d]", 1:6)),
  stats::setNames(p$s_y^2, sprintf("s_y2[%d]", 1:6))))

blimp <- parse_blimp_out("5.7")
cf <- "Coefficients"
spec <- list(rho = bp("latenty", "Cor(latentx,latenty)"))
for (j in 1:6) {
  spec[[sprintf("nu_x[%d]", j)]] <- bp(paste0("x", j), "Intercept", cf)
  spec[[sprintf("lam_x[%d]", j)]] <- bp(paste0("x", j), "latentx", cf)
  spec[[sprintf("s_x2[%d]", j)]] <- bp(paste0("x", j), "Residual Var.")
}
for (j in 1:6) {
  spec[[sprintf("nu_y[%d]", j)]] <- bp(paste0("y", j), "Intercept", cf)
  spec[[sprintf("lam_y[%d]", j)]] <- bp(paste0("y", j), "latenty", cf)
  spec[[sprintf("s_y2[%d]", j)]] <- bp(paste0("y", j), "Residual Var.")
}
compare_and_write("5.7", ml, blimp, spec)
write_fit(fit, "5.7", n_obs = nrow(d), n_missing = sum(is.na(cbind(X, Y))), sec = sec)
