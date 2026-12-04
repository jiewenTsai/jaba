# Blimp UG 5.9：兩因素 CFA，有序指標（probit 潛在反應），因素變異數固定為 1
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.9")
X <- as.matrix(d[, paste0("x", 1:6)])   # 7 類
Y <- as.matrix(d[, paste0("y", 1:6)])   # 6 類
# 長格式，只放觀察到的反應（jaba 0.3.0 不接受有 NA 的 dcat 資料節點，見 notes）
ox <- which(!is.na(X), arr.ind = TRUE)
oy <- which(!is.na(Y), arr.ind = TRUE)
dat <- list(rx = X[ox], px = ox[, 1], ix = ox[, 2], Kx = nrow(ox),
  ry = Y[oy], py = oy[, 1], iy = oy[, 2], Ky = nrow(oy), N = nrow(d), J = 6)

code <- nimbleCode({
  for (i in 1:N) {
    z1[i] ~ dnorm(0, sd = 1)
    z2[i] ~ dnorm(0, sd = 1)
    eta_x[i] <- z1[i]
    eta_y[i] <- rho * z1[i] + sqrt(1 - rho^2) * z2[i]
  }
  # probit 有序模式：P(y <= c) = Phi(cut[c] - mu)，第一個門檻固定為 0（Blimp 的做法），截距另估
  for (k in 1:Kx) {
    mx[k] <- nu_x[ix[k]] + lam_x[ix[k]] * eta_x[px[k]]
    prx[k, 1] <- phi(-mx[k])
    for (c in 2:6) {
      prx[k, c] <- phi(cut_x[ix[k], c] - mx[k]) - phi(cut_x[ix[k], c - 1] - mx[k])
    }
    prx[k, 7] <- 1 - phi(cut_x[ix[k], 6] - mx[k])
    rx[k] ~ dcat(prx[k, 1:7])
  }
  for (k in 1:Ky) {
    my[k] <- nu_y[iy[k]] + lam_y[iy[k]] * eta_y[py[k]]
    pry[k, 1] <- phi(-my[k])
    for (c in 2:5) {
      pry[k, c] <- phi(cut_y[iy[k], c] - my[k]) - phi(cut_y[iy[k], c - 1] - my[k])
    }
    pry[k, 6] <- 1 - phi(cut_y[iy[k], 5] - my[k])
    ry[k] ~ dcat(pry[k, 1:6])
  }
  for (j in 1:J) {
    cut_x[j, 1] <- 0
    for (c in 2:6) {
      cut_x[j, c] <- cut_x[j, c - 1] + gap_x[j, c - 1]
    }
    cut_y[j, 1] <- 0
    for (c in 2:5) {
      cut_y[j, c] <- cut_y[j, c - 1] + gap_y[j, c - 1]
    }
    for (c in 1:5) {
      gap_x[j, c] ~ dunif(0, 20)
    }
    for (c in 1:4) {
      gap_y[j, c] ~ dunif(0, 20)
    }
    nu_x[j] ~ dnorm(0, sd = 10)
    nu_y[j] ~ dnorm(0, sd = 10)
  }
  lam_x[1] ~ dunif(0, 20)
  lam_y[1] ~ dunif(0, 20)
  for (j in 2:J) {
    lam_x[j] ~ dnorm(0, sd = 10)
    lam_y[j] ~ dnorm(0, sd = 10)
  }
  rho ~ dunif(-1, 1)
})

inits <- list(gap_x = matrix(0.8, 6, 5), gap_y = matrix(0.8, 6, 4), nu_x = rep(2, 6), nu_y = rep(1.5, 6),
  lam_x = rep(1, 6), lam_y = rep(1, 6), rho = 0.2)
t0 <- tic()
fit <- jaba_ml(code, dat, latent = c("z1", "z2"), inits = inits, dcat_sum_one = TRUE)
sec <- tic() - t0
print(fit)
taus <- function(p) {
  out <- c()
  for (j in 1:6) {
    tx <- cumsum(p$gap_x[j, ])
    out <- c(out, stats::setNames(tx, sprintf("x%d Tau %d", j, 2:6)))
  }
  for (j in 1:6) {
    ty <- cumsum(p$gap_y[j, ])
    out <- c(out, stats::setNames(ty, sprintf("y%d Tau %d", j, 2:5)))
  }
  out
}
ml <- ml_table(fit, taus)

blimp <- parse_blimp_out("5.9")
cf <- "Coefficients"
spec <- list(rho = bp("latenty", "Cor(latentx,latenty)"))
for (j in 1:6) {
  spec[[sprintf("nu_x[%d]", j)]] <- bp(paste0("x", j), "Intercept", cf)
  spec[[sprintf("lam_x[%d]", j)]] <- bp(paste0("x", j), "latentx", cf)
  for (c in 2:6) spec[[sprintf("x%d Tau %d", j, c)]] <- bp(paste0("x", j), sprintf("Tau %d", c))
}
for (j in 1:6) {
  spec[[sprintf("nu_y[%d]", j)]] <- bp(paste0("y", j), "Intercept", cf)
  spec[[sprintf("lam_y[%d]", j)]] <- bp(paste0("y", j), "latenty", cf)
  for (c in 2:5) spec[[sprintf("y%d Tau %d", j, c)]] <- bp(paste0("y", j), sprintf("Tau %d", c))
}
compare_and_write("5.9", ml, blimp, spec)
write_fit(fit, "5.9", n_obs = nrow(d), n_missing = sum(is.na(cbind(X, Y))), sec = sec)
