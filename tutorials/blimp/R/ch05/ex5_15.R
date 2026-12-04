# Blimp UG 5.15：潛在 × 潛在交互作用（eta_y ~ eta_x + eta_m + eta_x * eta_m），各 3 個連續指標
# 範例倉庫沒有 5.15 的 Blimp 輸出，所以這裡比較 jaba 的兩種積分：
#   A. 直接寫：每人 3 個潛在變數（jaba 改用 Laplace）
#   B. eta_y 解析積掉：給定 eta_x、eta_m，y 指標是多元常態（共變 = lam lam' + diag(s^2)），
#      只剩 2 維，用求積
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.15")
X <- as.matrix(d[, paste0("x", 1:3)])
M <- as.matrix(d[, paste0("m", 1:3)])
Y <- as.matrix(d[, paste0("y", 1:3)])
# I3：單位矩陣（當資料傳入；BUGS 的 equals() 在 RTMB 的 AD 型別上不能比較，見 notes）
dat <- list(X = X, M = M, Y = Y, N = nrow(d), J = 3, I3 = diag(3))

code_a <- nimbleCode({
  for (i in 1:N) {
    u1[i] ~ dnorm(0, sd = 1)
    u2[i] ~ dnorm(0, sd = 1)
    u3[i] ~ dnorm(0, sd = 1)
    eta_x[i] <- u1[i]
    eta_m[i] <- rho * u1[i] + sqrt(1 - rho^2) * u2[i]
    # 結構模式：潛在乘積，eta_y 的殘差變異固定為 1
    eta_y[i] <- b1 * eta_x[i] + b2 * eta_m[i] + b3 * eta_x[i] * eta_m[i] + u3[i]
    for (j in 1:J) {
      X[i, j] ~ dnorm(nu_x[j] + lam_x[j] * eta_x[i], sd = s_x[j])
      M[i, j] ~ dnorm(nu_m[j] + lam_m[j] * eta_m[i], sd = s_m[j])
      Y[i, j] ~ dnorm(nu_y[j] + lam_y[j] * eta_y[i], sd = s_y[j])
    }
  }
  lam_x[1] ~ dunif(0, 20)
  lam_m[1] ~ dunif(0, 20)
  lam_y[1] ~ dunif(0, 20)
  # 其餘負荷量也要寫先驗，否則 jaba 把它們當成常數（固定在 inits）
  for (j in 2:J) {
    lam_x[j] ~ dnorm(0, sd = 10)
    lam_m[j] ~ dnorm(0, sd = 10)
    lam_y[j] ~ dnorm(0, sd = 10)
  }
  rho ~ dunif(-1, 1)
})

code_b <- nimbleCode({
  for (i in 1:N) {
    u1[i] ~ dnorm(0, sd = 1)
    u2[i] ~ dnorm(0, sd = 1)
    eta_x[i] <- u1[i]
    eta_m[i] <- rho * u1[i] + sqrt(1 - rho^2) * u2[i]
    mu_ey[i] <- b1 * eta_x[i] + b2 * eta_m[i] + b3 * eta_x[i] * eta_m[i]
    for (j in 1:J) {
      X[i, j] ~ dnorm(nu_x[j] + lam_x[j] * eta_x[i], sd = s_x[j])
      M[i, j] ~ dnorm(nu_m[j] + lam_m[j] * eta_m[i], sd = s_m[j])
      mu_y[i, j] <- nu_y[j] + lam_y[j] * mu_ey[i]
    }
    # eta_y 的殘差（變異 1）積掉後，y 指標的共變矩陣
    Y[i, 1:J] ~ dmnorm(mu_y[i, 1:J], cov = S_y[1:J, 1:J])
  }
  for (j in 1:J) {
    for (k in 1:J) {
      S_y[j, k] <- lam_y[j] * lam_y[k] + I3[j, k] * s_y[j]^2
    }
  }
  lam_x[1] ~ dunif(0, 20)
  lam_m[1] ~ dunif(0, 20)
  lam_y[1] ~ dunif(0, 20)
  # 其餘負荷量也要寫先驗，否則 jaba 把它們當成常數（固定在 inits）
  for (j in 2:J) {
    lam_x[j] ~ dnorm(0, sd = 10)
    lam_m[j] ~ dnorm(0, sd = 10)
    lam_y[j] ~ dnorm(0, sd = 10)
  }
  rho ~ dunif(-1, 1)
})

inits <- list(nu_x = colMeans(X), nu_m = colMeans(M), nu_y = colMeans(Y), lam_x = rep(1, 3), lam_m = rep(1, 3),
  lam_y = rep(1, 3), s_x = rep(1, 3), s_m = rep(1, 3), s_y = rep(1, 3), rho = 0, b1 = 0, b2 = 0, b3 = 0)
t0 <- tic()
fit_b <- jaba_ml(code_b, dat, latent = c("u1", "u2"), inits = inits)
sec_b <- tic() - t0
print(fit_b)
t0 <- tic()
# 三個潛在變數全放 Laplace 層（jaba 的預設會把其中兩個放求積、一個放 Laplace）
dat_a <- dat
dat_a$I3 <- NULL
fit_a <- jaba_ml(code_a, dat_a, latent = list(random = c("u1", "u2", "u3")), inits = inits)
sec_a <- tic() - t0
print(fit_a)

ml_a <- ml_table(fit_a)
ml_b <- ml_table(fit_b)
keys <- c("b1", "b2", "b3", "rho", sprintf("lam_x[%d]", 1:3), sprintf("lam_m[%d]", 1:3), sprintf("lam_y[%d]", 1:3),
  sprintf("nu_y[%d]", 1:3), sprintf("s_y[%d]", 1:3))
# 對照表：「jaba」欄 = A（Laplace），參考欄 = B（eta_y 解析積分 + 2 維求積）
tab <- data.frame(parameter = keys, jaba = unname(ml_a$est[keys]), jaba_se = unname(ml_a$se[keys]),
  blimp = unname(ml_b$est[keys]), blimp_sd = unname(ml_b$se[keys]))
tab$diff_sd <- (tab$jaba - tab$blimp) / tab$blimp_sd
tab$note <- "jaba column: 3 latent per person (Laplace); reference column: eta_y integrated exactly + 2-D quadrature (SE)"
write_compare(tab, "5.15")
write_fit_rows(list(fit_row(fit_a, "A: 3 latent, Laplace", nrow(d), 0, sec_a),
  fit_row(fit_b, "B: eta_y exact, 2-D quadrature", nrow(d), 0, sec_b)), "5.15")
