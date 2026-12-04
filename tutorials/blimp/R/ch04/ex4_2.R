# Ex4.2 多分格相關（polychoric）：d1（二元）、o1（7 類）用潛在反應，y1、x1 連續；四者都有遺漏
# 寫法：四個變數（含兩個潛在反應 o1*、d1*）的多變量常態，依序寫成條件迴歸：
#   x1 → y1 | x1 → o1* | x1, y1 → d1* | x1, y1, o1*
# o1* 被 o1 的類別限制在一個區間內：用反 CDF 把它寫成標準常態潛在變數 z 的平滑函數
#   o1* = mu_o + qnorm(L + (U - L) * Phi(z))，L、U 是區間端點的 Phi 值，
# 再乘上 P(o1 = k | x1, y1) = U - L（用 zeros trick 加進對數概似）。o1 遺漏時 L = 0、U = 1。
# d1 在 o1* 給定下是 probit，直接寫 dbern(phi())。
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.2")
o1f <- ifelse(is.na(df$o1), 1, df$o1)
id_d <- which(!is.na(df$d1))
dat <- list(x1 = df$x1, y1 = df$y1, d1o = df$d1[id_d], id_d = id_d, Nd = length(id_d), o1f = o1f, oo = as.numeric(!is.na(df$o1)),
  zero = rep(0, nrow(df)), N = nrow(df))

code <- nimbleCode({
  # o1* 的門檻：tt[2] = 0（Blimp 的第一個門檻固定在 0），其餘以正的間距往上加
  tt[1] <- -30
  tt[2] <- 0
  for (k in 3:7) {
    tt[k] <- tt[k - 1] + exp(lg[k])
  }
  tt[8] <- 30
  for (i in 1:N) {
    x1[i] ~ dnorm(mx, sd = sx)
    y1[i] ~ dnorm(my + cyx * (x1[i] - mx), sd = sy)
    # o1* | x1, y1 ~ N(mu_o[i], 1)
    mu_o[i] <- mo + co1 * (x1[i] - mx) + co2 * (y1[i] - my)
    lo[i] <- (1 - oo[i]) * 0 + oo[i] * phi(tt[o1f[i]] - mu_o[i])
    up[i] <- (1 - oo[i]) * 1 + oo[i] * phi(tt[o1f[i] + 1] - mu_o[i])
    z[i] ~ dnorm(0, sd = 1)
    ostar[i] <- mu_o[i] + probit(lo[i] + (up[i] - lo[i]) * phi(z[i]))
    # P(o1 = k | x1, y1) = up - lo（遺漏時是 1）
    zero[i] ~ dpois(-log(up[i] - lo[i]))
  }
  # d1* | x1, y1, o1* ~ N(., 1)，d1 = 1(d1* > 0)。只對觀察到 d1 的人寫（jaba 不接受 dbern 的資料有 NA）
  for (r in 1:Nd) {
    d1o[r] ~ dbern(phi(md + cd1 * (x1[id_d[r]] - mx) + cd2 * (y1[id_d[r]] - my) + cd3 * (ostar[id_d[r]] - mo)))
  }
})

inits <- list(mx = 9.6, sx = 3, my = 28.6, sy = 4.4, cyx = 0.6, mo = 2.5, co1 = 0.1, co2 = 0.05,
  lg = c(NA, NA, 0, 0, 0, -0.2, -0.2), md = -0.5, cd1 = 0, cd2 = 0, cd3 = -0.4)
fit <- jaba_ml(code, dat, inits = inits, latent = "z")
print(fit)
v <- jaba_values(fit)

# 隱含的共變異矩陣：v = B v + e，Sigma = (I - B)^-1 Psi (I - B)^-T；順序 x1, y1, o1*, d1*
B <- matrix(0, 4, 4)
B[2, 1] <- v$cyx
B[3, 1:2] <- c(v$co1, v$co2)
B[4, 1:3] <- c(v$cd1, v$cd2, v$cd3)
Psi <- diag(c(v$sx^2, v$sy^2, 1, 1))
A <- solve(diag(4) - B)
S <- A %*% Psi %*% t(A)
sd_o <- sqrt(S[3, 3])
sd_d <- sqrt(S[4, 4])
R <- stats::cov2cor(S)
# 尺度：d1 的截距取邊際尺度（d1* 變異數 1）；o1 的截距與門檻取「給定其他三個變數時殘差變異數 1」的尺度。
# 這兩種尺度是由 Blimp 的輸出反推的（d1 的截距等於邊際的 probit 門檻；o1 的門檻間距比邊際尺度大）
tt <- c(0, cumsum(exp(v$lg[3:7])))
# o1* 在給定其他三個變數（x1, y1, d1*）時的殘差變異數設為 1 的尺度：先標準化，再除以條件 SD
Rs <- R
cond_var_o <- 1 - Rs[3, -3] %*% solve(Rs[-3, -3]) %*% Rs[-3, 3]
k_o <- 1 / (sd_o * sqrt(as.numeric(cond_var_o)))
est <- c(m_x1 = v$mx, var_x1 = v$sx^2, m_y1 = v$my, var_y1 = S[2, 2],
  int_d1 = v$md / sd_d, int_o1 = v$mo * k_o,
  tau2_o1 = tt[2] * k_o, tau3_o1 = tt[3] * k_o, tau4_o1 = tt[4] * k_o, tau5_o1 = tt[5] * k_o, tau6_o1 = tt[6] * k_o,
  cor_d1_o1 = R[4, 3], cor_d1_x1 = R[4, 1], cor_d1_y1 = R[4, 2], cor_o1_x1 = R[3, 1], cor_o1_y1 = R[3, 2],
  cor_x1_y1 = R[2, 1])

blimp <- parse_blimp_out("4.2")
map <- list(m_x1 = "x1::Intercept", var_x1 = "x1::Residual Var.", m_y1 = "y1::Intercept",
  var_y1 = "y1::Residual Var.", int_d1 = "d1::Intercept", int_o1 = "o1::Intercept",
  tau2_o1 = "o1::Tau 2", tau3_o1 = "o1::Tau 3", tau4_o1 = "o1::Tau 4", tau5_o1 = "o1::Tau 5", tau6_o1 = "o1::Tau 6",
  cor_d1_o1 = "y1::Cor(d1,o1)", cor_d1_x1 = "y1::Cor(d1,x1)", cor_d1_y1 = "y1::Cor(d1,y1)",
  cor_o1_x1 = "y1::Cor(o1,x1)", cor_o1_y1 = "y1::Cor(o1,y1)", cor_x1_y1 = "y1::Cor(x1,y1)")
cmp <- compare_blimp(est, blimp, map)
# 旁證：d1 與 o1 的完整個案 ML 多分格相關（polycor）
cc <- stats::na.omit(df[, c("d1", "o1")])
pc <- polycor::polychor(cc$d1, cc$o1, ML = TRUE)
cmp$note <- ""
cmp$note[cmp$parameter == "cor_d1_o1"] <- sprintf("polycor (complete pairs, ML): %.3f", pc)
cmp$note[cmp$parameter %in% c("int_o1", paste0("tau", 2:6, "_o1"))] <- "scale: o1* | x1, y1, d1* residual var 1"
write_results("4_2", cmp, fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("d1", "o1", "y1", "x1"))))
