# Ex4.19 偏態預測變項與 Yeo–Johnson 轉換：logit P(y = 1) = b0 + b1 x1 + b2 x2 + b3 d1 + b4 d2，
# x2 的模式寫在轉換後的尺度：YJ(x2 - c; lambda) ~ N(g0 + g1 x1 + g2 d1, s)；d2 ~ x2 x1 d1（probit）。
# x1、d1 完整；x2、d2、y 不完整。c：腳本寫 15，但 Blimp 附的輸出是 yjt(x2-15.5)，這裡用 15.5 以便對照。
#
# BUGS 沒有 YJ 分配，所以分兩種人寫：
#   x2 觀察到：x2 是資料，對數密度 log N(YJ(x2 - c) | mu, s) + log |dYJ/dx| 用 zeros trick 加進目標函數
#     （x2 - c 的正負號由資料決定，log(1 + |x2 - c|) 是常數，所以轉換和 Jacobian 都是 lambda 的平滑函數）
#   x2 遺漏：轉換後的值是常態，寫成 t = mu + s * w，w ~ N(0, 1)（潛在、求積），x2 = c + YJ^{-1}(t)；
#     變數本身就是常態潛在變數的函數，不需要 Jacobian
# 之後的 d2、y 模式分「x2 觀察到／遺漏」兩組人各寫一次（避免不同人共用同一個潛在變數）
source("tutorials/blimp/R/ch04/ex4_common.R")

df0 <- read_blimp("4.19")
cc <- 15.5
# 人重新排序：x2 觀察到的在前（1..No），遺漏的在後（No+1..N）；只影響索引，不影響估計
df <- df0[order(is.na(df0$x2)), ]
No <- sum(!is.na(df$x2))
N <- nrow(df)
a_o <- df$x2[1:No] - cc
iy <- which(!is.na(df$y))
dat <- list(x2 = df$x2[1:No], lao = log(1 + abs(a_o)), poso = as.numeric(a_o >= 0), x1 = df$x1, d1 = df$d1,
  d2f = ifelse(is.na(df$d2), 0, df$d2), od2 = as.numeric(!is.na(df$d2)), zero = rep(0, No),
  yo = df$y[iy], iy = iy, Ny = length(iy), No = No, N = N, cc = cc, eps = 1e-12, C = 20)

code <- nimbleCode({
  # x2 觀察到：轉換後常態的密度 + Jacobian（zeros trick）
  for (i in 1:No) {
    tro[i] <- poso[i] * (exp(lam * lao[i]) - 1) / lam - (1 - poso[i]) * (exp((2 - lam) * lao[i]) - 1) / (2 - lam)
    ljo[i] <- (2 * poso[i] - 1) * (lam - 1) * lao[i]
    llx[i] <- -log(s_x) - 0.9189385 - 0.5 * pow((tro[i] - (g0 + g1 * x1[i] + g2 * d1[i])) / s_x, 2) + ljo[i]
    zero[i] ~ dpois(C - llx[i])
    x2a[i] <- x2[i]
  }
  # x2 遺漏：轉換後的值 t = mu + s * w，x2 = c + YJ^{-1}(t)
  for (i in (No + 1):N) {
    w[i] ~ dnorm(0, sd = 1)
    tm[i] <- g0 + g1 * x1[i] + g2 * d1[i] + s_x * w[i]
    pm[i] <- step(tm[i])
    x2a[i] <- cc + pm[i] * (exp(log(1 + lam * abs(tm[i])) / lam) - 1) -
      (1 - pm[i]) * (exp(log(1 + (2 - lam) * abs(tm[i])) / (2 - lam)) - 1)
  }
  # d2 | x2, x1, d1（probit），遺漏用潛在類別 z
  for (i in 1:N) {
    pd[i] <- phi(c0 + c1 * x2a[i] + c2 * x1[i] + c3 * d1[i])
    pz[i, 1] <- 1 - pd[i]
    pz[i, 2] <- pd[i]
    z[i] ~ dcat(pz[i, 1:2])
    d2v[i] <- z[i] - 1
    d2f[i] ~ dbern(od2[i] * (eps + (1 - 2 * eps) * d2v[i]))
  }
  # 焦點模式（logit）
  for (r in 1:Ny) {
    yo[r] ~ dbern(ilogit(b0 + b1 * x1[iy[r]] + b2 * x2a[iy[r]] + b3 * d1[iy[r]] + b4 * d2v[iy[r]]))
  }
  lam ~ dunif(0.05, 1.95)
})

inits <- list(lam = 0.8, g0 = -1.4, g1 = 0.08, g2 = -1.3, s_x = 3.2, b0 = -1.4, b1 = 0, b2 = 0, b3 = 0, b4 = 0,
  c0 = 0, c1 = 0, c2 = 0, c3 = 0)
fit <- jaba_ml(code, dat, inits = inits, latent = "w")
# 第一輪停在梯度 ~5e-3（YJ 反函數在 t = 0 的二階導數不連續）；從第一輪的解再跑一次
fit <- jaba_ml(code, dat, inits = jaba_values(fit), latent = "w")
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_x")

blimp <- parse_blimp_out("4.19")
yb <- "yjt(x2-15.5)"
map <- list(b0 = "logit(y)::Intercept", b1 = "logit(y)::x1", b2 = "logit(y)::x2", b3 = "logit(y)::d1",
  b4 = "logit(y)::d2", c0 = "d2::Intercept", c1 = "d2::x2", c2 = "d2::x1", c3 = "d2::d1",
  g0 = paste0(yb, "::Intercept"), g1 = paste0(yb, "::x1"), g2 = paste0(yb, "::d1"),
  `s_x^2` = paste0(yb, "::Residual Var."), lam = paste0(yb, "::Yeo-Johnson (lambda)"))
cmp <- compare_blimp(est, blimp, map)
row <- fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "x2", "d2")))
row$neg_loglik <- row$neg_loglik - dat$C * No
write_results("4_19", cmp, row)
