# Ex4.5 名義預測變項：y ~ x + d + n（n 有 4 類，以第 1 類為參照）；d（二元）與 n（4 類）都有遺漏
# jaba 的 marginalize 每個單位只接受一個離散潛在變數，所以把 (d, n) 合成一個 8 類的 z：
#   z = 1..4 是 d = 0、n = 1..4；z = 5..8 是 d = 1、n = 1..4
# 觀察到的 d、n 只是 z 的指標（相符時機率 1 − eps，不符時 eps）
# P(d | x) 用 probit；P(n | x, d) 用多類別 logit（Blimp 用多類別 probit：預測變項模式的連結不同）
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.5")
dat <- list(y = df$y, x = df$x, xbar = mean(df$x),
  df_ = ifelse(is.na(df$d), 0, df$d), od = as.numeric(!is.na(df$d)),
  nh = outer(ifelse(is.na(df$n), 1, df$n), 1:4, "==") * 1, on = as.numeric(!is.na(df$n)),
  one_d = rep(1, nrow(df)), one_n = rep(1, nrow(df)), eps = 1e-12, N = nrow(df))

code <- nimbleCode({
  c0[1] <- 0
  c1[1] <- 0
  c2[1] <- 0
  for (i in 1:N) {
    pd[i] <- phi(a0 + a1 * (x[i] - xbar))
    for (k in 1:4) {
      e0[i, k] <- exp(c0[k] + c1[k] * (x[i] - xbar))
      e1[i, k] <- exp(c0[k] + c1[k] * (x[i] - xbar) + c2[k])
    }
    for (k in 1:4) {
      pz[i, k] <- (1 - pd[i]) * e0[i, k] / sum(e0[i, 1:4])
      pz[i, k + 4] <- pd[i] * e1[i, k] / sum(e1[i, 1:4])
    }
    z[i] ~ dcat(pz[i, 1:8])
    # z 對應的 d 與 n 的虛擬編碼。equals() 在 AD 上不能用，常數表也不能用 z[i] 動態索引，
    # 所以用算式：dz = 1(z > 4)；n 的指標用 Lagrange 多項式（在整數 1..4 上恰好是 0/1）
    dz[i] <- step(z[i] - 4.5)
    nz[i] <- z[i] - 4 * dz[i]
    n2z[i] <- (nz[i] - 1) * (nz[i] - 3) * (nz[i] - 4) / 2
    n3z[i] <- -(nz[i] - 1) * (nz[i] - 2) * (nz[i] - 4) / 2
    n4z[i] <- (nz[i] - 1) * (nz[i] - 2) * (nz[i] - 3) / 6
    n1z[i] <- 1 - n2z[i] - n3z[i] - n4z[i]
    # 觀察到的 d、n 必須和 z 相符：match = 1 表示相符
    md_[i] <- dz[i] * df_[i] + (1 - dz[i]) * (1 - df_[i])
    mn_[i] <- n1z[i] * nh[i, 1] + n2z[i] * nh[i, 2] + n3z[i] * nh[i, 3] + n4z[i] * nh[i, 4]
    one_d[i] ~ dbern(1 - od[i] * (1 - eps - (1 - 2 * eps) * md_[i]))
    one_n[i] ~ dbern(1 - on[i] * (1 - eps - (1 - 2 * eps) * mn_[i]))
    # 焦點模式
    y[i] ~ dnorm(b0 + b1 * (x[i] - xbar) + b2 * dz[i] + b3 * n2z[i] + b4 * n3z[i] + b5 * n4z[i], sd = s_y)
  }
  for (k in 2:4) {
    c0[k] ~ dnorm(0, sd = 10)
    c1[k] ~ dnorm(0, sd = 10)
    c2[k] ~ dnorm(0, sd = 10)
  }
})

fit <- jaba_ml(code, dat, inits = list(b0 = 9, s_y = 3.4))
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y")

blimp <- parse_blimp_out("4.5", 1)
map <- list(b0 = "y::Intercept", b1 = "y::x", b2 = "y::d", b3 = "y::n.2", b4 = "y::n.3", b5 = "y::n.4",
  `s_y^2` = "y::Residual Var.")
cmp <- compare_blimp(est, blimp, map)
write_results("4_5", cmp, fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "d", "n"))))
