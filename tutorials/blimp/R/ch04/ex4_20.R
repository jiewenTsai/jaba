# Ex4.20 偏態結果與 Yeo–Johnson 轉換：YJ(y - 9; lambda) = b0 + b1 x1c + b2 x2c + b3 d + e，e ~ N(0, s^2)
# x1 完整；x2（連續）與 d（二元）不完整；y 遺漏的人不提供訊息
# 觀察到的 y：對數密度 log N(YJ(y - 9) | mu, s) + log |dYJ/dy|，用 zeros trick 加進目標函數
# 4.20b 是同一個模式加上存插補檔（NIMPS、SAVE），對照它的輸出
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.20", 1)
cc <- 9
a <- ifelse(is.na(df$y), 0, df$y - cc)
dat <- list(oy = as.numeric(!is.na(df$y)), la = log(1 + abs(a)), pos = as.numeric(a >= 0), x2 = df$x2,
  x1c = df$x1 - mean(df$x1), d_f = ifelse(is.na(df$d), 0, df$d), od = as.numeric(!is.na(df$d)),
  zero = rep(0, nrow(df)), eps = 1e-12, C = 20, N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    # d | x1（probit），遺漏用潛在類別 z
    p_d[i] <- phi(c0 + c1 * x1c[i])
    pz[i, 1] <- 1 - p_d[i]
    pz[i, 2] <- p_d[i]
    z[i] ~ dcat(pz[i, 1:2])
    dv[i] <- z[i] - 1
    d_f[i] ~ dbern(od[i] * (eps + (1 - 2 * eps) * dv[i]))
    # x2 | x1, d
    x2[i] ~ dnorm(a0 + a1 * x1c[i] + a2 * dv[i], sd = s_x2)
    m2[i] <- a0 + a1 * x1c[i] + a2 * p_d[i]
    # 焦點模式：YJ 轉換後的 y 是常態
    t[i] <- pos[i] * (exp(lam * la[i]) - 1) / lam - (1 - pos[i]) * (exp((2 - lam) * la[i]) - 1) / (2 - lam)
    lj[i] <- (2 * pos[i] - 1) * (lam - 1) * la[i]
    ll[i] <- -log(s_y) - 0.9189385 - 0.5 * pow((t[i] - (b0 + b1 * x1c[i] + b2 * (x2[i] - mu2) + b3 * dv[i])) / s_y, 2) +
      lj[i]
    zero[i] ~ dpois(C - oy[i] * ll[i])
  }
  mu2 <- mean(m2[1:N])
  lam ~ dunif(0.05, 1.95)
})

inits <- list(lam = 0.6, b0 = -1, s_y = 2.5, a0 = 8.4, s_x2 = 3.4, c0 = 0, c1 = 0, a1 = 0, a2 = 0,
  b1 = 0, b2 = 0, b3 = 0)
fit <- jaba_ml(code, dat, inits = inits)
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y")
v <- jaba_values(fit)
est["mu2"] <- mean(v$a0 + v$a1 * dat$x1c + v$a2 * pnorm(v$c0 + v$c1 * dat$x1c))

yb <- "yjt(y-9)"
cmps <- lapply(1:2, \(k) {
  dn <- "d"
  map <- list(b0 = paste0(yb, "::Intercept"), b1 = paste0(yb, "::x1"), b2 = paste0(yb, "::x2"),
    b3 = paste0(yb, "::", dn), `s_y^2` = paste0(yb, "::Residual Var."), lam = paste0(yb, "::Yeo-Johnson (lambda)"),
    mu2 = "x2::Grand Mean")
  cmp <- compare_blimp(est, parse_blimp_out("4.20", k), map)
  cmp$script <- c("Ex4.20a", "Ex4.20b")[k]
  cmp
})
row <- fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "x2", "d")))
row$neg_loglik <- row$neg_loglik - dat$C * dat$N
write_results("4_20", do.call(rbind, cmps), row)
