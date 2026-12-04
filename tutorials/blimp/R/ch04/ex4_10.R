# Ex4.10 曲線迴歸：y ~ x1 + x1^2 + x2 + d1 + d2；x1（連續）與 d2（二元）不完整
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.10")
dat <- list(y = df$y, x1 = df$x1, x2 = df$x2, d1 = df$d1, d2f = ifelse(is.na(df$d2), 0, df$d2), o2 = as.numeric(!is.na(df$d2)),
  x2bar = mean(df$x2), d1bar = mean(df$d1), eps = 1e-12, N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    # d2 的模式（probit 潛在反應，門檻固定在 0）
    # jaba 不接受「部分遺漏的 dbern 變數」當潛在變數（marginalize 的變數不能同時是資料），
    # 所以改寫成潛在類別 z[i]（z = 1 是 d2 = 0，z = 2 是 d2 = 1），觀察到的 d2 只是 z 的指標
    p_d2[i] <- phi(c0 + c1 * (d1[i] - d1bar) + c2 * (x2[i] - x2bar))
    pz[i, 1] <- 1 - p_d2[i]
    pz[i, 2] <- p_d2[i]
    z[i] ~ dcat(pz[i, 1:2])
    d2v[i] <- z[i] - 1
    # d2f 是把 NA 補 0 的 d2，o2 是「d2 有觀察到」；遺漏者的機率是 0，貢獻 log 1 = 0
    d2f[i] ~ dbern(o2[i] * (eps + (1 - 2 * eps) * d2v[i]))
    # x1 的模式；m1[i] 是 x1 在第 i 人的條件期望（d2 取期望值），用來算 x1 的平均數
    x1[i] ~ dnorm(a0 + a1 * (d1[i] - d1bar) + a2 * d2v[i] + a3 * (x2[i] - x2bar), sd = s_x1)
    m1[i] <- a0 + a1 * (d1[i] - d1bar) + a2 * p_d2[i] + a3 * (x2[i] - x2bar)
    # 焦點模式：x1 以模式的平均數 mu1 置中
    y[i] ~ dnorm(b0 + b1 * (x1[i] - mu1) + b2 * (x1[i] - mu1)^2 + b3 * (x2[i] - x2bar) +
      b4 * d1[i] + b5 * d2v[i], sd = s_y)
  }
  mu1 <- mean(m1[1:N])
})

fit <- jaba_ml(code, dat, inits = list(a0 = 18, s_x1 = 7, b0 = 60, s_y = 7))
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y")
est <- add_var(est, "s_x1")
# mu1 是導出量
v <- jaba_values(fit)
est["mu1"] <- mean(v$a0 + v$a1 * (dat$d1 - dat$d1bar) + v$a2 * pnorm(v$c0 + v$c1 * (dat$d1 - dat$d1bar) +
  v$c2 * (dat$x2 - dat$x2bar)) + v$a3 * (dat$x2 - dat$x2bar))

blimp <- parse_blimp_out("4.10")
map <- list(b0 = "y::Intercept", b1 = "y::x1", b2 = "y::(x1^2)", b3 = "y::x2", b4 = "y::d1", b5 = "y::d2",
  `s_y^2` = "y::Residual Var.", mu1 = "x1::Grand Mean", `s_x1^2` = "x1::Residual Var.")
cmp <- compare_blimp(est, blimp, map)
write_results("4_10", cmp, fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "x1", "d2"))))
