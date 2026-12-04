# Ex4.3 線性迴歸：y ~ x1 x2 d，x1、x2 不完整且以模式估計的平均數置中
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.3")
dat <- list(y = df$y, x1 = df$x1, x2 = df$x2, d = df$d, dbar = mean(df$d), N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    # 焦點模式（x1、x2 以各自模式的平均數 mu1、mu2 置中）
    y[i] ~ dnorm(b0 + b1 * (x1[i] - mu1) + b2 * (x2[i] - mu2) + b3 * d[i], sd = s_y)
    # 不完整預測變項的模式（依序分解：x1 | d，再 x2 | x1, d）
    x1[i] ~ dnorm(mu1 + g11 * (d[i] - dbar), sd = s_x1)
    x2[i] ~ dnorm(mu2 + g21 * (x1[i] - mu1) + g22 * (d[i] - dbar), sd = s_x2)
  }
})

fit <- jaba_ml(code, dat)
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y")

blimp <- parse_blimp_out("4.3")
map <- list(b0 = "y::Intercept", b1 = "y::x1", b2 = "y::x2", b3 = "y::d", `s_y^2` = "y::Residual Var.",
  mu1 = "x1::Grand Mean", mu2 = "x2::Grand Mean")
cmp <- compare_blimp(est, blimp, map)

# Bayes（ELGM）：外層參數不多，跑得動
n_miss <- n_na(df, c("y", "x1", "x2"))
fb <- run_bayes(code, dat, n_obs = nrow(df), n_missing = n_miss)
cmp <- add_bayes(cmp, fb$fit)

write_results("4_3", cmp, rbind(fit_row(fit, n_obs = nrow(df), n_missing = n_miss), fb$row))
