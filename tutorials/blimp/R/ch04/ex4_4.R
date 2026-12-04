# Ex4.4 模式為本的多重插補：jaba 不插補，直接用 4.3 的同一個模式把遺漏值積分掉
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.4")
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

blimp <- parse_blimp_out("4.4")
map <- list(b0 = "y::Intercept", b1 = "y::x1", b2 = "y::x2", b3 = "y::d", `s_y^2` = "y::Residual Var.",
  mu1 = "x1::Grand Mean", mu2 = "x2::Grand Mean")
cmp <- compare_blimp(est, blimp, map)

n_miss <- n_na(df, c("y", "x1", "x2"))

# 對照：Blimp 存下的 20 組插補資料各跑 lm()，點估計取平均（Rubin 合併的點估計）
imps <- utils::read.table(file.path(blimp_folder("4.4"), "imps.dat"))
names(imps) <- c("imputation", "id", "n1", "d1", "o1", "y", "x1", "d", "x2", "x3")
mi <- t(vapply(split(imps, imps$imputation), \(m) {
  m$x1c <- m$x1 - mean(m$x1)
  m$x2c <- m$x2 - mean(m$x2)
  f <- stats::lm(y ~ x1c + x2c + d, data = m)
  c(stats::coef(f), sigma2 = sum(stats::residuals(f)^2) / f$df.residual)
}, numeric(5)))
mi_pool <- colMeans(mi)
cmp$mi_pooled <- c(mi_pool[1:4], mi_pool[5], NA, NA)

write_results("4_4", cmp, rbind(fit_row(fit, n_obs = nrow(df), n_missing = n_miss)))
