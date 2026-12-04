# Ex4.7 輔助變項：焦點模式 y ~ x d，輔助變項 a1、a2（連續）、a3（二元 probit）依序以 y、x、d 為預測變項
# x 以模式估計的平均數置中（所有模式都用置中的 x）；x、y、a1、a2 有遺漏，d、a3 完整
# 注意：Blimp 4.7a 的輸出把 a3 的模式列成 a3 ~ a1 a2 x d（少了腳本裡的 y）；4.7b 是 a3 ~ a2 a1 y x d。
# 這裡兩個版本都跑，各自對照
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.7")
dat <- list(y = df$y, x = df$x, a1 = df$a1, a2 = df$a2, a3 = df$a3, d = df$d, dbar = mean(df$d), N = nrow(df))

code_b <- nimbleCode({
  for (i in 1:N) {
    x[i] ~ dnorm(mu_x + gx * (d[i] - dbar), sd = s_x)
    y[i] ~ dnorm(b0 + b1 * (x[i] - mu_x) + b2 * d[i], sd = s_y)
    a1[i] ~ dnorm(g10 + g11 * y[i] + g12 * (x[i] - mu_x) + g13 * d[i], sd = s_a1)
    a2[i] ~ dnorm(g20 + g21 * a1[i] + g22 * y[i] + g23 * (x[i] - mu_x) + g24 * d[i], sd = s_a2)
    a3[i] ~ dbern(phi(g30 + g31 * a1[i] + g32 * a2[i] + g33 * y[i] + g34 * (x[i] - mu_x) + g35 * d[i]))
  }
})
# 4.7a：a3 的模式沒有 y（照 Blimp 實際估計的模式）
code_a <- nimbleCode({
  for (i in 1:N) {
    x[i] ~ dnorm(mu_x + gx * (d[i] - dbar), sd = s_x)
    y[i] ~ dnorm(b0 + b1 * (x[i] - mu_x) + b2 * d[i], sd = s_y)
    a1[i] ~ dnorm(g10 + g11 * y[i] + g12 * (x[i] - mu_x) + g13 * d[i], sd = s_a1)
    a2[i] ~ dnorm(g20 + g21 * a1[i] + g22 * y[i] + g23 * (x[i] - mu_x) + g24 * d[i], sd = s_a2)
    a3[i] ~ dbern(phi(g30 + g31 * a1[i] + g32 * a2[i] + g34 * (x[i] - mu_x) + g35 * d[i]))
  }
})

inits <- list(mu_x = 5.4, s_x = 0.9, b0 = 4.4, s_y = 1.4, s_a1 = 1, s_a2 = 0.9)
map <- list(b0 = "y::Intercept", b1 = "y::x", b2 = "y::d", `s_y^2` = "y::Residual Var.",
  g10 = "a1::Intercept", g11 = "a1::y", g12 = "a1::x", g13 = "a1::d", `s_a1^2` = "a1::Residual Var.",
  g20 = "a2::Intercept", g21 = "a2::a1", g22 = "a2::y", g23 = "a2::x", g24 = "a2::d", `s_a2^2` = "a2::Residual Var.",
  g30 = "a3::Intercept", g31 = "a3::a1", g32 = "a3::a2", g33 = "a3::y", g34 = "a3::x", g35 = "a3::d",
  mu_x = "x::Grand Mean", `s_x^2` = "x::Residual Var.")

run_one <- function(code, k, label) {
  fit <- jaba_ml(code, dat, inits = inits)
  print(fit)
  est <- ml_values(fit)
  for (s in c("s_y", "s_a1", "s_a2", "s_x")) est <- add_var(est, s)
  m <- if (label == "Ex4.7a") map[names(map) != "g33"] else map
  cmp <- compare_blimp(est, parse_blimp_out("4.7", k), m)
  cmp$script <- label
  list(cmp = cmp, row = cbind(fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("x", "y", "a1", "a2"))),
    script = label))
}
ra <- run_one(code_a, 1, "Ex4.7a")
rb <- run_one(code_b, 2, "Ex4.7b")
write_results("4_7", rbind(ra$cmp, rb$cmp), rbind(ra$row, rb$row))
