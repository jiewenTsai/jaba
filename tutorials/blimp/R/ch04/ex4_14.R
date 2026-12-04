# Ex4.14 多類別結果的 logistic 迴歸：y 有 3 類，第 1 類為參照；x1 不完整，x2、x3 完整；三個預測變項都置中
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.14")
id_y <- which(!is.na(df$y))
dat <- list(yo = df$y[id_y], id_y = id_y, Ny = length(id_y), x1 = df$x1,
  x2c = df$x2 - mean(df$x2), x3c = df$x3 - mean(df$x3), N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    x1[i] ~ dnorm(mu1 + g1 * x2c[i] + g2 * x3c[i], sd = s_x1)
  }
  for (r in 1:Ny) {
    e[r, 1] <- 1
    for (k in 2:3) {
      e[r, k] <- exp(b0[k] + b1[k] * (x1[id_y[r]] - mu1) + b2[k] * x2c[id_y[r]] + b3[k] * x3c[id_y[r]])
    }
    yo[r] ~ dcat(e[r, 1:3])
  }
  for (k in 2:3) {
    b0[k] ~ dnorm(0, sd = 10)
    b1[k] ~ dnorm(0, sd = 10)
    b2[k] ~ dnorm(0, sd = 10)
    b3[k] ~ dnorm(0, sd = 10)
  }
})

fit <- jaba_ml(code, dat, inits = list(mu1 = 11.5, s_x1 = 3.3))
print(fit)
est <- ml_values(fit)

blimp <- parse_blimp_out("4.14")
pk <- \(p, k) blimp_pick(blimp, "logit(y)", p, k, section = "Coefficients")
rows <- list(`b0[2]` = pk("Intercept", 1), `b1[2]` = pk("x1", 1), `b2[2]` = pk("x2", 1), `b3[2]` = pk("x3", 1),
  `b0[3]` = pk("Intercept", 2), `b1[3]` = pk("x1", 2), `b2[3]` = pk("x2", 2), `b3[3]` = pk("x3", 2),
  mu1 = blimp_pick(blimp, "x1", "Grand Mean"))
cmp <- compare_rows(est, rows)
write_results("4_14", cmp, fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "x1"))))
