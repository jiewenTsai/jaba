# Ex4.11 二元結果的 probit 迴歸：P(y = 1) = Phi(b0 + b1 x1c + b2 x2c + b3 d)；x1、x2 不完整
# 4.11b 另外算預測機率 Phi(b0)、Phi(b0 + b3) 與其差
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.11", 1)
id_y <- which(!is.na(df$y))
dat <- list(yo = df$y[id_y], id_y = id_y, Ny = length(id_y), x1 = df$x1, x2 = df$x2, d = df$d,
  dbar = mean(df$d), N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    x1[i] ~ dnorm(mu1 + g11 * (d[i] - dbar), sd = s_x1)
    x2[i] ~ dnorm(mu2 + g21 * (x1[i] - mu1) + g22 * (d[i] - dbar), sd = s_x2)
  }
  # 焦點模式只寫觀察到 y 的人（jaba 不接受 dbern 的資料有 NA；遺漏的 y 本來就不提供訊息）
  for (r in 1:Ny) {
    yo[r] ~ dbern(phi(b0 + b1 * (x1[id_y[r]] - mu1) + b2 * (x2[id_y[r]] - mu2) + b3 * d[id_y[r]]))
  }
})

inits <- list(mu1 = 28.6, s_x1 = 4, mu2 = 9.6, s_x2 = 3)
fit <- jaba_ml(code, dat, inits = inits)
print(fit)
est <- ml_values(fit)
est["pp_d0"] <- pnorm(est["b0"])
est["pp_d1"] <- pnorm(est["b0"] + est["b3"])
est["pp_diff"] <- est["pp_d1"] - est["pp_d0"]

map <- list(b0 = "y::Intercept", b1 = "y::x1", b2 = "y::x2", b3 = "y::d", mu1 = "x1::Grand Mean",
  mu2 = "x2::Grand Mean")
cmp <- compare_blimp(est, parse_blimp_out("4.11", 1), map)
cmp$script <- "Ex4.11a"
cmp_b <- compare_blimp(est, parse_blimp_out("4.11", 2), list(pp_d0 = "pp_d0", pp_d1 = "pp_d1", pp_diff = "pp_diff"))
cmp_b$script <- "Ex4.11b"
cmp <- rbind(cmp, cmp_b)

n_miss <- n_na(df, c("y", "x1", "x2"))
fb <- run_bayes(code, dat, n_obs = nrow(df), n_missing = n_miss, inits = inits)
cmp <- add_bayes(cmp, fb$fit)
write_results("4_11", cmp, rbind(fit_row(fit, n_obs = nrow(df), n_missing = n_miss), fb$row))
