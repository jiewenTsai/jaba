# Ex4.13 二元結果的 logistic 迴歸：logit P(y = 1) = b0 + b1 x1c + b2 x2c + b3 d；x1、x2 不完整
# 4.13b（NOMINAL: y）是同一個模式，但 Blimp 附的 4.13b 輸出只有表頭（沒有估計值）；4.13c 沒有輸出。
# 4.13c 的預測機率 ilogit(b0)、ilogit(b0 + b3) 照算，但沒有 Blimp 的值可比
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.13", 1)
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
    yo[r] ~ dbern(ilogit(b0 + b1 * (x1[id_y[r]] - mu1) + b2 * (x2[id_y[r]] - mu2) + b3 * d[id_y[r]]))
  }
})

inits <- list(mu1 = 28.6, s_x1 = 4, mu2 = 9.6, s_x2 = 3)
fit <- jaba_ml(code, dat, inits = inits)
print(fit)
est <- ml_values(fit)
est["pp_d0"] <- plogis(est["b0"])
est["pp_d1"] <- plogis(est["b0"] + est["b3"])
est["pp_diff"] <- est["pp_d1"] - est["pp_d0"]

map <- list(b0 = "logit(y)::Intercept", b1 = "logit(y)::x1", b2 = "logit(y)::x2", b3 = "logit(y)::d", mu1 = "x1::Grand Mean",
  mu2 = "x2::Grand Mean")
cmp <- compare_blimp(est, parse_blimp_out("4.13", 1), map)
cmp$script <- "Ex4.13a"
# 4.13c：沒有 Blimp 輸出，只列 jaba 的值
cmp_c <- data.frame(parameter = c("pp_d0", "pp_d1", "pp_diff"), jaba = unname(est[c("pp_d0", "pp_d1", "pp_diff")]),
  blimp = NA, blimp_sd = NA, diff_sd = NA, script = "Ex4.13c (no Blimp output)")
cmp <- rbind(cmp, cmp_c)

n_miss <- n_na(df, c("y", "x1", "x2"))
fb <- run_bayes(code, dat, n_obs = nrow(df), n_missing = n_miss, inits = inits)
cmp <- add_bayes(cmp, fb$fit)
write_results("4_13", cmp, rbind(fit_row(fit, n_obs = nrow(df), n_missing = n_miss), fb$row))
