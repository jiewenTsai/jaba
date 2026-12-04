# Ex6.15 兩層線性成長模式：重複測量（第 1 層）在人（第 2 層）之內；時間的斜率隨人變動，
# 二元的組別 d_j 調節截距與斜率。每人 2 個隨機效果：jaba 用適應性求積
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.15")
cl <- cluster_index(d$level2id)
J <- max(cl)
dj <- cluster_value(d$d_j, cl)

code <- nimbleCode({
  for (j in 1:J) {
    b0[j] ~ dnorm(0, sd = tau0)
    b1[j] ~ dnorm(k10 * b0[j], sd = tau1c)
  }
  for (i in 1:N) {
    y[i] ~ dnorm(b00 + b0[cl[i]] + (b10 + b1[cl[i]]) * time[i] + b2 * dj[cl[i]] + b3 * time[i] * dj[cl[i]],
      sd = s_y)
  }
})

dat <- list(y = d$y_i, time = d$time_i, dj = dj, cl = cl, N = nrow(d), J = J)
inits <- list(b00 = mean(d$y_i, na.rm = TRUE), s_y = 1, tau0 = 0.5, tau1c = 0.2, k10 = 0)

fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
est["var_b0"] <- est["tau0"]^2
est["cov_b01"] <- est["k10"] * est["tau0"]^2
est["var_b1"] <- est["k10"]^2 * est["tau0"]^2 + est["tau1c"]^2
est["var_e"] <- est["s_y"]^2
# 組別 d = 1 的截距與斜率（Blimp 的 SIMPLE）
est["slope_d1"] <- est["b10"] + est["b3"]
est["icept_d1"] <- est["b00"] + est["b2"]

blimp <- parse_blimp_out("6.15")
map <- list(b00 = "y_i::Intercept", b10 = "y_i::time_i", b2 = "y_i::d_j.1", b3 = "y_i::time_i*d_j.1",
  var_b0 = "y_i::L2 : Var(Intercept)", cov_b01 = "y_i::L2 : Cov(time_i,Intercept)",
  var_b1 = "y_i::L2 : Var(time_i)", var_e = "y_i::Residual Var.")
cmp <- compare_blimp(est, blimp, map)
# SIMPLE 表不在 parse_blimp_out() 讀的範圍：d_j.1 @ 1 的截距與斜率直接從輸出檔讀
out <- readLines(sort(list.files(blimp_folder("6.15"), "\\.blimp-out$", full.names = TRUE))[1])
at <- grep("time_i | d_j.1 @ 1", out, fixed = TRUE)[1]
num <- \(ln) as.numeric(strsplit(trimws(ln), "\\s+")[[1]][2:3])
ic <- num(out[at + 1])
sl <- num(out[at + 2])
cmp <- rbind(cmp, data.frame(parameter = c("icept_d1", "slope_d1"), jaba = c(est["icept_d1"], est["slope_d1"]),
  blimp = c(ic[1], sl[1]), blimp_sd = c(ic[2], sl[2]), diff_sd = NA))
cmp$diff_sd <- (cmp$jaba - cmp$blimp) / cmp$blimp_sd
write_results("ex6_15", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d$y_i)))
