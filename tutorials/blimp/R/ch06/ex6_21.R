# Ex6.21 離散時間存活模式：每人每期一列（人–期資料），y_i = 1 表示事件在這一期發生。
# logit 的基準危險率每期一個參數（alpha_t，沒有共同截距）；6.21b 再加人層的 d_j 與 x_j（總平均數置中）。
# Blimp 用 "| 1@0" 拿掉隨機截距，所以這是一般的 logistic 迴歸，沒有潛在變數
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.21")

code_a <- nimbleCode({
  for (i in 1:N) {
    y[i] ~ dbern(ilogit(alpha[time[i]]))
  }
  for (t in 1:6) {
    alpha[t] ~ dnorm(0, sd = 10)
    hazard[t] <- ilogit(alpha[t])
  }
})

code_b <- nimbleCode({
  for (i in 1:N) {
    y[i] ~ dbern(ilogit(alpha[time[i]] + b_d * dj[i] + b_x * (xj[i] - x_bar)))
  }
  for (t in 1:6) {
    alpha[t] ~ dnorm(0, sd = 10)
  }
  b_d ~ dnorm(0, sd = 10)
  b_x ~ dnorm(0, sd = 10)
})

# x_j 以人（不是人–期）的平均數置中
x_person <- d$x_j[!duplicated(d$level2id)]
dat <- list(y = d$y_i, time = d$time_i, N = nrow(d))
fit_a <- timed_ml(code_a, dat)
print(fit_a)
dat_b <- c(dat, list(dj = d$d_j, xj = d$x_j, x_bar = mean(x_person)))
fit_b <- timed_ml(code_b, dat_b)
print(fit_b)

ea <- flat_values(fit_a)
for (t in 1:6) ea[sprintf("hazard[%d]", t)] <- stats::plogis(ea[sprintf("alpha[%d]", t)])
eb <- flat_values(fit_b)

map_a <- list()
map_b <- list(b_d = "d_j", b_x = "x_j")
for (t in 1:6) {
  map_a[[sprintf("alpha[%d]", t)]] <- sprintf("(time_i==%d)", t)
  map_a[[sprintf("hazard[%d]", t)]] <- sprintf("hazard.%d", t)
  map_b[[sprintf("alpha[%d]", t)]] <- sprintf("(time_i==%d)", t)
}
cmp_a <- compare_blimp(ea, parse_blimp_out("6.21", 1), map_a)
cmp_a$model <- "6.21a"
cmp_b <- compare_blimp(eb, parse_blimp_out("6.21", 2), map_b)
cmp_b$model <- "6.21b"
cmp <- rbind(cmp_a, cmp_b)
write_results("ex6_21", cmp, fit_b, n_obs = nrow(d), n_missing = sum(is.na(d$y_i)),
  note_fit = sprintf("6.21b shown; 6.21a: -logLik %.4f", fit_a$nll))
