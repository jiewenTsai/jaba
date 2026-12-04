# Ex6.20 部分巢套設計：處理組（d_j = 1）的人在小組裡，控制組的人各自是單人「叢集」。
# 只有處理組有隨機截距：y = b0 + b1 d_j + d_j u_j + e
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.20")
cl <- cluster_index(d$level2id)
J <- max(cl)
dj <- cluster_value(d$d_j, cl)

code <- nimbleCode({
  for (j in 1:J) {
    u[j] ~ dnorm(0, sd = tau)
  }
  for (i in 1:N) {
    # 控制組（dj = 0）的 u 乘上 0，對資料沒有作用
    y[i] ~ dnorm(b0 + b1 * dj[cl[i]] + dj[cl[i]] * u[cl[i]], sd = s_y)
  }
})

dat <- list(y = d$y_i, dj = dj, cl = cl, N = nrow(d), J = J)
inits <- list(b0 = mean(d$y_i, na.rm = TRUE), s_y = sd(d$y_i, na.rm = TRUE), tau = 0.5)

fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
est["var_u"] <- est["tau"]^2
est["var_e"] <- est["s_y"]^2

blimp <- parse_blimp_out("6.20")
map <- list(b0 = "y_i::Intercept", b1 = "y_i::d_j", var_u = "beta0_j::Residual Var.", var_e = "y_i::Residual Var.")
cmp <- compare_blimp(est, blimp, map)
# 便宜（4 個外層參數）：也跑 ELGM（AGHQ，jaba 的預設先驗），比後驗中位數；變異數的中位數 = SD 中位數的平方
fb <- jaba(code, dat, method = "bayes", inits = inits)
print(fb)
q <- c(setNames(fb$summary$q500, fb$summary$par), setNames(fb$summary_orig$q500, fb$summary_orig$par))
cmp$jaba_bayes_q500 <- round(c(q["b0"], q["b1"], q["tau"]^2, q["s_y"]^2), 4)
write_results("ex6_20", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d$y_i)))
