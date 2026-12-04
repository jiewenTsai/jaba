# Ex4.22 抽樣權重：y ~ x1 + x2 + x3，WEIGHT: wght（資料完整）
# BUGS 沒有權重。這裡用「加權的擬概似」（pseudo-likelihood）：每人的對數概似乘上權重 w_i，
# 用 zeros trick 加進目標函數：zero[i] ~ dpois(C - w_i * ll_i)。
# 點估計等於加權最小平方法（lm(weights = )）；SE 需要三明治估計，jaba 的 summary() 給的是把權重當次數的 SE，不能用
# 共用的 read_blimp() 讀不了這個檔（第一行有 UTF-8 BOM），這裡自己讀
source("tutorials/blimp/R/ch04/ex4_common.R")

path <- file.path(blimp_folder("4.22"), "data21.dat")
df <- utils::read.table(path, fileEncoding = "UTF-8-BOM")
names(df) <- c("v1", "v2", "v3", "wght", "y", "x1", "x2", "x3", "v4", "v5")
w <- df$wght / mean(df$wght)
dat <- list(y = df$y, x1 = df$x1, x2 = df$x2, x3 = df$x3, w = w, zero = rep(0, nrow(df)), C = 20, N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    ll[i] <- -log(s_y) - 0.9189385 - 0.5 * pow((y[i] - (b0 + b1 * x1[i] + b2 * x2[i] + b3 * x3[i])) / s_y, 2)
    zero[i] ~ dpois(C - w[i] * ll[i])
  }
})

fit <- jaba_ml(code, dat, inits = list(b0 = 0, b1 = 0, b2 = 0, b3 = 0, s_y = 1))
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y")

# 對照：加權最小平方法
wls <- stats::lm(y ~ x1 + x2 + x3, data = df, weights = w)
wls_b <- stats::coef(wls)
wls_s2 <- sum(w * stats::residuals(wls)^2) / sum(w)

map <- list(b0 = "y::Intercept", b1 = "y::x1", b2 = "y::x2", b3 = "y::x3", `s_y^2` = "y::Residual Var.")
cmp <- compare_blimp(est, parse_blimp_out("4.22"), map)
cmp$wls <- c(wls_b, wls_s2)
# 不加權的 OLS 也列出，看權重的影響有多大
ols <- stats::lm(y ~ x1 + x2 + x3, data = df)
cmp$unweighted <- c(stats::coef(ols), mean(stats::residuals(ols)^2))
row <- fit_row(fit, method = "weighted pseudo-ML", n_obs = nrow(df), n_missing = 0)
row$neg_loglik <- row$neg_loglik - dat$C * dat$N
write_results("4_22", cmp, row)
