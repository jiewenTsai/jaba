# Blimp UG 5.20：工具變數迴歸。(a) x 的預測值 + 相關殘差；(b) 控制函數（x 的殘差進入 y 的模式）
# 範例倉庫沒有 5.20 的 Blimp 輸出：參考值改用兩階段最小平方（2SLS，恰好識別時等於 ML/LIML 的 beta）
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.20")
dat <- list(x = d$x, y = d$y, z = d$z, N = nrow(d))

# (a) 相關殘差：(u, v) 二元常態，cov(u, v) = psi。寫成 y | x：y 的條件平均加上 (psi / var_u) * u
code_a <- nimbleCode({
  for (i in 1:N) {
    xhat[i] <- x_icept + alpha * z[i]
    x[i] ~ dnorm(xhat[i], sd = s_u)
    y[i] ~ dnorm(y_icept + beta * xhat[i] + (psi / s_u^2) * (x[i] - xhat[i]), sd = sqrt(var_v - psi^2 / s_u^2))
  }
  var_v ~ dunif(0, 1000)
  psi ~ dunif(-100, 100)
})
# (b) 控制函數：y 迴歸在 x 的預測值與殘差上
code_b <- nimbleCode({
  for (i in 1:N) {
    xhat[i] <- x_icept + alpha * z[i]
    x[i] ~ dnorm(xhat[i], sd = s_u)
    y[i] ~ dnorm(y_icept + beta * xhat[i] + g_res * (x[i] - xhat[i]), sd = s_r)
  }
})

inits_a <- list(x_icept = mean(d$x), alpha = 1, s_u = sd(d$x), y_icept = mean(d$y), beta = 0,
  var_v = var(d$y), psi = 0)
inits_b <- list(x_icept = mean(d$x), alpha = 1, s_u = sd(d$x), y_icept = mean(d$y), beta = 0, g_res = 0,
  s_r = sd(d$y))
t0 <- tic()
fit_a <- jaba_ml(code_a, dat, inits = inits_a)
sec_a <- tic() - t0
print(fit_a)
t0 <- tic()
fit_b <- jaba_ml(code_b, dat, inits = inits_b)
sec_b <- tic() - t0
print(fit_b)

ml_a <- ml_table(fit_a, \(p) c(cov_ue = p$psi - p$beta * p$s_u^2, gamma = p$psi / p$s_u^2 - p$beta))
ml_b <- ml_table(fit_b, \(p) c(gamma = p$g_res - p$beta, cov_ue = (p$g_res - p$beta) * p$s_u^2))

# 2SLS（恰好識別）：beta = cov(z, y) / cov(z, x)；SE 用 2SLS 的標準公式（殘差以 x 本身計算）
b_2sls <- cov(d$z, d$y) / cov(d$z, d$x)
a_2sls <- mean(d$y) - b_2sls * mean(d$x)
res <- d$y - a_2sls - b_2sls * d$x
xhat_ols <- stats::fitted(stats::lm(x ~ z, data = d))
se_2sls <- sqrt(sum(res^2) / (nrow(d) - 2) / sum((xhat_ols - mean(xhat_ols))^2))
first <- stats::lm(x ~ z, data = d)

ref <- c(beta = b_2sls, alpha = unname(coef(first)["z"]), x_icept = unname(coef(first)[1]))
ref_se <- c(beta = se_2sls, alpha = summary(first)$coefficients["z", 2], x_icept = summary(first)$coefficients[1, 2])
mk <- function(ml, label, keys) {
  data.frame(model = label, parameter = keys, jaba = unname(ml$est[keys]), jaba_se = unname(ml$se[keys]),
    blimp = unname(ref[keys]), blimp_sd = unname(ref_se[keys]))
}
keys_a <- c("beta", "alpha", "x_icept", "y_icept", "psi", "cov_ue", "gamma")
keys_b <- c("beta", "alpha", "x_icept", "y_icept", "g_res", "gamma", "cov_ue")
tab <- rbind(mk(ml_a, "a: correlated residuals", keys_a), mk(ml_b, "b: control function", keys_b))
tab$diff_sd <- (tab$jaba - tab$blimp) / tab$blimp_sd
tab$note <- ifelse(is.na(tab$blimp), "", "reference column: 2SLS / first-stage OLS (no Blimp output)")
write_compare(tab, "5.20")
write_fit_rows(list(fit_row(fit_a, "a: correlated residuals", nrow(d), 0, sec_a),
  fit_row(fit_b, "b: control function", nrow(d), 0, sec_b)), "5.20")
