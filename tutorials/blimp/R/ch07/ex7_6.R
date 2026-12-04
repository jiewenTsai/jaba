# Ex 7.6 Mediation analysis with a selection model
# 中介變數 m 與結果 y 各有一個 probit 缺失指標模型，且依賴自己的（可能缺失的）值；
# 缺失的 m、y、x 是潛在變數，jaba 積分掉
source("tutorials/blimp/R/ch07/ex7_common.R")

d <- read_blimp("7.6")
mis_m <- as.integer(is.na(d$m))
mis_y <- as.integer(is.na(d$y))

code_med <- nimbleCode({
  for (i in 1:N) {
    # 不完整的預測變數 x 的模型（Blimp 自動加的 predictor model）
    x[i] ~ dnorm(mu_x, sd = s_x)
    # mediation model
    m[i] ~ dnorm(i_m + alpha * x[i], sd = s_m)
    y[i] ~ dnorm(i_y + beta * m[i] + tau * x[i], sd = s_y)
    # missingness models（probit）
    mis_m[i] ~ dbern(phi(g01 + g11 * m[i] + g21 * x[i]))
    mis_y[i] ~ dbern(phi(g02 + g12 * y[i] + g22 * m[i] + g32 * x[i]))
    # auxiliary variables（序列式指定）
    a3[i] ~ dnorm(c0 + c1 * y[i] + c2 * m[i] + c3 * x[i], sd = s_a3)
    a2[i] ~ dnorm(b0 + b1 * a3[i] + b2 * y[i] + b3 * m[i] + b4 * x[i], sd = s_a2)
    a1[i] ~ dnorm(e0 + e1 * a2[i] + e2 * a3[i] + e3 * y[i] + e4 * m[i] + e5 * x[i], sd = s_a1)
  }
})

# MAR 對照：拿掉兩個缺失指標模型
code_mar <- nimbleCode({
  for (i in 1:N) {
    x[i] ~ dnorm(mu_x, sd = s_x)
    m[i] ~ dnorm(i_m + alpha * x[i], sd = s_m)
    y[i] ~ dnorm(i_y + beta * m[i] + tau * x[i], sd = s_y)
    a3[i] ~ dnorm(c0 + c1 * y[i] + c2 * m[i] + c3 * x[i], sd = s_a3)
    a2[i] ~ dnorm(b0 + b1 * a3[i] + b2 * y[i] + b3 * m[i] + b4 * x[i], sd = s_a2)
    a1[i] ~ dnorm(e0 + e1 * a2[i] + e2 * a3[i] + e3 * y[i] + e4 * m[i] + e5 * x[i], sd = s_a1)
  }
})

sdv <- function(v) sd(v, na.rm = TRUE)
dat <- list(x = d$x, m = d$m, y = d$y, a1 = d$a1, a2 = d$a2, a3 = d$a3, mis_m = mis_m, mis_y = mis_y, N = nrow(d))
inits <- list(mu_x = mean(d$x, na.rm = TRUE), s_x = sdv(d$x), i_m = mean(d$m, na.rm = TRUE), s_m = sdv(d$m),
  i_y = mean(d$y, na.rm = TRUE), s_y = sdv(d$y), g01 = -1, g02 = -1, c0 = mean(d$a3), s_a3 = sdv(d$a3),
  b0 = mean(d$a2), s_a2 = sdv(d$a2), e0 = mean(d$a1, na.rm = TRUE), s_a1 = sdv(d$a1))

fit <- jaba_ml(code_med, dat, inits = inits)
print(fit)
# nlminb 回報沒收斂（code 1）時，從估計值再跑一次。
# 注意：jaba_ml(fit$model, start = ) 對適應性求積的模式會出錯（notes/ch07.md），所以重建模式
if (fit$convergence != 0) {
  md <- jaba(code_med, dat, inits = inits)
  fit <- jaba_ml(md, start = fit$par)
  print(fit)
}
fit_mar <- jaba_ml(code_mar, dat[setdiff(names(dat), c("mis_m", "mis_y"))], inits = inits[!grepl("^g0", names(inits))])
print(fit_mar)

# 間接效果 alpha × beta 與它的 delta-method SE
indirect <- function(f) {
  sm <- summary(f)
  cv <- solve(outer_hessian(f$model$obj, f$par))
  ia <- which(sm$par == "alpha")
  ib <- which(sm$par == "beta")
  a <- sm$est[ia]
  b <- sm$est[ib]
  g <- c(b, a)
  c(est = a * b, se = sqrt(drop(t(g) %*% cv[c(ia, ib), c(ia, ib)] %*% g)))
}
est <- flat_values(fit)
est_mar <- flat_values(fit_mar)
ind <- indirect(fit)
ind_mar <- indirect(fit_mar)
est["indirect"] <- ind[["est"]]
est_mar["indirect"] <- ind_mar[["est"]]
se <- summary(fit)
keep <- c("alpha", "beta", "tau", "indirect", "i_m", "i_y", "g01", "g11", "g21", "g02", "g12", "g22", "g32")
tab <- data.frame(parameter = keep, jaba = unname(est[keep]), blimp = NA_real_, blimp_sd = NA_real_, diff_sd = NA_real_,
  jaba_se = c(unname(se$se_orig[match(keep[1:3], se$par_orig)]), ind[["se"]],
    unname(se$se_orig[match(keep[-(1:4)], se$par_orig)])),
  jaba_mar = unname(est_mar[keep]))
tab$note <- ifelse(tab$parameter %in% c("g11", "g12"), "MNAR coefficient (own value)",
  ifelse(tab$parameter == "indirect", "alpha * beta; SE by the delta method", "no Blimp estimates in the example repository"))
fr <- rbind(fit_row(fit, nrow(d), sum(is.na(d[, c("x", "m", "y", "a1")])), "ml (selection models)"),
  fit_row(fit_mar, nrow(d), sum(is.na(d[, c("x", "m", "y", "a1")])), "ml (MAR)"))
write_results(tab, fr, "7_6")
