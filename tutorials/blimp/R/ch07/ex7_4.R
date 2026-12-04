# Ex 7.4 Diggle–Kenward latent curve model
# dropout 指標 m2–m6 以 probit 迴歸在前一次（lag）與這一次（可能沒觀察到）的 y 上。
# 這次的 y 在離開的那一次沒有觀察到：它和其他缺失的 y 一起是潛在變數，與成長因子一起積分
source("tutorials/blimp/R/ch07/ex7_common.R")

d <- read_blimp("7.4")
y <- as.matrix(d[, paste0("y", 1:6)])
m <- as.matrix(d[, paste0("m", 1:6)])

# dropout 指標只放觀察到的（長格式）：m 的 NA 若留在 m[i, t] 裡，jaba 會把它當成要加總的離散潛在變數
mobs <- which(!is.na(m[, 2:6]), arr.ind = TRUE)

code_dk <- nimbleCode({
  for (i in 1:N) {
    z[i, 1] ~ dnorm(0, sd = 1)
    z[i, 2] ~ dnorm(0, sd = 1)
    eta_i[i] <- mu_i + s_i * z[i, 1]
    eta_s[i] <- mu_s + s_s * (rho * z[i, 1] + sqrt(1 - rho^2) * z[i, 2])
    for (t in 1:6) {
      # y 的 NA（包括離開那一次）是潛在變數
      y[i, t] ~ dnorm(eta_i[i] + eta_s[i] * (t - 1), sd = s_e)
    }
  }
  # dropout model（時間 2–6）：時間別截距；lag 的 y（MAR 部分）與當次的 y（MNAR 部分）係數跨時間相等
  for (k in 1:L) {
    mo[k] ~ dbern(phi(g0[tm[k]] + g_lag * y[pm[k], tm[k]] + g_cur * y[pm[k], tm[k] + 1]))
  }
  rho ~ dunif(-1, 1)
})

code_mar <- nimbleCode({
  for (i in 1:N) {
    z[i, 1] ~ dnorm(0, sd = 1)
    z[i, 2] ~ dnorm(0, sd = 1)
    eta_i[i] <- mu_i + s_i * z[i, 1]
    eta_s[i] <- mu_s + s_s * (rho * z[i, 1] + sqrt(1 - rho^2) * z[i, 2])
    for (t in 1:6) {
      y[i, t] ~ dnorm(eta_i[i] + eta_s[i] * (t - 1), sd = s_e)
    }
  }
  rho ~ dunif(-1, 1)
})

dat <- list(y = y, mo = m[, 2:6][mobs], pm = mobs[, 1], tm = mobs[, 2], N = nrow(y), L = nrow(mobs))
inits <- list(mu_i = 12, mu_s = -1, s_i = 1, s_s = 0.5, rho = 0, s_e = 1, g0 = rep(-1.5, 5), g_lag = 0, g_cur = 0)
# 每人最多 2 個成長因子 + 6 個缺失的 y：維度超過 2，全部用 Laplace（每人 2 維求積加上 Laplace 的混合在 4 GB 下配置失敗，見 7.3）
lat <- list(random = c("z", "y"))

fit <- jaba_ml(code_dk, dat, latent = lat, inits = inits)
print(fit)
fit_mar <- jaba_ml(code_mar, list(y = y, N = nrow(y)), latent = list(random = "z"),
  inits = inits[c("mu_i", "mu_s", "s_i", "s_s", "rho", "s_e")])
print(fit_mar)

add_derived <- function(est) {
  est["var_i"] <- est["s_i"]^2
  est["var_s"] <- est["s_s"]^2
  est["cov_is"] <- est["rho"] * est["s_i"] * est["s_s"]
  est["var_e"] <- est["s_e"]^2
  est
}
est <- add_derived(flat_values(fit))
est_mar <- add_derived(flat_values(fit_mar))
se <- summary(fit)
keep <- c("mu_i", "mu_s", "var_i", "var_s", "cov_is", "var_e", paste0("g0[", 1:5, "]"), "g_lag", "g_cur")
tab <- data.frame(parameter = keep, jaba = unname(est[keep]), blimp = NA_real_, blimp_sd = NA_real_, diff_sd = NA_real_,
  jaba_se = unname(se$se_orig[match(keep, se$par_orig)]), jaba_mar = unname(est_mar[keep]))

t0 <- proc.time()[["elapsed"]]
fb <- tryCatch(jaba_elgm(code_dk, dat, latent = lat, inits = inits), error = function(e) e)
sec_b <- proc.time()[["elapsed"]] - t0
if (!inherits(fb, "error")) {
  med <- add_derived(bayes_medians(fb))
  tab$bayes_median <- unname(med[keep])
  print(fb)
} else {
  message("ELGM failed: ", conditionMessage(fb))
}
tab$note <- ifelse(tab$parameter == "g_cur", "MNAR coefficient (current, possibly unseen y)",
  ifelse(tab$parameter == "g_lag", "MAR coefficient (previous y)", "no Blimp estimates in the example repository"))
fr <- rbind(fit_row(fit, nrow(y), sum(is.na(y)), "ml (Diggle-Kenward)"),
  fit_row(fit_mar, nrow(y), sum(is.na(y)), "ml (MAR growth model)"))
write_results(tab, fr, "7_4")
cat("ELGM seconds:", sec_b, "\n")
