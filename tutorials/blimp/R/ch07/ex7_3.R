# Ex 7.3 Shared parameter (Wu–Carroll) latent curve model
# 成長因子（截距、斜率）是每人兩維的潛在變數：非中心化寫法 z[i, 1:2] ~ N(0, I)，jaba 以 Laplace 積分（理由見下）。
# 離開研究的指標 m2–m6 以 probit 迴歸在兩個成長因子上（係數跨時間相等）
source("tutorials/blimp/R/ch07/ex7_common.R")

d <- read_blimp("7.3")
y <- as.matrix(d[, paste0("y", 1:6)])
m <- as.matrix(d[, paste0("m", 1:6)])

# 長格式：只放觀察到的 y 與觀察到的 dropout 指標。
# 理由（jaba 的現況，見 notes/ch07.md）：寬格式裡 y 的 NA 會被當成潛在變數放進 Laplace 層，
# 與每人的求積混在一起時記憶體爆掉；m 的 NA 會被當成要加總的離散潛在變數
yobs <- which(!is.na(y), arr.ind = TRUE)
mobs <- which(!is.na(m[, 2:6]), arr.ind = TRUE)

code_sp <- nimbleCode({
  for (i in 1:N) {
    z[i, 1] ~ dnorm(0, sd = 1)
    z[i, 2] ~ dnorm(0, sd = 1)
    # 成長因子：平均 mu、SD s、相關 rho（Cholesky 分解）
    eta_i[i] <- mu_i + s_i * z[i, 1]
    eta_s[i] <- mu_s + s_s * (rho * z[i, 1] + sqrt(1 - rho^2) * z[i, 2])
  }
  # 測量模型：截距負荷 1，斜率負荷 0..5（ty = 時間 − 1），殘差變異相等
  for (k in 1:K) {
    yo[k] ~ dnorm(eta_i[py[k]] + eta_s[py[k]] * ty[k], sd = s_e)
  }
  # dropout model（時間 2–6）：時間別截距，成長因子係數跨時間相等
  for (k in 1:L) {
    mo[k] ~ dbern(phi(g0[tm[k]] + g_i * eta_i[pm[k]] + g_s * eta_s[pm[k]]))
  }
  rho ~ dunif(-1, 1)
})

# MAR 對照：同一個成長模型，不要 dropout model
code_mar <- nimbleCode({
  for (i in 1:N) {
    z[i, 1] ~ dnorm(0, sd = 1)
    z[i, 2] ~ dnorm(0, sd = 1)
    eta_i[i] <- mu_i + s_i * z[i, 1]
    eta_s[i] <- mu_s + s_s * (rho * z[i, 1] + sqrt(1 - rho^2) * z[i, 2])
  }
  for (k in 1:K) {
    yo[k] ~ dnorm(eta_i[py[k]] + eta_s[py[k]] * ty[k], sd = s_e)
  }
  rho ~ dunif(-1, 1)
})

dat <- list(yo = y[yobs], py = yobs[, 1], ty = yobs[, 2] - 1, mo = m[, 2:6][mobs], pm = mobs[, 1], tm = mobs[, 2],
  N = nrow(y), K = nrow(yobs), L = nrow(mobs))
# 成長因子的積分方法：jaba 預設的適應性求積（每人 2 維）在全樣本（999 人）於 4 GB 記憶體限制下配置失敗
# （bad_alloc，10 × 10 與 7 × 7 點都是）。改用 Laplace（latent = list(random = "z")）：每人有最多 6 個連續的 y，
# z 的後驗接近常態。在前 300 人的子樣本上，Laplace 與 7 × 7 點求積的 -logLik 差 0.03，
# 成長參數一致到 1e-3，dropout 截距差約 0.05（見 notes/ch07.md）
lat <- list(random = "z")
inits <- list(mu_i = 12, mu_s = -1, s_i = 1, s_s = 0.5, rho = 0, s_e = 1, g0 = rep(-1.5, 5), g_i = 0, g_s = 0)

fit <- jaba_ml(code_sp, dat, latent = lat, inits = inits)
print(fit)
dat_mar <- dat[c("yo", "py", "ty", "N", "K")]
fit_mar <- jaba_ml(code_mar, dat_mar, latent = lat, inits = inits[c("mu_i", "mu_s", "s_i", "s_s", "rho", "s_e")])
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
keep <- c("mu_i", "mu_s", "var_i", "var_s", "cov_is", "var_e", paste0("g0[", 1:5, "]"), "g_i", "g_s")
tab <- data.frame(parameter = keep, jaba = unname(est[keep]), blimp = NA_real_, blimp_sd = NA_real_, diff_sd = NA_real_,
  jaba_se = unname(se$se_orig[match(keep, se$par_orig)]), jaba_mar = unname(est_mar[keep]))
# Blimp 的 7.3 輸出不在範例庫裡（檔案被截斷）。Ex 7.9 用同一份資料（長格式、小數多一位）配同一個模型，
# 只是 dropout 截距寫成 −3 + gamma[t]：拿它的輸出當參照
bl9 <- parse_blimp_out("7.9")
ref <- compare_blimp(est, bl9, c(list(mu_i = "beta0_j::Intercept", mu_s = "beta1_j::Intercept",
  var_i = "beta0_j::Residual Var.", var_s = "beta1_j::Residual Var.", cov_is = "beta1_j::Cov(beta0_j,beta1_j)",
  var_e = "y_i::Residual Var."), stats::setNames(as.list(paste0("dropout_i::(time_i==", 1:5, ")")),
  paste0("g0[", 1:5, "]")), list(g_i = "dropout_i::(time_i>0)*beta0_j", g_s = "dropout_i::(time_i>0)*beta1_j")))
ref$blimp[grepl("^g0", ref$parameter)] <- ref$blimp[grepl("^g0", ref$parameter)] - 3
tab$blimp <- ref$blimp[match(tab$parameter, ref$parameter)]
tab$blimp_sd <- ref$blimp_sd[match(tab$parameter, ref$parameter)]
tab$diff_sd <- (tab$jaba - tab$blimp) / tab$blimp_sd

t0 <- proc.time()[["elapsed"]]
fb <- tryCatch(jaba_elgm(code_sp, dat, latent = lat, inits = inits), error = function(e) e)
sec_b <- proc.time()[["elapsed"]] - t0
if (!inherits(fb, "error")) {
  med <- add_derived(bayes_medians(fb))
  tab$bayes_median <- unname(med[keep])
  print(fb)
} else {
  message("ELGM failed: ", conditionMessage(fb))
}
tab$note <- ifelse(tab$parameter %in% c("g_i", "g_s"), "MNAR (shared-parameter) coefficient",
  "Blimp column: Ex7.9 output (same data, long format)")
fr <- rbind(fit_row(fit, nrow(y), sum(is.na(y)), "ml (shared parameter)"),
  fit_row(fit_mar, nrow(y), sum(is.na(y)), "ml (MAR growth model)"))
write_results(tab, fr, "7_3")
cat("ELGM seconds:", sec_b, "\n")
