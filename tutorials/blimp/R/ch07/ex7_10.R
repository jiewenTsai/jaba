# Ex 7.10 Two-level Diggle–Kenward growth model
# 與 Ex 7.9 同一份長格式資料與成長模型；dropout 指標改以「這一次的 y」（離開那一次沒觀察到）與「前一次的 y」預測。
# 離開那一次的 y 是潛在變數，與每人的成長因子一起積分
source("tutorials/blimp/R/ch07/ex7_common.R")

d <- read_blimp("7.10")
d$id <- as.integer(factor(d$level2id))
# 只留離開之前與離開那一次的列（之後的 y 沒有任何節點依賴，丟掉不影響概似）
dk <- d[!is.na(d$ind_i), ]
dk <- dk[order(dk$id, dk$time_i), ]
# 前一次的列號（同一人）
dk$row <- seq_len(nrow(dk))
dk$lag_row <- ifelse(dk$time_i > 0, dk$row - 1, NA)
stopifnot(all(dk$id[dk$lag_row[dk$time_i > 0]] == dk$id[dk$time_i > 0]))
mrows <- which(dk$time_i > 0)

code_dk <- nimbleCode({
  for (j in 1:J) {
    z[j, 1] ~ dnorm(0, sd = 1)
    z[j, 2] ~ dnorm(0, sd = 1)
    beta0[j] <- mu0 + s0 * z[j, 1]
    beta1[j] <- mu1 + s1 * (rho * z[j, 1] + sqrt(1 - rho^2) * z[j, 2])
  }
  # y 的 NA 只出現在離開那一次：它有依賴者（dropout 指標），所以是潛在變數
  for (i in 1:N) {
    y[i] ~ dnorm(beta0[id[i]] + beta1[id[i]] * time[i], sd = s_e)
  }
  # dropout model（第 1–5 次）：截距 −3 + gamma[t]；這一次的 y（MNAR）與前一次的 y（MAR）
  for (k in 1:K) {
    m[k] ~ dbern(phi(-3 + gamma[tm[k]] + g6 * y[cur[k]] + g7 * y[lag[k]]))
  }
  rho ~ dunif(-1, 1)
})

dat <- list(y = dk$y_i, id = dk$id, time = dk$time_i, m = dk$ind_i[mrows], tm = dk$time_i[mrows], cur = mrows,
  lag = dk$lag_row[mrows], N = nrow(dk), J = max(dk$id), K = length(mrows))
inits <- list(mu0 = 12, mu1 = -1, s0 = 0.5, s1 = 0.3, rho = 0, s_e = 0.6, gamma = rep(0, 5), g6 = 0, g7 = 0)
# 每人 2 個成長因子 + 1 個缺失的 y（3 維）：全部用 Laplace
lat <- list(random = c("z", "y"))
fit <- jaba_ml(code_dk, dat, latent = lat, inits = inits)
print(fit)

est <- flat_values(fit)
est["var0"] <- est["s0"]^2
est["var1"] <- est["s1"]^2
est["cov01"] <- est["rho"] * est["s0"] * est["s1"]
est["var_e"] <- est["s_e"]^2
bl <- parse_blimp_out("7.10")
map <- c(list(mu0 = "beta0_j::Intercept", mu1 = "beta1_j::Intercept", var0 = "beta0_j::Residual Var.",
  var1 = "beta1_j::Residual Var.", cov01 = "beta1_j::Cov(beta0_j,beta1_j)", rho = "beta1_j::Cor(beta0_j,beta1_j)",
  var_e = "y_i::Residual Var."),
  stats::setNames(as.list(paste0("dropout_i::(time_i==", 1:5, ")")), paste0("gamma[", 1:5, "]")),
  list(g6 = "dropout_i::(time_i>0)*y_i", g7 = "dropout_i::(time_i>0)*y_i.lag1"))
tab <- compare_blimp(est, bl, map)
se <- summary(fit)
tab$jaba_se <- unname(se$se_orig[match(tab$parameter, se$par_orig)])

t0 <- proc.time()[["elapsed"]]
fb <- tryCatch(jaba_elgm(code_dk, dat, latent = lat, inits = inits), error = function(e) e)
sec_b <- proc.time()[["elapsed"]] - t0
if (!inherits(fb, "error")) {
  med <- bayes_medians(fb)
  med["var0"] <- med["s0"]^2
  med["var1"] <- med["s1"]^2
  med["var_e"] <- med["s_e"]^2
  tab$bayes_median <- unname(med[tab$parameter])
} else {
  message("ELGM failed: ", conditionMessage(fb))
}
tab$note <- ifelse(tab$parameter == "g6", "MNAR coefficient (current, possibly unseen y)",
  ifelse(tab$parameter == "g7", "MAR coefficient (previous y)",
    ifelse(grepl("^gamma", tab$parameter), "occasion dummy; intercept -3 + gamma", "")))
fr <- fit_row(fit, max(d$id), sum(is.na(d$y_i)))
write_results(tab, fr, "7_10")
cat("ELGM seconds:", sec_b, "\n")
