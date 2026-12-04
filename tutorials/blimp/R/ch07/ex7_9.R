# Ex 7.9 Two-level shared parameter (Wu–Carroll) growth model
# 長格式資料（每人 6 次）。成長因子 beta0_j、beta1_j 是每人兩維的潛在變數；
# dropout 指標在第 1–5 次以 probit 迴歸在 beta0_j、beta1_j 上，基線（time 0）的截距固定為 −3
source("tutorials/blimp/R/ch07/ex7_common.R")

d <- read_blimp("7.9")
d$id <- as.integer(factor(d$level2id))
# Blimp 的 DROPOUT: m_i = y_i 由 y 建出 dropout 指標：離開之前 0、離開的那一次 1、之後缺失（ind_i 就是它）
stopifnot(all(is.na(d$y_i) == (is.na(d$ind_i) | d$ind_i == 1)))
# 這筆資料與 Ex 7.3 的 data24.dat 是同一份（寬、長格式之別；data24 四捨五入到小數兩位）
d24 <- read_blimp("7.3")
y24 <- as.vector(t(as.matrix(d24[, paste0("y", 1:6)])))
stopifnot(all(is.na(y24) == is.na(d$y_i)), max(abs(y24 - d$y_i), na.rm = TRUE) <= 0.005 + 1e-9)

dy <- d[!is.na(d$y_i), ]
# dropout 指標：第 1–5 次、有定義（離開之前與離開那一次）的列
dm <- d[d$time_i > 0 & !is.na(d$ind_i), ]

code_sp <- nimbleCode({
  for (j in 1:J) {
    z[j, 1] ~ dnorm(0, sd = 1)
    z[j, 2] ~ dnorm(0, sd = 1)
    beta0[j] <- mu0 + s0 * z[j, 1]
    beta1[j] <- mu1 + s1 * (rho * z[j, 1] + sqrt(1 - rho^2) * z[j, 2])
  }
  for (i in 1:N) {
    y[i] ~ dnorm(beta0[id[i]] + beta1[id[i]] * time[i], sd = s_e)
  }
  # 基線那一列的機率 Φ(−3) 是常數（沒有參數），省略；第 t 次的截距 = −3 + gamma[t]
  for (k in 1:K) {
    m[k] ~ dbern(phi(-3 + gamma[tm[k]] + g6 * beta0[idm[k]] + g7 * beta1[idm[k]]))
  }
  rho ~ dunif(-1, 1)
})

dat <- list(y = dy$y_i, id = dy$id, time = dy$time_i, m = dm$ind_i, idm = dm$id, tm = dm$time_i,
  N = nrow(dy), J = max(d$id), K = nrow(dm))
inits <- list(mu0 = 12, mu1 = -1, s0 = 0.5, s1 = 0.3, rho = 0, s_e = 0.6, gamma = rep(0, 5), g6 = 0, g7 = 0)
# 2 維適應性求積在 1000 人、4 GB 記憶體限制下配置失敗（見 Ex 7.3）；用 Laplace，子樣本上和求積一致
lat <- list(random = "z")
fit <- jaba_ml(code_sp, dat, latent = lat, inits = inits)
print(fit)

est <- flat_values(fit)
est["var0"] <- est["s0"]^2
est["var1"] <- est["s1"]^2
est["cov01"] <- est["rho"] * est["s0"] * est["s1"]
est["var_e"] <- est["s_e"]^2
bl <- parse_blimp_out("7.9")
map <- c(list(mu0 = "beta0_j::Intercept", mu1 = "beta1_j::Intercept", var0 = "beta0_j::Residual Var.",
  var1 = "beta1_j::Residual Var.", cov01 = "beta1_j::Cov(beta0_j,beta1_j)", rho = "beta1_j::Cor(beta0_j,beta1_j)",
  var_e = "y_i::Residual Var."),
  stats::setNames(as.list(paste0("dropout_i::(time_i==", 1:5, ")")), paste0("gamma[", 1:5, "]")),
  list(g6 = "dropout_i::(time_i>0)*beta0_j", g7 = "dropout_i::(time_i>0)*beta1_j"))
tab <- compare_blimp(est, bl, map)
se <- summary(fit)
tab$jaba_se <- unname(se$se_orig[match(tab$parameter, se$par_orig)])

t0 <- proc.time()[["elapsed"]]
fb <- tryCatch(jaba_elgm(code_sp, dat, latent = lat, inits = inits), error = function(e) e)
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
tab$note <- ifelse(tab$parameter %in% c("g6", "g7"), "MNAR (shared-parameter) coefficient",
  ifelse(grepl("^gamma", tab$parameter), "occasion dummy; intercept -3 + gamma", ""))
fr <- fit_row(fit, max(d$id), sum(is.na(d$y_i)))
write_results(tab, fr, "7_9")
cat("ELGM seconds:", sec_b, "\n")
