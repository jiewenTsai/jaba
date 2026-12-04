# Ex 7.5 Factor analysis with a selection model
# 兩個相關的因素（latentx、latenty，變異數固定 1），各 6 個連續指標；y1–y6 的缺失指標以 probit 迴歸在 latenty 上
# （係數跨題相等）。每人 2 個因素 → jaba 以每人 2 維的適應性求積積分
source("tutorials/blimp/R/ch07/ex7_common.R")

d <- read_blimp("7.5")
items <- c(paste0("x", 1:6), paste0("y", 1:6))
v <- as.matrix(d[, items])
miss <- 1L * is.na(as.matrix(d[, paste0("y", 1:6)]))

# 指標只放觀察到的值（長格式）：寬格式裡缺失的指標會被 jaba 放進 Laplace 層，和每人的求積混在一起很耗記憶體
obs <- which(!is.na(v), arr.ind = TRUE)

code_fa <- nimbleCode({
  for (i in 1:N) {
    z[i, 1] ~ dnorm(0, sd = 1)
    z[i, 2] ~ dnorm(0, sd = 1)
    # 因素 1 = latentx，因素 2 = latenty；相關 r
    f[i, 1] <- z[i, 1]
    f[i, 2] <- r * z[i, 1] + sqrt(1 - r^2) * z[i, 2]
    # missingness model：每題自己的截距，latenty 的係數跨題相等
    for (j in 1:6) {
      m[i, j] ~ dbern(phi(a0[j] + g_m * f[i, 2]))
    }
  }
  # 測量模型（items 1–6 屬 latentx，7–12 屬 latenty）
  for (k in 1:K) {
    val[k] ~ dnorm(nu[item[k]] + lam[item[k]] * f[pid[k], fac[k]], sd = s[item[k]])
  }
  r ~ dunif(-1, 1)
})

code_mar <- nimbleCode({
  for (i in 1:N) {
    z[i, 1] ~ dnorm(0, sd = 1)
    z[i, 2] ~ dnorm(0, sd = 1)
    f[i, 1] <- z[i, 1]
    f[i, 2] <- r * z[i, 1] + sqrt(1 - r^2) * z[i, 2]
  }
  for (k in 1:K) {
    val[k] ~ dnorm(nu[item[k]] + lam[item[k]] * f[pid[k], fac[k]], sd = s[item[k]])
  }
  r ~ dunif(-1, 1)
})

dat <- list(val = v[obs], pid = obs[, 1], item = obs[, 2], fac = ifelse(obs[, 2] <= 6, 1, 2), m = miss,
  N = nrow(v), K = nrow(obs))
inits <- list(nu = colMeans(v, na.rm = TRUE), lam = apply(v, 2, sd, na.rm = TRUE) * 0.7,
  s = apply(v, 2, sd, na.rm = TRUE) * 0.7, r = 0.3, a0 = rep(-1.5, 6), g_m = 0)

fit <- jaba_ml(code_fa, dat, latent = "z", inits = inits)
print(fit)
dat_mar <- dat[c("val", "pid", "item", "fac", "N", "K")]
fit_mar <- jaba_ml(code_mar, dat_mar, latent = "z", inits = inits[c("nu", "lam", "s", "r")])
print(fit_mar)

est <- flat_values(fit)
est_mar <- flat_values(fit_mar)
se <- summary(fit)
keep <- c(paste0("lam[", 1:12, "]"), paste0("nu[", 1:12, "]"), "r", paste0("a0[", 1:6, "]"), "g_m")
lab <- c(paste0("loading ", items), paste0("intercept ", items), "cor(latentx, latenty)",
  paste0("m", 1:6, " intercept"), "m on latenty (common)")
tab <- data.frame(parameter = keep, label = lab, jaba = unname(est[keep]), blimp = NA_real_, blimp_sd = NA_real_,
  diff_sd = NA_real_, jaba_se = unname(se$se_orig[match(keep, se$par_orig)]), jaba_mar = unname(est_mar[keep]))
tab$note <- ifelse(tab$parameter == "g_m", "MNAR coefficient", "no Blimp estimates in the example repository")
fr <- rbind(fit_row(fit, nrow(v), sum(is.na(v)), "ml (selection model)"),
  fit_row(fit_mar, nrow(v), sum(is.na(v)), "ml (MAR factor model)"))
write_results(tab, fr, "7_5")
