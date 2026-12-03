# blavaan CFA 的貝氏版：jaba 用 blavaan 寫出的同一份 JAGS 程式碼（含 blavaan 的預設先驗）
# 外層 30 個參數：乘積格點的 AGHQ 太大，用 EB、EB 的 SIR 校正、稀疏格點 AGHQ（level 3，1,891 點），對照 blavaan 的 JAGS MCMC
library(jaba)
model <- ' visual  =~ x1 + x2 + x3
           textual =~ x4 + x5 + x6
           speed   =~ x7 + x8 + x9 '
hs <- lavaan::HolzingerSwineford1939
spec <- blavaan2bugs(model, data = hs, fun = "bcfa")
mod <- jaba(spec, bayes = TRUE)
fit_eb <- jaba_elgm(mod, k = 1)
cat("EB seconds", fit_eb$sec, "\n")
set.seed(1)
post_gauss <- blavaan_posterior(fit_eb, n = 2000, method = "gaussian")
post_sir <- blavaan_posterior(fit_eb, n = 2000, method = "sir")
cat("SIR ESS", attr(jaba_draws(fit_eb, n = 2000, method = "sir"), "ess"), "of", 5 * 2000, "proposals\n")

# 稀疏格點：外層參數的平均與 SD 由求積動差給；換算成 lavaan 參數也用求積動差
fit_sparse <- jaba_elgm(mod, k = 3, grid = "sparse", start = fit_eb$mode)
fit_sparse
lavaan_values <- function(par) {
  blavaan_estimates(fit_sparse, par = par)$est
}
m1 <- jaba_moment(fit_sparse, lavaan_values)
m2 <- jaba_moment(fit_sparse, \(par) lavaan_values(par)^2)
info <- blavaan_estimates(fit_eb)
post_sparse <- data.frame(info[, c("lhs", "op", "rhs")], mean = m1, sd = sqrt(pmax(m2 - m1^2, 0)))

suppressPackageStartupMessages(library(blavaan))   # bcfa() 用搜尋路徑找 blavaan()
t0 <- proc.time()[["elapsed"]]
fit_jags <- blavaan::bcfa(model, data = hs, target = "jags", n.chains = 3, burnin = 2000, sample = 5000,
  seed = 1:3, bcontrol = list(method = "rjparallel"))
sec_jags <- proc.time()[["elapsed"]] - t0
cat("JAGS seconds", sec_jags, "\n")
# summary() 回傳的表有後驗平均（est）與後驗 SD（Post.SD）
invisible(capture.output(pe_jags <- summary(fit_jags)))
ref <- as.data.frame(pe_jags)[, c("lhs", "op", "rhs", "est", "Post.SD")]
names(ref)[4:5] <- c("jags_mean", "jags_sd")
both <- merge(merge(ref, post_gauss[, c("lhs", "op", "rhs", "mean", "sd")], by = c("lhs", "op", "rhs")),
  post_sir[, c("lhs", "op", "rhs", "mean", "sd")], by = c("lhs", "op", "rhs"), suffixes = c("_eb", "_sir"))
both <- merge(both, setNames(post_sparse, c("lhs", "op", "rhs", "mean_sparse", "sd_sparse")),
  by = c("lhs", "op", "rhs"))
both <- both[both$jags_sd > 0, ]
both$z_sparse <- (both$mean_sparse - both$jags_mean) / both$jags_sd
both$sd_ratio_sparse <- both$sd_sparse / both$jags_sd
both$z_eb <- (both$mean_eb - both$jags_mean) / both$jags_sd
both$z_sir <- (both$mean_sir - both$jags_mean) / both$jags_sd
both$sd_ratio_eb <- both$sd_eb / both$jags_sd
both$sd_ratio_sir <- both$sd_sir / both$jags_sd
print(both, digits = 3)
cat(sprintf("max |mean diff| / jags sd: EB %.3f, SIR %.3f, sparse %.3f\n", max(abs(both$z_eb)), max(abs(both$z_sir)),
  max(abs(both$z_sparse))))
cat(sprintf("sd ratio range, sparse: %.3f-%.3f\n", min(both$sd_ratio_sparse), max(both$sd_ratio_sparse)))
cat(sprintf("sd ratio range: EB %.3f-%.3f, SIR %.3f-%.3f\n", min(both$sd_ratio_eb), max(both$sd_ratio_eb),
  min(both$sd_ratio_sir), max(both$sd_ratio_sir)))
saveRDS(list(both = both, sec_eb = fit_eb$sec, sec_jags = sec_jags), file.path(tempdir(), "ex06.rds"))
