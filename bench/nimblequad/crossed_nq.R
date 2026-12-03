# nimbleQuad 對同一個交叉模式（模擬資料第 1 組）：theta 與 b 都是 randomEffectsNodes；
# 兩者透過 y 相連，不能拆成條件獨立的一維積分，只能做聯合的 Laplace（nQuad = 1）
source("crossed_common.R")
suppressPackageStartupMessages(library(nimbleQuad))
dat <- sim_crossed(1)
t0 <- elapsed()
m <- nimbleModel(code_crossed, data = list(y = dat$y), constants = const_crossed, inits = inits_crossed,
  buildDerivs = TRUE)
approx <- buildAGHQ(m, nQuad = 1, paramNodes = c("a", "mu_b", "sigma_b"), randomEffectsNodes = c("theta", "b"))
t1 <- elapsed()
cm <- compileNimble(m)
ca <- compileNimble(approx, project = m)
t2 <- elapsed()
p_start <- c(rep(1, n_item), 0, 1)
fit <- runAGHQ(ca, pStart = p_start, randomEffectsStdError = FALSE)
t3 <- elapsed()
cat(sprintf("nimbleQuad crossed Laplace: build %.1f  compile %.1f  fit+se %.1f  total %.1f  logLik %.6f  conv %d\n",
  t1 - t0, t2 - t1, t3 - t2, t3 - t0, fit$summary$logLik, fit$MLE$convergence))
print(tail(fit$summary$params, 3))
# 試試 nQuad > 1：文件說多變量積分時不能做 MLE
aghq_try <- tryCatch({
  ca$updateSettings(nQuad = 5)
  runAGHQ(ca, pStart = p_start, randomEffectsStdError = FALSE)$summary$logLik
}, error = function(e) paste("ERROR:", conditionMessage(e)))
cat("nQuad = 5:", format(aghq_try), "\n")
saveRDS(list(fit = fit$summary, sec = t3 - t0, compile = t2 - t1, aghq_try = aghq_try), "res_crossed_nq.rds")
