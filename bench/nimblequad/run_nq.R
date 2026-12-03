# nimbleQuad：nimbleModel(buildDerivs = TRUE) → buildAGHQ → compileNimble → runAGHQ（MLE＋標準誤）
# 用法：Rscript run_nq.R <model> <nQuad>；每個設定開新的 R 程序，編譯時間才是冷的
source("common.R")
suppressPackageStartupMessages(library(nimbleQuad))
args <- commandArgs(TRUE)
which_model <- args[1]
n_quad <- as.integer(args[2])
spec <- switch(which_model,
  lsat7 = list(code = code_2pl, data = data_2pl, const = const_2pl, inits = inits_2pl, par = c("a", "b"), re = "theta"),
  seeds = list(code = code_seeds, data = data_seeds, const = const_seeds, inits = inits_seeds,
    par = c("alpha0", "alpha1", "alpha2", "alpha12", "tau"), re = "b"),
  lca = list(code = code_lca, data = data_lca, const = const_lca, inits = inits_lca, par = c("lp", "a_logit"), re = "cls"))
out <- list(model = which_model, n_quad = n_quad)
t0 <- elapsed()
res <- tryCatch({
  m <- nimbleModel(spec$code, data = spec$data, constants = spec$const, inits = spec$inits, buildDerivs = TRUE)
  t1 <- elapsed()
  approx <- buildAGHQ(m, nQuad = n_quad, paramNodes = spec$par, randomEffectsNodes = spec$re)
  t2 <- elapsed()
  cm <- compileNimble(m)
  c_approx <- compileNimble(approx, project = m)
  t3 <- elapsed()
  p_start <- unlist(spec$inits[spec$par])
  fit <- runAGHQ(c_approx, pStart = p_start)
  t4 <- elapsed()
  loglik <- fit$summary$logLik
  t5 <- elapsed()
  # 暖的時間：同一個已編譯的物件，從預設起點再跑一次
  fit_warm <- runAGHQ(c_approx, pStart = p_start)
  t6 <- elapsed()
  list(ok = TRUE, model_build = t1 - t0, approx_build = t2 - t1, compile = t3 - t2, fit_se = t4 - t3,
    total = t4 - t0, warm_fit = t6 - t5, loglik = loglik, params = fit$summary$params, convergence = fit$MLE$convergence)
}, error = function(e) list(ok = FALSE, error = conditionMessage(e), total = elapsed() - t0))
out <- c(out, res)
if (isTRUE(out$ok)) {
  cat(sprintf("nimbleQuad %-6s nQuad %2d: model %.2f  build %.2f  compile %.2f  fit+se %.2f  total %.2f  warm %.2f  logLik %.6f\n",
    which_model, n_quad, out$model_build, out$approx_build, out$compile, out$fit_se, out$total, out$warm_fit, out$loglik))
  print(out$params)
} else {
  cat("nimbleQuad", which_model, "nQuad", n_quad, "FAILED after", round(out$total, 1), "s:\n", out$error, "\n")
}
saveRDS(out, sprintf("res_nq_%s_q%d.rds", which_model, n_quad))
