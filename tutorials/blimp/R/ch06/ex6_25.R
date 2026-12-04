# Ex6.25 隨機效果統合分析：19 個研究的效果量 es_j，抽樣變異數 var_j 已知。
# es_j ~ N(beta0_j, var_j)，beta0_j ~ N(mu, tau^2)。Blimp 用 var(es_j) 的對數變異數模式把 var_j 固定進去；
# BUGS 直接寫 sd = sqrt(var_j)。這個資料夾沒有 Blimp 輸出，參照值改用 metafor::rma(method = "ML")，沒裝時用封閉形式的邊際 ML
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.25")

code <- nimbleCode({
  for (j in 1:J) {
    beta0[j] ~ dnorm(mu, sd = tau)
    es[j] ~ dnorm(beta0[j], sd = sqrt(v[j]))
  }
})

dat <- list(es = d$es_j, v = d$var_j, J = nrow(d))
fit <- timed_ml(code, dat, inits = list(mu = 0, tau = 0.1))
print(fit)
est <- flat_values(fit)
est["tau2"] <- est["tau"]^2

cmp <- data.frame(parameter = c("mu", "tau2"), jaba = unname(est[c("mu", "tau2")]))
if (requireNamespace("metafor", quietly = TRUE)) {
  r <- metafor::rma(yi = d$es_j, vi = d$var_j, method = "ML")
  cmp$blimp <- c(as.numeric(r$beta), r$tau2)
  cmp$blimp_sd <- c(r$se, r$se.tau2)
  cmp$note <- "reference = metafor::rma(method = 'ML'); no Blimp output in the example folder"
} else {
  # metafor 沒裝：直接最大化邊際概似 es_j ~ N(mu, v_j + tau^2)（封閉形式）當參照
  nll <- \(p) -sum(stats::dnorm(d$es_j, p[1], sqrt(d$var_j + exp(p[2])), log = TRUE))
  o <- stats::optim(c(0, log(0.01)), nll, method = "BFGS", hessian = TRUE)
  cov_o <- solve(o$hessian)
  cmp$blimp <- c(o$par[1], exp(o$par[2]))
  cmp$blimp_sd <- c(sqrt(cov_o[1, 1]), exp(o$par[2]) * sqrt(cov_o[2, 2]))
  cmp$note <- "reference = closed-form marginal ML (optim); no Blimp output in the example folder"
}
cmp$diff_sd <- (cmp$jaba - cmp$blimp) / cmp$blimp_sd
cmp <- cmp[c("parameter", "jaba", "blimp", "blimp_sd", "diff_sd", "note")]
# ELGM（AGHQ，jaba 的預設先驗）的後驗中位數：19 個研究時 tau^2 的後驗很偏，中位數和 ML 差得多
fb <- jaba(code, dat, method = "bayes", inits = list(mu = 0, tau = 0.1))
print(fb)
q <- c(setNames(fb$summary$q500, fb$summary$par), setNames(fb$summary_orig$q500, fb$summary_orig$par))
cmp$jaba_bayes_q500 <- round(c(q["mu"], q["tau"]^2), 4)
write_results("ex6_25", cmp, fit, n_obs = nrow(d), n_missing = 0)
