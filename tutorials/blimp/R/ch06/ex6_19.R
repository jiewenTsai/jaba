# Ex6.19 兩層迴歸加抽樣權重（WEIGHT: level1wgt level2wgt）。
# jaba 沒有權重：BUGS 的機率模式裡沒有「把一筆資料的對數概似乘上 w」的寫法。
# 第 1 層權重可以用 zeros trick 放進積分裡（Rabe-Hesketh & Skrondal 2006 的擬概似，權重依叢集大小縮放）；
# 第 2 層權重要乘在「積分後」的叢集對數概似上，BUGS 寫不出來，所以不支援。
# Blimp 的輸出檔（Ex6.19.blimp-out）在設定段落就結束，沒有估計值可比，這裡只並排未加權與只加第 1 層權重的結果
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.19")
d <- d[stats::complete.cases(d[c("y_i", "x1_i", "x2_i", "x3_i")]), ]
cl <- cluster_index(d$level2id)
J <- max(cl)
# 第 1 層權重縮放成各叢集權重和等於叢集人數
w1 <- d$level1wgt / stats::ave(d$level1wgt, cl, FUN = mean)

code_u <- nimbleCode({
  for (j in 1:J) {
    u[j] ~ dnorm(0, sd = tau)
  }
  for (i in 1:N) {
    y[i] ~ dnorm(b0 + u[cl[i]] + b1 * x1[i] + b2 * x2[i] + b3 * x3[i], sd = s_y)
  }
})

code_w <- nimbleCode({
  for (j in 1:J) {
    u[j] ~ dnorm(0, sd = tau)
  }
  for (i in 1:N) {
    mu[i] <- b0 + u[cl[i]] + b1 * x1[i] + b2 * x2[i] + b3 * x3[i]
    ll[i] <- -log(s_y) - 0.5 * ((y[i] - mu[i]) / s_y)^2
    # zeros trick：這一列的對數概似乘上權重 w1
    zeros[i] ~ dpois(C - w1[i] * ll[i])
  }
})

dat <- list(y = d$y_i, x1 = d$x1_i, x2 = d$x2_i, x3 = d$x3_i, cl = cl, N = nrow(d), J = J)
inits <- list(b0 = mean(d$y_i), s_y = sd(d$y_i), tau = sd(d$y_i) / 2)
fit_u <- timed_ml(code_u, dat, inits = inits)
print(fit_u)
dat_w <- c(dat[setdiff(names(dat), "y")], list(y = d$y_i, w1 = w1, zeros = rep(0, nrow(d)), C = 100))
fit_w <- timed_ml(code_w, dat_w, inits = inits, latent = "u")
print(fit_w)

eu <- flat_values(fit_u)
ew <- flat_values(fit_w)
pars <- c("b0", "b1", "b2", "b3", "tau", "s_y")
cmp <- data.frame(parameter = pars, jaba = unname(eu[pars]), blimp = NA_real_, blimp_sd = NA_real_,
  diff_sd = NA_real_, jaba_level1_weighted = unname(ew[pars]),
  note = "Blimp output has no estimates; level-2 weights not supported in jaba")
write_results("ex6_19", cmp, fit_u, n_obs = nrow(d), n_missing = 0,
  note_fit = sprintf("unweighted fit; level-1 weighted (zeros trick): -logLik offset by C, %.1f s, convergence %d",
    fit_w$sec_total, fit_w$convergence))
