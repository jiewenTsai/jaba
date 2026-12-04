# Ex4.9 分組插補（BYGROUP）：Blimp 在 group = 0、1 兩組內各自做 FCS 插補（a1:a3 y x d），
# 再以插補資料跑 4.8 的交互作用模式 y ~ x + m + x*m + d（m 就是 group）。
# jaba 不插補。模式為本的對應做法：焦點模式照 4.8，其餘所有模式（d、x、輔助變項 a1:a3）的參數都依組別而不同，
# 等於「組內插補」允許的所有組別差異。遺漏值（y、x、d、a1）積分掉；a2、a3 完整。
# 對照：Blimp 存下的 20 組插補資料各跑 lm()，以 Rubin 規則合併（點估計與總 SE）
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.9")
dat <- list(y = df$y, x = df$x, a1 = df$a1, a2 = df$a2, a3 = df$a3, m = df$group, g = df$group + 1,
  d_f = ifelse(is.na(df$d), 0, df$d), od = as.numeric(!is.na(df$d)), eps = 1e-12, N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    # d | 組別（probit）；z = 1 是 d = 0，z = 2 是 d = 1
    p_d[i] <- phi(c0[g[i]])
    pz[i, 1] <- 1 - p_d[i]
    pz[i, 2] <- p_d[i]
    z[i] ~ dcat(pz[i, 1:2])
    dv[i] <- z[i] - 1
    d_f[i] ~ dbern(od[i] * (eps + (1 - 2 * eps) * dv[i]))
    # x | d, 組別
    x[i] ~ dnorm(a0[g[i]] + a1x[g[i]] * dv[i], sd = s_x[g[i]])
    mx[i] <- a0[g[i]] + a1x[g[i]] * p_d[i]
    # 焦點模式（4.8）：x、d 以模式平均數置中
    y[i] ~ dnorm(b0 + b1 * (x[i] - mu_x) + b2 * m[i] + b3 * (x[i] - mu_x) * m[i] + b4 * (dv[i] - mu_d), sd = s_y)
    # 輔助變項，依組別
    a1[i] ~ dnorm(h10[g[i]] + h11[g[i]] * y[i] + h12[g[i]] * x[i] + h13[g[i]] * dv[i], sd = s_a1[g[i]])
    a2[i] ~ dnorm(h20[g[i]] + h21[g[i]] * a1[i] + h22[g[i]] * y[i] + h23[g[i]] * x[i] + h24[g[i]] * dv[i],
      sd = s_a2[g[i]])
    a3[i] ~ dnorm(h30[g[i]] + h31[g[i]] * a1[i] + h32[g[i]] * a2[i] + h33[g[i]] * y[i] + h34[g[i]] * x[i] +
      h35[g[i]] * dv[i], sd = s_a3[g[i]])
  }
  mu_x <- mean(mx[1:N])
  mu_d <- mean(p_d[1:N])
})

inits <- list(a0 = c(14, 14), s_x = c(6, 6), b0 = 22, s_y = 4, h10 = c(11, 11), s_a1 = c(4, 4),
  h20 = c(4, 4), s_a2 = c(1.5, 1.5), h30 = c(20, 20), s_a3 = c(5, 5))
fit <- jaba_ml(code, dat, inits = inits)
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y")

# MI：20 組插補資料，照 Blimp 附的 Ex4.9.R 跑 lm(y ~ x_c + m + x_c * m + d_c)，Rubin 合併
imps <- utils::read.table(file.path(blimp_folder("4.9"), "imps.dat"))
names(imps) <- c("imputation", "id", "a1", "a2", "a3", "y", "x", "v1", "v2", "d", "m", paste0("v", 3:21))
fits <- lapply(split(imps, imps$imputation), \(dd) {
  dd$x_c <- dd$x - mean(dd$x)
  dd$d_c <- dd$d - mean(dd$d)
  f <- stats::lm(y ~ x_c + m + x_c:m + d_c, data = dd)
  list(b = c(stats::coef(f), s2 = sum(stats::residuals(f)^2) / f$df.residual), v = diag(stats::vcov(f)))
})
B <- sapply(fits, \(f) f$b)
W <- sapply(fits, \(f) f$v)
M <- ncol(B)
qbar <- rowMeans(B)
tvar <- c(rowMeans(W) + (1 + 1 / M) * apply(B[1:5, ], 1, stats::var), NA)
rows <- list(b0 = c(qbar[1], sqrt(tvar[1])), b1 = c(qbar[2], sqrt(tvar[2])), b2 = c(qbar[3], sqrt(tvar[3])),
  b4 = c(qbar[4], sqrt(tvar[4])), b3 = c(qbar[5], sqrt(tvar[5])), `s_y^2` = c(qbar[6], NA))
cmp <- compare_rows(est, rows)
# 這裡 blimp 欄是插補資料的合併點估計，blimp_sd 欄是 Rubin 的總 SE（不是後驗 SD）
cmp$note <- "blimp = pooled MI estimate (20 BYGROUP imputations, lm + Rubin); blimp_sd = total MI SE"
write_results("4_9", cmp, fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "x", "d", "a1"))))
