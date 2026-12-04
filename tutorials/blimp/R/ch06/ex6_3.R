# Ex6.3 隨機係數模式：x1_i 以潛在叢集平均數置中（groupmean），x1_i 的斜率有隨機效果
# y_ij = (b00 + b0_j) + (b10 + b1_j) (x1_ij - mu_x1j) + b2 (x2_ij - mu_x2) + b3 (x3_j - mu_x3) + b4 (d_j - dbar) + e
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.3")
cl <- cluster_index(d$level2id)
J <- max(cl)
x3 <- cluster_value(d$x3_j, cl)
dj <- cluster_value(d$d_j, cl)

code <- nimbleCode({
  for (j in 1:J) {
    x3[j] ~ dnorm(mu_x3 + g31 * (dj[j] - d_bar), sd = s_x3)
    # x1 的潛在叢集平均數（Blimp 的 groupmean 置中用它）
    m1[j] <- mu_x1 + g13 * (x3[j] - mu_x3) + g14 * (dj[j] - d_bar) + u_x1[j]
    u_x1[j] ~ dnorm(0, sd = tau_x1)
    u_x2[j] ~ dnorm(0, sd = tau_x2)
    # 隨機截距與斜率：b1 | b0 的條件迴歸寫法（等價於二元常態）
    b0[j] ~ dnorm(0, sd = tau0)
    b1[j] ~ dnorm(k10 * b0[j], sd = tau1c)
  }
  for (i in 1:N) {
    x1[i] ~ dnorm(m1[cl[i]], sd = s_x1)
    x2[i] ~ dnorm(mu_x2 + g21 * (x1[i] - m1[cl[i]]) + g22 * (m1[cl[i]] - mu_x1) + g23 * (x3[cl[i]] - mu_x3) +
      g24 * (dj[cl[i]] - d_bar) + u_x2[cl[i]], sd = s_x2)
    y[i] ~ dnorm(b00 + b0[cl[i]] + (b10 + b1[cl[i]]) * (x1[i] - m1[cl[i]]) + b2 * (x2[i] - mu_x2) +
      b3 * (x3[cl[i]] - mu_x3) + b4 * (dj[cl[i]] - d_bar), sd = s_y)
  }
})

dat <- list(y = d$y_i, x1 = d$x1_i, x2 = d$x2_i, x3 = x3, dj = dj, cl = cl, N = nrow(d), J = J,
  d_bar = mean(dj))
inits <- list(mu_x3 = mean(x3, na.rm = TRUE), s_x3 = sd(x3, na.rm = TRUE), mu_x1 = mean(d$x1_i, na.rm = TRUE),
  s_x1 = sd(d$x1_i, na.rm = TRUE), mu_x2 = mean(d$x2_i, na.rm = TRUE), s_x2 = sd(d$x2_i, na.rm = TRUE),
  b00 = mean(d$y_i, na.rm = TRUE), s_y = sd(d$y_i, na.rm = TRUE), tau0 = 0.5, tau1c = 0.1, tau_x1 = 0.5,
  tau_x2 = 0.5, k10 = 0)

fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
# 隨機效果的變異數與共變數
est["var_b0"] <- est["tau0"]^2
est["cov_b01"] <- est["k10"] * est["tau0"]^2
est["var_b1"] <- est["k10"]^2 * est["tau0"]^2 + est["tau1c"]^2
est["var_e"] <- est["s_y"]^2

blimp <- parse_blimp_out("6.3")
map <- list(b00 = "y_i::Intercept", b10 = "y_i::x1_i", b2 = "y_i::x2_i", b3 = "y_i::x3_j", b4 = "y_i::d_j",
  var_b0 = "y_i::L2 : Var(Intercept)", cov_b01 = "y_i::L2 : Cov(x1_i,Intercept)", var_b1 = "y_i::L2 : Var(x1_i)",
  var_e = "y_i::Residual Var.", mu_x1 = "x1_i::Grand Mean", mu_x2 = "x2_i::Grand Mean", mu_x3 = "x3_j::Grand Mean")
cmp <- compare_blimp(est, blimp, map)

# Ex6.3b 的 20 組插補（imps.dat，Blimp 存的）用 lmer（REML）分析後以 Rubin 規則合併，當作另一個參照
imps <- utils::read.table(file.path(blimp_folder("6.3"), "imps.dat"))
names(imps) <- c("imputation", "level1id", "level2id", "x1_i", "x2_i", "y_i", "v1_i", "v2_i", "d_j", "v3_j",
  "v4_j", "v5_j", "x3_j", "v6_j", "v7_j", "y_i.ranicept", "x1_i.ranslope", "x1_i.mean", "x2_i.mean")
pool <- lapply(split(imps, imps$imputation), \(im) {
  im$x1_cwc <- im$x1_i - im$x1_i.mean
  im$x2_cgm <- im$x2_i - mean(im$x2_i)
  im$x3_cgm <- im$x3_j - mean(im$x3_j)
  im$d_cgm <- im$d_j - mean(im$d_j)
  f <- lme4::lmer(y_i ~ x1_cwc + x2_cgm + x3_cgm + d_cgm + (1 + x1_cwc | level2id), data = im, REML = TRUE)
  list(b = lme4::fixef(f), v = diag(as.matrix(stats::vcov(f))))
})
qbar <- Reduce(`+`, lapply(pool, `[[`, "b")) / length(pool)
cmp$mi_pooled <- NA_real_
cmp$mi_pooled[match(c("b00", "b10", "b2", "b3", "b4"), cmp$parameter)] <- round(unname(qbar), 4)
cmp$note <- "mi_pooled = Blimp 6.3b imputations analysed by lmer (REML) and averaged"
write_results("ex6_3", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d[c("y_i", "x1_i", "x2_i")])) + sum(is.na(x3)))
