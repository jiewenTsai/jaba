# Blimp UG 5.4：類別中介變數。(a) 有序 m 的潛在反應 m* 進入 y 的模式；(b) 二元 m 的 logit 模式
source("tutorials/blimp/R/ch05/ex5_common.R")

# ---- (a) 有序 m（7 類），probit 潛在反應 m*；y 迴歸在 m* 上 ----
# (m*, y) 在 x 之下是二元常態：y | x 是常態，m* | y, x 也是常態，所以
#   p(m = k, y | x) = p(y | x) * [Phi((c_k - mu_c) / s_c) - Phi((c_{k-1} - mu_c) / s_c)]
# 這樣 m* 被精確積掉；y 缺失時 y 本身成為潛在變數（m 的機率依賴 y），對它積分就回到 p(m | x)
d <- read_blimp("5.4", 1)
km <- which(!is.na(d$m))
dat_a <- list(y = d$y, x = d$x, m_obs = d$m[km], km = km, N = nrow(d), Nm = length(km))

code_a <- nimbleCode({
  for (i in 1:N) {
    x[i] ~ dnorm(mu_x, sd = s_x)
    # CENTER: x 以模式估計的平均數置中
    mu_m[i] <- i_m + alpha * (x[i] - mu_x)
    mu_y[i] <- i_y + beta * mu_m[i] + tau * (x[i] - mu_x)
    y[i] ~ dnorm(mu_y[i], sd = sd_y)
  }
  # y 的邊際 SD：m* 的殘差變異固定為 1
  sd_y <- sqrt(beta^2 + s_e^2)
  s_c <- sqrt(1 - beta^2 / sd_y^2)
  # 門檻：第一個固定為 0（截距另估），其餘以正的間距遞增
  cut[1] <- 0
  for (k in 2:6) {
    cut[k] <- cut[k - 1] + gap[k - 1]
  }
  for (k in 1:5) {
    gap[k] ~ dunif(0, 10)
  }
  for (j in 1:Nm) {
    mu_c[j] <- mu_m[km[j]] + beta / sd_y^2 * (y[km[j]] - mu_y[km[j]])
    pr[j, 1] <- phi((cut[1] - mu_c[j]) / s_c)
    for (k in 2:6) {
      pr[j, k] <- phi((cut[k] - mu_c[j]) / s_c) - phi((cut[k - 1] - mu_c[j]) / s_c)
    }
    pr[j, 7] <- 1 - phi((cut[6] - mu_c[j]) / s_c)
    m_obs[j] ~ dcat(pr[j, 1:7])
  }
})

t0 <- tic()
fit_a <- jaba_ml(code_a, dat_a, dcat_sum_one = TRUE, inits = list(gap = rep(0.4, 5), i_m = 1.5, s_e = 6))
sec_a <- tic() - t0
print(fit_a)
ml_a <- ml_table(fit_a, \(p) c(s_e2 = p$s_e^2, s_x2 = p$s_x^2, indirect = p$alpha * p$beta,
  `Tau 2` = p$gap[1], `Tau 3` = sum(p$gap[1:2]), `Tau 4` = sum(p$gap[1:3]), `Tau 5` = sum(p$gap[1:4]),
  `Tau 6` = sum(p$gap[1:5])))

blimp_a <- parse_blimp_out("5.4", 1)
cf <- "Coefficients"
spec_a <- list(
  i_m = bp("m", "Intercept"), alpha = bp("m", "x", cf),
  `Tau 2` = bp("m", "Tau 2"), `Tau 3` = bp("m", "Tau 3"), `Tau 4` = bp("m", "Tau 4"),
  `Tau 5` = bp("m", "Tau 5"), `Tau 6` = bp("m", "Tau 6"),
  i_y = bp("y", "Intercept"), beta = bp("y", "m.latent", cf), tau = bp("y", "x", cf),
  s_e2 = bp("y", "Residual Var."), mu_x = bp("x", "Grand Mean"), s_x2 = bp("x", "Residual Var."),
  indirect = bp(NULL, "indirect", part = "GENERATED PARAMETERS"))
tab_a <- compare_and_write("5.4", ml_a, blimp_a, spec_a, write = FALSE, model = "a: ordinal m (probit)")

# ---- (b) 二元 m，logit；y 迴歸在觀察到的 m 上 ----
# jaba 0.3.0 不接受有 NA 的 dbern 資料節點（見 notes）：m 缺失的人另寫一組，mm 是離散潛在變數
d2 <- read_blimp("5.4", 2)
io <- which(!is.na(d2$m))
im <- which(is.na(d2$m))
dat_b <- list(x1 = d2$x[io], x0 = d2$x[im], m1 = d2$m[io], y1 = d2$y[io], y0 = d2$y[im],
  N1 = length(io), N0 = length(im))

code_b <- nimbleCode({
  for (i in 1:N1) {
    x1[i] ~ dnorm(mu_x, sd = s_x)
    m1[i] ~ dbern(ilogit(m_icept + alpha * (x1[i] - mu_x)))
    y1[i] ~ dnorm(i_y + beta * m1[i] + tau * (x1[i] - mu_x), sd = s_y)
  }
  for (i in 1:N0) {
    x0[i] ~ dnorm(mu_x, sd = s_x)
    mm[i] ~ dbern(ilogit(m_icept + alpha * (x0[i] - mu_x)))
    y0[i] ~ dnorm(i_y + beta * mm[i] + tau * (x0[i] - mu_x), sd = s_y)
  }
})

t0 <- tic()
fit_b <- jaba_ml(code_b, dat_b, latent = "mm")
sec_b <- tic() - t0
print(fit_b)
ab_at <- function(p, xv) {
  e <- exp(p$m_icept + p$alpha * xv)
  p$alpha * e / (1 + e)^2 * p$beta
}
ml_b <- ml_table(fit_b, \(p) c(s_y2 = p$s_y^2, s_x2 = p$s_x^2,
  ab_xval1 = ab_at(p, -0.5), ab_xval2 = ab_at(p, 0), ab_xval3 = ab_at(p, 0.5)))
# Blimp 的 5.4b 輸出檔在倉庫裡被截斷（只有表頭），沒有可對照的數字
keys_b <- c("m_icept", "alpha", "i_y", "beta", "tau", "s_y2", "mu_x", "s_x2", "ab_xval1", "ab_xval2", "ab_xval3")
tab_b <- data.frame(model = "b: binary m (logit)", parameter = keys_b, jaba = unname(ml_b$est[keys_b]),
  jaba_se = unname(ml_b$se[keys_b]), blimp = NA_real_, blimp_sd = NA_real_, diff_sd = NA_real_,
  note = "Blimp output file truncated; no reference")

write_compare(rbind(tab_a, tab_b), "5.4")
write_fit_rows(list(
  fit_row(fit_a, "a: ordinal m (probit)", nrow(d), sum(is.na(d[, c("y", "m", "x")])), sec_a),
  fit_row(fit_b, "b: binary m (logit)", nrow(d2), sum(is.na(d2[, c("y", "m", "x")])), sec_b)), "5.4")
