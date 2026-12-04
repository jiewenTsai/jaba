# Blimp UG 5.16：三向潛在交互作用（eta_x、eta_z、eta_m 的所有二向與三向乘積預測 eta_y），
# 每個因素 10 個 5 點量表指標。範例倉庫沒有 5.16 的 Blimp 輸出。
# Blimp 用 probit；這裡用 jaba 內建的 dordlogit（logit，一行一個觀察值，節點少很多），所以負荷量的
# 尺度約為 probit 的 1.7 倍；結構係數在標準化的潛在變數之間，兩種連結下可直接比大小。
# 每人 4 個潛在變數，jaba 用 Laplace
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.16")
items <- c(paste0("x", 1:10), paste0("z", 1:10), paste0("m", 1:10), paste0("y", 1:10))
R <- as.matrix(d[, items])
obs <- which(!is.na(R), arr.ind = TRUE)
dat <- list(resp = R[obs], person = obs[, 1], item = obs[, 2], fac = rep(1:4, each = 10)[obs[, 2]],
  K = nrow(obs), N = nrow(d), J = 40)

code <- nimbleCode({
  for (i in 1:N) {
    u1[i] ~ dnorm(0, sd = 1)
    u2[i] ~ dnorm(0, sd = 1)
    u3[i] ~ dnorm(0, sd = 1)
    u4[i] ~ dnorm(0, sd = 1)
    # 三個預測因素：變異數 1、彼此相關（標準化的下三角組合，係數不受限制）
    f[i, 1] <- u1[i]
    f[i, 2] <- (c21 * u1[i] + u2[i]) / sqrt(c21^2 + 1)
    f[i, 3] <- (c31 * u1[i] + c32 * u2[i] + u3[i]) / sqrt(c31^2 + c32^2 + 1)
    # 結構模式：eta_y 的殘差變異固定為 1
    f[i, 4] <- b1 * f[i, 1] + b2 * f[i, 2] + b3 * f[i, 3] + b4 * f[i, 1] * f[i, 2] + b5 * f[i, 1] * f[i, 3] +
      b6 * f[i, 2] * f[i, 3] + b7 * f[i, 1] * f[i, 2] * f[i, 3] + u4[i]
  }
  for (k in 1:K) {
    resp[k] ~ dordlogit(lam[item[k]] * f[person[k], fac[k]], cut[item[k], 1:4])
  }
  # 每個因素的第一個負荷量為正；其餘負荷量也要寫先驗，否則 jaba 把它們當成常數（固定在 inits）
  for (q in 1:4) {
    lam[(q - 1) * 10 + 1] ~ dunif(0, 20)
    for (j in 2:10) {
      lam[(q - 1) * 10 + j] ~ dnorm(0, sd = 10)
    }
  }
})

inits <- list(lam = rep(1.5, 40), c21 = 0, c31 = 0, c32 = 0, b1 = 0, b2 = 0, b3 = 0, b4 = 0, b5 = 0, b6 = 0,
  b7 = 0, cut = matrix(c(-1.5, -0.5, 0.5, 1.5), 40, 4, byrow = TRUE))
t0 <- tic()
# 4 個潛在變數全放 Laplace 層；jaba 的預設選擇（含適應求積）在 ulimit 4 GB 下 bad_alloc（見 notes）
fit <- jaba_ml(code, dat, latent = list(random = c("u1", "u2", "u3", "u4")), inits = inits)
sec <- tic() - t0
print(fit)
cors <- function(p) {
  l2 <- c(p$c21, 1) / sqrt(p$c21^2 + 1)
  l3 <- c(p$c31, p$c32, 1) / sqrt(p$c31^2 + p$c32^2 + 1)
  c(cor_xz = l2[1], cor_xm = l3[1], cor_zm = l2[1] * l3[1] + l2[2] * l3[2])
}
ml <- ml_table(fit, cors)
keys <- c(paste0("b", 1:7), "cor_xz", "cor_xm", "cor_zm", sprintf("lam[%d]", c(1, 11, 21, 31)))
tab <- data.frame(parameter = keys, jaba = unname(ml$est[keys]), jaba_se = unname(ml$se[keys]), blimp = NA_real_,
  blimp_sd = NA_real_, diff_sd = NA_real_,
  note = "no Blimp output in the examples repository; logit link (Blimp: probit)")
write_compare(tab, "5.16")
write_fit(fit, "5.16", n_obs = nrow(d), n_missing = sum(is.na(R)), sec = sec)
