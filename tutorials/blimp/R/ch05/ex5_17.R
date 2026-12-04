# Blimp UG 5.17：潛在成長模式（隨機截距與斜率，時間 0, 1, 3, 6），d 預測兩個成長因素，殘差變異相等
# Blimp 範例倉庫的 Ex5.17.blimp-out 是一個錯誤訊息（Blimp 4.0.3 不接受 "y0@resvar;"），
# 所以參考值改用 lavaan 的 FIML（同一個模式，殘差變異用同一個標籤）
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.17")
Y <- as.matrix(d[, c("y0", "y1", "y3", "y6")])
dat <- list(Y = Y, d = d$d, time = c(0, 1, 3, 6), N = nrow(d), Tn = 4)

code <- nimbleCode({
  for (i in 1:N) {
    # 成長因素的殘差（截距與斜率）相關：以 Cholesky 寫成兩個獨立標準常態
    z1[i] ~ dnorm(0, sd = 1)
    z2[i] ~ dnorm(0, sd = 1)
    eta_i[i] <- a0 + a1 * d[i] + s_i * z1[i]
    eta_s[i] <- b0 + b1 * d[i] + s_s * (r * z1[i] + sqrt(1 - r^2) * z2[i])
    for (t in 1:Tn) {
      Y[i, t] ~ dnorm(eta_i[i] + time[t] * eta_s[i], sd = s_e)
    }
  }
  s_i ~ dunif(0, 100)
  s_s ~ dunif(0, 100)
  r ~ dunif(-1, 1)
})

inits <- list(a0 = mean(Y[, 1], na.rm = TRUE), a1 = 0, b0 = 0, b1 = 0, s_i = 5, s_s = 1, r = 0, s_e = 3)
t0 <- tic()
fit <- jaba_ml(code, dat, latent = c("z1", "z2"), inits = inits)
sec <- tic() - t0
print(fit)
ml <- ml_table(fit, \(p) c(var_i = p$s_i^2, var_s = p$s_s^2, cov_is = p$r * p$s_i * p$s_s, resvar = p$s_e^2))

# 參考：lavaan，FIML
lav_model <- "
  i =~ 1*y0 + 1*y1 + 1*y3 + 1*y6
  s =~ 0*y0 + 1*y1 + 3*y3 + 6*y6
  i ~ d
  s ~ d
  i ~~ s
  y0 ~~ rv*y0
  y1 ~~ rv*y1
  y3 ~~ rv*y3
  y6 ~~ rv*y6
"
lf <- lavaan::growth(lav_model, data = d, missing = "ml", fixed.x = TRUE)
pe <- lavaan::parameterEstimates(lf)
lav <- function(lhs, op, rhs) {
  r <- pe[pe$lhs == lhs & pe$op == op & pe$rhs == rhs, ]
  c(est = r$est[1], se = r$se[1])
}
ref <- rbind(a0 = lav("i", "~1", ""), a1 = lav("i", "~", "d"), b0 = lav("s", "~1", ""), b1 = lav("s", "~", "d"),
  var_i = lav("i", "~~", "i"), var_s = lav("s", "~~", "s"), cov_is = lav("i", "~~", "s"),
  resvar = lav("y0", "~~", "y0"))
keys <- rownames(ref)
tab <- data.frame(parameter = keys, jaba = unname(ml$est[keys]), jaba_se = unname(ml$se[keys]),
  blimp = ref[, "est"], blimp_sd = ref[, "se"])
tab$diff_sd <- (tab$jaba - tab$blimp) / tab$blimp_sd
tab$note <- "reference column: lavaan FIML (Blimp output is an error message)"
write_compare(tab, "5.17")
write_fit(fit, "5.17", n_obs = nrow(d), n_missing = sum(is.na(Y)), sec = sec,
  extra = list(lavaan_loglik = as.numeric(lavaan::fitMeasures(lf, "logl"))))
