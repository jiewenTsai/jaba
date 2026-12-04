# Ex4.12 順序結果的 probit 迴歸：y 有 7 類，y* = b0 + b1 x1c + b2 x2c + b3 d + e，e ~ N(0, 1)，
# 門檻 tau1 = 0（和截距一起識別），tau2..tau6 估計。x1、x2 不完整
# jaba 的 dordlogit 只有 logit 連結，所以 probit 用 dcat 寫：P(y = k) = Phi(tau_k - eta) - Phi(tau_{k-1} - eta)
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.12")
id_y <- which(!is.na(df$y))
dat <- list(yo = df$y[id_y], id_y = id_y, Ny = length(id_y), x1 = df$x1, x2 = df$x2, d = df$d,
  dbar = mean(df$d), N = nrow(df))

code <- nimbleCode({
  tau[1] <- 0
  for (k in 2:6) {
    tau[k] <- tau[k - 1] + exp(lg[k])
  }
  for (i in 1:N) {
    x1[i] ~ dnorm(mu1 + g11 * (d[i] - dbar), sd = s_x1)
    x2[i] ~ dnorm(mu2 + g21 * (x1[i] - mu1) + g22 * (d[i] - dbar), sd = s_x2)
  }
  for (r in 1:Ny) {
    eta[r] <- b0 + b1 * (x1[id_y[r]] - mu1) + b2 * (x2[id_y[r]] - mu2) + b3 * d[id_y[r]]
    p[r, 1] <- phi(tau[1] - eta[r])
    for (k in 2:6) {
      p[r, k] <- phi(tau[k] - eta[r]) - phi(tau[k - 1] - eta[r])
    }
    p[r, 7] <- 1 - phi(tau[6] - eta[r])
    yo[r] ~ dcat(p[r, 1:7])
  }
})

inits <- list(mu1 = 28.6, s_x1 = 4, mu2 = 9.6, s_x2 = 3, b0 = 2, lg = c(NA, 0, 0, 0, -0.2, -0.2))
fit <- jaba_ml(code, dat, inits = inits, dcat_sum_one = TRUE)
print(fit)
est <- ml_values(fit)
tau <- c(0, cumsum(exp(est[paste0("lg[", 2:6, "]")])))
est[paste0("tau", 2:6)] <- tau[2:6]

map <- list(b0 = "y::Intercept", b1 = "y::x1", b2 = "y::x2", b3 = "y::d", tau2 = "y::Tau 2", tau3 = "y::Tau 3",
  tau4 = "y::Tau 4", tau5 = "y::Tau 5", tau6 = "y::Tau 6", mu1 = "x1::Grand Mean", mu2 = "x2::Grand Mean")
cmp <- compare_blimp(est, parse_blimp_out("4.12"), map)
write_results("4_12", cmp, fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "x1", "x2"))))
