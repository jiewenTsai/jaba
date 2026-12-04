# Ex4.15 計數迴歸（負二項）：log mu = b0 + b1 d1 + b2 d2 + b3 x1c + b4 x2c
# d1、x1 完整；d2（二元）與 x2（連續）不完整。BUGS 的 dnegbin(p, r)：p = r / (r + mu)，Var = mu + mu^2 / r
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.15")
id_y <- which(!is.na(df$y))
dat <- list(yo = df$y[id_y], id_y = id_y, Ny = length(id_y), x2 = df$x2, d1 = df$d1,
  x1c = df$x1 - mean(df$x1), d1bar = mean(df$d1),
  d2f = ifelse(is.na(df$d2), 0, df$d2), o2 = as.numeric(!is.na(df$d2)), eps = 1e-12, N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    # d2 | d1, x1（probit）；z = 1 是 d2 = 0，z = 2 是 d2 = 1
    p_d2[i] <- phi(c0 + c1 * (d1[i] - d1bar) + c2 * x1c[i])
    pz[i, 1] <- 1 - p_d2[i]
    pz[i, 2] <- p_d2[i]
    z[i] ~ dcat(pz[i, 1:2])
    d2v[i] <- z[i] - 1
    d2f[i] ~ dbern(o2[i] * (eps + (1 - 2 * eps) * d2v[i]))
    # x2 | d1, x1, d2
    x2[i] ~ dnorm(a0 + a1 * (d1[i] - d1bar) + a2 * x1c[i] + a3 * d2v[i], sd = s_x2)
    m2[i] <- a0 + a1 * (d1[i] - d1bar) + a2 * x1c[i] + a3 * p_d2[i]
  }
  mu_x2 <- mean(m2[1:N])
  # 焦點模式：負二項
  for (r in 1:Ny) {
    log(mu[r]) <- b0 + b1 * d1[id_y[r]] + b2 * d2v[id_y[r]] + b3 * x1c[id_y[r]] + b4 * (x2[id_y[r]] - mu_x2)
    yo[r] ~ dnegbin(size / (size + mu[r]), size)
  }
  size ~ dgamma(1, 0.1)
})

fit <- jaba_ml(code, dat, inits = list(a0 = 17, s_x2 = 4, b0 = 1, size = 1))
print(fit)
est <- ml_values(fit)
v <- jaba_values(fit)
est["mu_x2"] <- mean(v$a0 + v$a1 * (dat$d1 - dat$d1bar) + v$a2 * dat$x1c +
  v$a3 * pnorm(v$c0 + v$c1 * (dat$d1 - dat$d1bar) + v$c2 * dat$x1c))
est["inv_size"] <- 1 / est["size"]

map <- list(b0 = "y::Intercept", b1 = "y::d1", b2 = "y::d2", b3 = "y::x1", b4 = "y::x2",
  inv_size = "y::Dispersion Parameter", mu_x2 = "x2::Grand Mean")
cmp <- compare_blimp(est, parse_blimp_out("4.15"), map)
cmp$note <- ""
cmp$note[cmp$parameter == "inv_size"] <- "alpha = 1 / r, Blimp dispersion (Var = mu + alpha mu^2)"
write_results("4_15", cmp, fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "d2", "x2"))))
