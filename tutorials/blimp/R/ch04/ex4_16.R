# Ex4.16 零膨脹（兩部分）計數模式：ybin = 1(ycnt > 0) 用 probit；y = ycnt（ycnt = 0 時設為遺漏）用負二項。
# 兩個模式的預測變項相同：d1、d2、x1c、x2c。d2、x2 不完整（同 4.15）
# Blimp 的負二項部分是否截斷在 0 不確定，所以跑兩個版本：
#   (a) 正的計數直接用負二項（Blimp 的 TRANSFORM 只是把 0 設成遺漏）
#   (b) 零截斷負二項：log p(y) − log(1 − P(0))，用 zeros trick 加上 −log(1 − P(0))
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.16")
id_b <- which(!is.na(df$ycnt))
id_y <- which(!is.na(df$ycnt) & df$ycnt > 0)
dat <- list(ybin = as.numeric(df$ycnt[id_b] > 0), id_b = id_b, Nb = length(id_b),
  yo = df$ycnt[id_y], id_y = id_y, Ny = length(id_y), x2 = df$x2, d1 = df$d1,
  x1c = df$x1 - mean(df$x1), d1bar = mean(df$d1),
  d2f = ifelse(is.na(df$d2), 0, df$d2), o2 = as.numeric(!is.na(df$d2)), eps = 1e-12, N = nrow(df))

code_a <- nimbleCode({
  for (i in 1:N) {
    p_d2[i] <- phi(c0 + c1 * (d1[i] - d1bar) + c2 * x1c[i])
    pz[i, 1] <- 1 - p_d2[i]
    pz[i, 2] <- p_d2[i]
    z[i] ~ dcat(pz[i, 1:2])
    d2v[i] <- z[i] - 1
    d2f[i] ~ dbern(o2[i] * (eps + (1 - 2 * eps) * d2v[i]))
    x2[i] ~ dnorm(a0 + a1 * (d1[i] - d1bar) + a2 * x1c[i] + a3 * d2v[i], sd = s_x2)
    m2[i] <- a0 + a1 * (d1[i] - d1bar) + a2 * x1c[i] + a3 * p_d2[i]
  }
  mu_x2 <- mean(m2[1:N])
  # 部分 1：是否為正（probit）
  for (r in 1:Nb) {
    ybin[r] ~ dbern(phi(h0 + h1 * d1[id_b[r]] + h2 * d2v[id_b[r]] + h3 * x1c[id_b[r]] + h4 * (x2[id_b[r]] - mu_x2)))
  }
  # 部分 2：正的計數（負二項）
  for (r in 1:Ny) {
    log(mu[r]) <- b0 + b1 * d1[id_y[r]] + b2 * d2v[id_y[r]] + b3 * x1c[id_y[r]] + b4 * (x2[id_y[r]] - mu_x2)
    yo[r] ~ dnegbin(size / (size + mu[r]), size)
  }
  size ~ dgamma(1, 0.1)
})

code_b <- nimbleCode({
  for (i in 1:N) {
    p_d2[i] <- phi(c0 + c1 * (d1[i] - d1bar) + c2 * x1c[i])
    pz[i, 1] <- 1 - p_d2[i]
    pz[i, 2] <- p_d2[i]
    z[i] ~ dcat(pz[i, 1:2])
    d2v[i] <- z[i] - 1
    d2f[i] ~ dbern(o2[i] * (eps + (1 - 2 * eps) * d2v[i]))
    x2[i] ~ dnorm(a0 + a1 * (d1[i] - d1bar) + a2 * x1c[i] + a3 * d2v[i], sd = s_x2)
    m2[i] <- a0 + a1 * (d1[i] - d1bar) + a2 * x1c[i] + a3 * p_d2[i]
  }
  mu_x2 <- mean(m2[1:N])
  for (r in 1:Nb) {
    ybin[r] ~ dbern(phi(h0 + h1 * d1[id_b[r]] + h2 * d2v[id_b[r]] + h3 * x1c[id_b[r]] + h4 * (x2[id_b[r]] - mu_x2)))
  }
  for (r in 1:Ny) {
    log(mu[r]) <- b0 + b1 * d1[id_y[r]] + b2 * d2v[id_y[r]] + b3 * x1c[id_y[r]] + b4 * (x2[id_y[r]] - mu_x2)
    yo[r] ~ dnegbin(size / (size + mu[r]), size)
    # 零截斷：對數概似加上 −log(1 − P(0))，P(0) = (r / (r + mu))^r。zeros trick：dpois(0 | lam) 的對數是 −lam
    lam[r] <- 10 + log(1 - pow(size / (size + mu[r]), size))
    zero[r] ~ dpois(lam[r])
  }
  size ~ dgamma(1, 0.1)
})

inits <- list(a0 = 17, s_x2 = 4, b0 = 1.5, size = 1)
blimp <- parse_blimp_out("4.16")
map <- list(h0 = "ybin::Intercept", h1 = "ybin::d1", h2 = "ybin::d2", h3 = "ybin::x1", h4 = "ybin::x2",
  b0 = "y::Intercept", b1 = "y::d1", b2 = "y::d2", b3 = "y::x1", b4 = "y::x2", inv_size = "y::Dispersion Parameter")

run_one <- function(code, d, label, offset = 0) {
  fit <- jaba_ml(code, d, inits = inits)
  print(fit)
  est <- ml_values(fit)
  est["inv_size"] <- 1 / est["size"]
  cmp <- compare_blimp(est, blimp, map)
  cmp$version <- label
  row <- fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("ycnt", "d2", "x2")))
  row$neg_loglik <- row$neg_loglik - offset
  row$version <- label
  list(cmp = cmp, row = row)
}
ra <- run_one(code_a, dat, "NB on positive counts")
dat_b <- c(dat, list(zero = rep(0, length(id_y))))
# zeros trick 的常數 10 × Ny 從 -logLik 扣掉
rb <- run_one(code_b, dat_b, "zero-truncated NB", offset = 10 * length(id_y))
write_results("4_16", rbind(ra$cmp, rb$cmp), rbind(ra$row, rb$row))
