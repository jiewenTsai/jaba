# Blimp UG 5.3：二元結果的中介。(a) probit 結果與因果效果；(b) logit 結果與條件間接效果
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.3")

# jaba 0.3.0 的限制：有 NA 的 dbern 節點一律被當成 marginalize（連沒有下游的 y 也是），
# 然後因為「也在 data 裡」而停下。繞法：
#   * x 有觀察值與缺失值的人分成兩組；缺失組的 x 改名為 xm（不在 data 裡），對 0/1 精確加總
#   * y 的缺失值沒有下游，直接只寫觀察到的 y（與 ML 下略過 NA 相同）
io <- which(!is.na(d$x))
im <- which(is.na(d$x))
ky1 <- which(!is.na(d$y[io]))
ky0 <- which(!is.na(d$y[im]))
dat <- list(x1 = d$x[io], m1 = d$m[io], m0 = d$m[im], y1 = d$y[io][ky1], y0 = d$y[im][ky0],
  ky1 = ky1, ky0 = ky0, N1 = length(io), N0 = length(im), Ny1 = length(ky1), Ny0 = length(ky0))

# (a) probit：Blimp 的 ORDINAL 二元變數是潛在反應 probit
code_a <- nimbleCode({
  # x 觀察到的人
  for (i in 1:N1) {
    x1[i] ~ dbern(phi(g0))
    m1[i] ~ dnorm(m_icept + alpha * x1[i], sd = s_m)
  }
  for (k in 1:Ny1) {
    y1[k] ~ dbern(phi(y_icept + beta * m1[ky1[k]] + tau * x1[ky1[k]]))
  }
  # x 缺失的人：xm 是離散潛在變數
  for (i in 1:N0) {
    xm[i] ~ dbern(phi(g0))
    m0[i] ~ dnorm(m_icept + alpha * xm[i], sd = s_m)
  }
  for (k in 1:Ny0) {
    y0[k] ~ dbern(phi(y_icept + beta * m0[ky0[k]] + tau * xm[ky0[k]]))
  }
})

# (b) logit 結果
code_b <- nimbleCode({
  for (i in 1:N1) {
    x1[i] ~ dbern(phi(g0))
    m1[i] ~ dnorm(m_icept + alpha * x1[i], sd = s_m)
  }
  for (k in 1:Ny1) {
    y1[k] ~ dbern(ilogit(y_icept + beta * m1[ky1[k]] + tau * x1[ky1[k]]))
  }
  for (i in 1:N0) {
    xm[i] ~ dbern(phi(g0))
    m0[i] ~ dnorm(m_icept + alpha * xm[i], sd = s_m)
  }
  for (k in 1:Ny0) {
    y0[k] ~ dbern(ilogit(y_icept + beta * m0[ky0[k]] + tau * xm[ky0[k]]))
  }
})

effects_a <- function(p) {
  den <- sqrt(p$beta^2 * p$s_m^2 + 1)
  e0 <- p$y_icept + p$beta * p$m_icept
  p_x0 <- pnorm(e0 / den)
  p_x1 <- pnorm((e0 + p$beta * p$alpha + p$tau) / den)
  nie <- p_x1 - pnorm((e0 + p$tau) / den)
  nde <- pnorm((e0 + p$tau) / den) - p_x0
  c(s_m2 = p$s_m^2, den = den, p_x0 = p_x0, p_x1 = p_x1, nie = nie, nde = nde, te = p_x1 - p_x0)
}
effects_b <- function(p) {
  ab <- function(x) {
    e <- exp(p$y_icept + p$beta * (p$m_icept + p$alpha * x) + p$tau * x)
    p$alpha * p$beta * e / (1 + e)^2
  }
  c(s_m2 = p$s_m^2, ab_x0 = ab(0), ab_x1 = ab(1), ab_diff = ab(1) - ab(0))
}

t0 <- tic()
fit_a <- jaba_ml(code_a, dat, latent = "xm")
sec_a <- tic() - t0
print(fit_a)
t0 <- tic()
fit_b <- jaba_ml(code_b, dat, latent = "xm")
sec_b <- tic() - t0
print(fit_b)

ml_a <- ml_table(fit_a, effects_a)
ml_b <- ml_table(fit_b, effects_b)

cf <- "Coefficients"
gp <- "GENERATED PARAMETERS"
blimp_a <- parse_blimp_out("5.3", 1)
blimp_b <- parse_blimp_out("5.3", 2)
spec_a <- list(
  m_icept = bp("m", "Intercept"), alpha = bp("m", "x", cf), s_m2 = bp("m", "Residual Var."),
  y_icept = bp("y", "Intercept", cf), beta = bp("y", "m", cf), tau = bp("y", "x", cf),
  g0 = bp("x", "Grand Mean"),
  den = bp(NULL, "den", part = gp), p_x0 = bp(NULL, "p_x0", part = gp), p_x1 = bp(NULL, "p_x1", part = gp),
  nie = bp(NULL, "nie", part = gp), nde = bp(NULL, "nde", part = gp), te = bp(NULL, "te", part = gp))
spec_b <- list(
  m_icept = bp("m", "Intercept"), alpha = bp("m", "x", cf), s_m2 = bp("m", "Residual Var."),
  y_icept = bp("logit(y)", "Intercept", cf), beta = bp("logit(y)", "m", cf), tau = bp("logit(y)", "x", cf),
  g0 = bp("x", "Grand Mean"),
  ab_x0 = bp(NULL, "ab_x0", part = gp), ab_x1 = bp(NULL, "ab_x1", part = gp),
  ab_diff = bp(NULL, "ab_diff", part = gp))

tab <- rbind(
  compare_and_write("5.3", ml_a, blimp_a, spec_a, write = FALSE, model = "a: probit"),
  compare_and_write("5.3", ml_b, blimp_b, spec_b, write = FALSE, model = "b: logit"))
write_compare(tab, "5.3")
nmiss <- sum(is.na(d[, c("y", "m", "x")]))
write_fit_rows(list(fit_row(fit_a, "a: probit", nrow(d), nmiss, sec_a),
  fit_row(fit_b, "b: logit", nrow(d), nmiss, sec_b)), "5.3")
