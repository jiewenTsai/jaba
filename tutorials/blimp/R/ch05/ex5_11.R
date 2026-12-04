# Blimp UG 5.11：偏態指標的 CFA，x2 與 y1 經 Yeo–Johnson 轉換後為常態
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.11")
# Yeo–Johnson：x >= 0 時 ((x + 1)^l - 1) / l；x < 0 時 -((1 - x)^(2 - l) - 1) / (2 - l)。
# 觀察值的密度 = 轉換值的常態密度 × Jacobian，log Jacobian = (l - 1) * sign(x) * log(|x| + 1)。
# BUGS 沒有這個分配，用 zeros trick：zeros[i] ~ dpois(C - loglik[i])，其對數機率 = loglik[i] - C
yj_parts <- function(v) list(a = abs(v) + 1, pos = as.numeric(v >= 0), sg = ifelse(v >= 0, 1, -1))
px <- yj_parts(d$x2)
py <- yj_parts(d$y1)
C <- 50
dat <- list(x1 = d$x1, x3 = d$x3, y2 = d$y2, y3 = d$y3, ax = px$a, posx = px$pos, sgx = px$sg,
  ay = py$a, posy = py$pos, sgy = py$sg, zx = rep(0, nrow(d)), zy = rep(0, nrow(d)), C = C, N = nrow(d))

code <- nimbleCode({
  for (i in 1:N) {
    z1[i] ~ dnorm(0, sd = 1)
    z2[i] ~ dnorm(0, sd = 1)
    eta_x[i] <- z1[i]
    eta_y[i] <- rho * z1[i] + sqrt(1 - rho^2) * z2[i]
    # Blimp 的 "latentx -> x1 x3"：第一個指標的負荷量固定為 1（因素變異數也固定為 1）
    x1[i] ~ dnorm(nu_x1 + eta_x[i], sd = s_x1)
    x3[i] ~ dnorm(nu_x3 + lam_x3 * eta_x[i], sd = s_x3)
    y2[i] ~ dnorm(nu_y2 + eta_y[i], sd = s_y2)
    y3[i] ~ dnorm(nu_y3 + lam_y3 * eta_y[i], sd = s_y3)
    # yjt(x2) ~ latentx
    tx[i] <- posx[i] * (pow(ax[i], lx) - 1) / lx - (1 - posx[i]) * (pow(ax[i], 2 - lx) - 1) / (2 - lx)
    llx[i] <- -0.9189385 - log(s_x2) - 0.5 * pow((tx[i] - nu_x2 - lam_x2 * eta_x[i]) / s_x2, 2) +
      (lx - 1) * sgx[i] * log(ax[i])
    zx[i] ~ dpois(C - llx[i])
    # yjt(y1) ~ latenty
    ty[i] <- posy[i] * (pow(ay[i], ly) - 1) / ly - (1 - posy[i]) * (pow(ay[i], 2 - ly) - 1) / (2 - ly)
    lly[i] <- -0.9189385 - log(s_y1) - 0.5 * pow((ty[i] - nu_y1 - lam_y1 * eta_y[i]) / s_y1, 2) +
      (ly - 1) * sgy[i] * log(ay[i])
    zy[i] ~ dpois(C - lly[i])
  }
  lx ~ dunif(0.01, 1.99)
  ly ~ dunif(0.01, 1.99)
  rho ~ dunif(-1, 1)
})

inits <- list(lx = 0.5, ly = 0.5, rho = 0, nu_x1 = 0, nu_x2 = 0, nu_x3 = 0, nu_y1 = 0, nu_y2 = 0, nu_y3 = 0,
  lam_x2 = 1, lam_x3 = 1, lam_y1 = 1, lam_y3 = 1, s_x1 = 1, s_x2 = 1, s_x3 = 1, s_y1 = 1, s_y2 = 1, s_y3 = 1)
t0 <- tic()
fit <- jaba_ml(code, dat, latent = c("z1", "z2"), inits = inits)
sec <- tic() - t0
print(fit)
ml <- ml_table(fit, \(p) c(v_x1 = p$s_x1^2, v_x2 = p$s_x2^2, v_x3 = p$s_x3^2, v_y1 = p$s_y1^2,
  v_y2 = p$s_y2^2, v_y3 = p$s_y3^2))

blimp <- parse_blimp_out("5.11")
cf <- "Coefficients"
spec <- list(
  rho = bp("latenty", "Cor(latentx,latenty)"),
  nu_x1 = bp("x1", "Intercept", cf), v_x1 = bp("x1", "Residual Var."),
  nu_x2 = bp("yjt(x2)", "Intercept", cf), lam_x2 = bp("yjt(x2)", "latentx", cf), v_x2 = bp("yjt(x2)", "Residual Var."),
  lx = bp("yjt(x2)", "Yeo-Johnson (lambda)"),
  nu_x3 = bp("x3", "Intercept", cf), lam_x3 = bp("x3", "latentx", cf), v_x3 = bp("x3", "Residual Var."),
  nu_y1 = bp("yjt(y1)", "Intercept", cf), lam_y1 = bp("yjt(y1)", "latenty", cf), v_y1 = bp("yjt(y1)", "Residual Var."),
  ly = bp("yjt(y1)", "Yeo-Johnson (lambda)"),
  nu_y2 = bp("y2", "Intercept", cf), v_y2 = bp("y2", "Residual Var."),
  nu_y3 = bp("y3", "Intercept", cf), lam_y3 = bp("y3", "latenty", cf), v_y3 = bp("y3", "Residual Var."))
compare_and_write("5.11", ml, blimp, spec)
write_fit(fit, "5.11", n_obs = nrow(d), n_missing = 0, sec = sec,
  extra = list(zeros_offset = C * 2 * nrow(d)))
