# Blimp UG 5.19：隨機截距交叉延宕模式（RI-CLPM）與四個延伸：
#   a 基本模式；b z1 作為各期觀察值的共變量；c z1 預測隨機截距；
#   d 隨機截距預測遠端結果 z2；e 各期的個人內殘差預測 z2
# BUGS 碼由同一個模板產生（只差幾行），所以用字串組成，jaba() 接受 BUGS 文字
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.19")
X <- as.matrix(d[, paste0("x", 1:5)])
Y <- as.matrix(d[, paste0("y", 1:5)])
dat <- list(X = X, Y = Y, z1 = d$z1, z2 = d$z2, N = nrow(d), Tn = 5)

riclpm_code <- function(variant) {
  cov_on_obs <- variant == "b"
  cov_on_ri <- variant == "c"
  paste0("{
  for (i in 1:N) {
    # 隨機截距 etax、etay：兩個獨立標準常態的 Cholesky 組合
    u1[i] ~ dnorm(0, sd = 1)
    u2[i] ~ dnorm(0, sd = 1)
    etax[i] <- ", if (cov_on_ri) "gx * z1[i] + ", "s_ex * u1[i]
    etay[i] <- ", if (cov_on_ri) "gy * z1[i] + ", "s_ey * (r_e * u1[i] + sqrt(1 - r_e^2) * u2[i])
    for (t in 1:Tn) {
      # 個人內殘差 rx、ry（函數，不是隨機變數）
      mx[i, t] <- mux[t] + etax[i]", if (cov_on_obs) " + a[t] * z1[i]", "
      my[i, t] <- muy[t] + etay[i]", if (cov_on_obs) " + b[t] * z1[i]", "
      rx[i, t] <- X[i, t] - mx[i, t]
      ry[i, t] <- Y[i, t] - my[i, t]
    }
    # 同一期的 x、y 殘差相關：y 條件在 x 的殘差上（c[t] = cov / var_x）
    X[i, 1] ~ dnorm(mx[i, 1], sd = sx[1])
    Y[i, 1] ~ dnorm(my[i, 1] + c[1] * rx[i, 1], sd = sy[1])
    for (t in 2:Tn) {
      ex[i, t] <- X[i, t] - (mx[i, t] + bxx[t - 1] * rx[i, t - 1] + bxy[t - 1] * ry[i, t - 1])
      X[i, t] ~ dnorm(mx[i, t] + bxx[t - 1] * rx[i, t - 1] + bxy[t - 1] * ry[i, t - 1], sd = sx[t])
      Y[i, t] ~ dnorm(my[i, t] + byy[t - 1] * ry[i, t - 1] + byx[t - 1] * rx[i, t - 1] + c[t] * ex[i, t],
        sd = sy[t])
    }",
    if (variant == "d") "
    z2[i] ~ dnorm(d0 + d_x * etax[i] + d_y * etay[i], sd = s_z)",
    if (variant == "e") "
    z2[i] ~ dnorm(d0 + inprod(dx[1:Tn], rx[i, 1:Tn]) + inprod(dy[1:Tn], ry[i, 1:Tn]), sd = s_z)", "
  }
  s_ex ~ dunif(0, 100)
  s_ey ~ dunif(0, 100)
  r_e ~ dunif(-1, 1)
}")
}

base_inits <- list(mux = colMeans(X), muy = colMeans(Y), s_ex = 1, s_ey = 1.5, r_e = 0.3,
  sx = rep(2, 5), sy = rep(2.5, 5), c = rep(0, 5), bxx = rep(0, 4), bxy = rep(0, 4), byy = rep(0, 4),
  byx = rep(0, 4))
extra_inits <- list(a = list(), b = list(a = rep(0, 5), b = rep(0, 5)), c = list(gx = 0, gy = 0),
  d = list(d0 = 0, d_x = 0, d_y = 0, s_z = 4), e = list(d0 = 0, dx = rep(0, 5), dy = rep(0, 5), s_z = 4))

derived <- function(p) {
  out <- c(var_ex = p$s_ex^2, var_ey = p$s_ey^2, cov_e = p$r_e * p$s_ex * p$s_ey)
  out <- c(out, stats::setNames(p$sx^2, sprintf("resvar_x%d", 1:5)),
    stats::setNames(p$sy^2 + p$c^2 * p$sx^2, sprintf("resvar_y%d", 1:5)),
    stats::setNames(p$c * p$sx^2, sprintf("cov_xy%d", 1:5)))
  if (!is.null(p$s_z)) out <- c(out, var_z2 = p$s_z^2)
  out
}

make_spec <- function(variant) {
  cf <- "Coefficients"
  spec <- list(var_ex = bp("etax", "Residual Var."), var_ey = bp("etay", "Residual Var."),
    cov_e = bp("etay", "Cov(etax,etay)"))
  for (t in 1:5) {
    spec[[sprintf("mux[%d]", t)]] <- bp(paste0("x", t), "Intercept", cf)
    spec[[sprintf("muy[%d]", t)]] <- bp(paste0("y", t), "Intercept", cf)
    spec[[sprintf("resvar_x%d", t)]] <- bp(paste0("x", t), "Residual Var.")
    spec[[sprintf("resvar_y%d", t)]] <- bp(paste0("y", t), "Residual Var.")
    spec[[sprintf("cov_xy%d", t)]] <- bp(NULL, sprintf("Cov(x%d,y%d)", t, t))
  }
  for (t in 2:5) {
    spec[[sprintf("bxx[%d]", t - 1)]] <- bp(paste0("x", t), paste0("rx", t - 1), cf)
    spec[[sprintf("bxy[%d]", t - 1)]] <- bp(paste0("x", t), paste0("ry", t - 1), cf)
    spec[[sprintf("byy[%d]", t - 1)]] <- bp(paste0("y", t), paste0("ry", t - 1), cf)
    spec[[sprintf("byx[%d]", t - 1)]] <- bp(paste0("y", t), paste0("rx", t - 1), cf)
  }
  if (variant == "b") {
    for (t in 1:5) {
      spec[[sprintf("a[%d]", t)]] <- bp(paste0("x", t), "z1", cf)
      spec[[sprintf("b[%d]", t)]] <- bp(paste0("y", t), "z1", cf)
    }
  }
  if (variant == "c") {
    spec$gx <- bp("etax", "z1", cf)
    spec$gy <- bp("etay", "z1", cf)
  }
  if (variant == "d") {
    spec$d0 <- bp("z2", "Intercept", cf)
    spec$d_x <- bp("z2", "etax", cf)
    spec$d_y <- bp("z2", "etay", cf)
    spec$var_z2 <- bp("z2", "Residual Var.")
  }
  if (variant == "e") {
    spec$d0 <- bp("z2", "Intercept", cf)
    for (t in 1:5) {
      spec[[sprintf("dx[%d]", t)]] <- bp("z2", paste0("rx", t), cf)
      spec[[sprintf("dy[%d]", t)]] <- bp("z2", paste0("ry", t), cf)
    }
    spec$var_z2 <- bp("z2", "Residual Var.")
  }
  spec
}

# .blimp-out 依檔名排序：a, a.loop, b, b.loop, ...：非迴圈版是 1, 3, 5, 7, 9
out_k <- c(a = 1, b = 3, c = 5, d = 7, e = 9)
labels <- c(a = "a: RI-CLPM", b = "b: z1 on observed scores", c = "c: z1 on random intercepts",
  d = "d: distal z2 on random intercepts", e = "e: distal z2 on within residuals")
tabs <- list()
rows <- list()
for (v in names(out_k)) {
  code <- riclpm_code(v)
  if (v == "a") writeLines(code, file.path(res_dir, "ex5_19a_code.txt"))
  t0 <- tic()
  dat_v <- dat
  if (!v %in% c("b", "c")) dat_v$z1 <- NULL
  if (!v %in% c("d", "e")) dat_v$z2 <- NULL
  # 潛在變數線性進入常態模式，Laplace（random 層）是精確的；預設的適應求積在 ulimit 4 GB 下 bad_alloc（見 notes）
  fit <- jaba_ml(code, dat_v, latent = list(random = c("u1", "u2")), inits = c(base_inits, extra_inits[[v]]))
  sec <- tic() - t0
  print(fit)
  ml <- ml_table(fit, derived)
  tabs[[v]] <- compare_and_write("5.19", ml, parse_blimp_out("5.19", out_k[[v]]), make_spec(v), write = FALSE,
    model = labels[[v]])
  rows[[v]] <- fit_row(fit, labels[[v]], nrow(d), 0, sec)
}
write_compare(do.call(rbind, tabs), "5.19")
write_fit_rows(rows, "5.19")
