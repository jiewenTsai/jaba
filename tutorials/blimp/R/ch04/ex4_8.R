# Ex4.8 交互作用：y ~ x + m + x*m + d；m 是完整的二元調節變項（FIXED），x（連續）與 d（二元）不完整
# x 以模式估計的平均數置中。腳本只寫 CENTER: x，但 Blimp 的輸出寫 "Grand Mean Centered: x d"
# （d 也置中；Blimp 附的 Ex4.8.R 分析插補資料時也把 d 置中），
# 所以焦點模式寫 d - mu_d，mu_d 是 d 的模式平均數。d 的遺漏用潛在類別 z 加總（同 4.10 的寫法）
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.8", 1)
stopifnot(all(df$m %in% 0:1))
dat <- list(y = df$y, x = df$x, m = df$m, mbar = mean(df$m),
  d_f = ifelse(is.na(df$d), 0, df$d), od = as.numeric(!is.na(df$d)), eps = 1e-12, N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    # d | m（probit）：z = 1 是 d = 0，z = 2 是 d = 1
    p_d[i] <- phi(c0 + c1 * (m[i] - mbar))
    pz[i, 1] <- 1 - p_d[i]
    pz[i, 2] <- p_d[i]
    z[i] ~ dcat(pz[i, 1:2])
    dv[i] <- z[i] - 1
    d_f[i] ~ dbern(od[i] * (eps + (1 - 2 * eps) * dv[i]))
    # x | d, m
    x[i] ~ dnorm(a0 + a1 * dv[i] + a2 * (m[i] - mbar), sd = s_x)
    mx[i] <- a0 + a1 * p_d[i] + a2 * (m[i] - mbar)
    # 焦點模式
    y[i] ~ dnorm(b0 + b1 * (x[i] - mu_x) + b2 * m[i] + b3 * (x[i] - mu_x) * m[i] + b4 * (dv[i] - mu_d), sd = s_y)
  }
  mu_x <- mean(mx[1:N])
  mu_d <- mean(p_d[1:N])
})

fit <- jaba_ml(code, dat, inits = list(a0 = 14, s_x = 6, b0 = 22, s_y = 4))
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y")
v <- jaba_values(fit)
est["mu_x"] <- mean(v$a0 + v$a1 * pnorm(v$c0 + v$c1 * (dat$m - dat$mbar)) + v$a2 * (dat$m - dat$mbar))
# 簡單斜率：m = 0 與 m = 1 時 x 的斜率
est["slope_m0"] <- v$b1
est["slope_m1"] <- v$b1 + v$b3

# Blimp 的簡單斜率在 "Conditional Effects" 區段，共用的 parse 不讀；這裡自己抓
simple_slopes <- function(k) {
  out <- readLines(sort(list.files(blimp_folder("4.8"), pattern = "blimp-out$", full.names = TRUE))[k])
  i0 <- grep("x \\| m.1 @ 0", out)
  i1 <- grep("x \\| m.1 @ 1", out)
  get <- \(i) as.numeric(strsplit(trimws(grep("Slope", out[i:(i + 3)], value = TRUE)[1]), "\\s+")[[1]][2:3])
  list(slope_m0 = get(i0), slope_m1 = get(i1))
}

map <- list(b0 = "y::Intercept", b1 = "y::x", b2 = "y::m.1", b3 = "y::x*m.1", b4 = "y::d",
  `s_y^2` = "y::Residual Var.", mu_x = "x::Grand Mean")
cmps <- lapply(1:2, \(k) {
  cmp <- compare_blimp(est, parse_blimp_out("4.8", k), map)
  ss <- simple_slopes(k)
  cmp <- rbind(cmp, compare_rows(est, ss))
  cmp$script <- c("Ex4.8a", "Ex4.8b")[k]
  cmp
})
write_results("4_8", do.call(rbind, cmps), fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "x", "d"))))
