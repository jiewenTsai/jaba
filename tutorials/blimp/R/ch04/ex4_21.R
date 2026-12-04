# Ex4.21 傾向分數：焦點模式 y ~ d；傾向分數模式 logit P(d = 1) = x1..x4 的主效果與兩兩交互作用。
# x2、x3 完整；x1、x4（連續）、d（二元）、y 不完整。兩個模式一起估計，d 的遺漏用潛在類別 z 加總
# Blimp 另外存插補檔與預測的傾向分數（savepredicted）；jaba 不插補，傾向分數可由估計值算出
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.21")
dat <- list(y = df$y, x1 = df$x1, x2 = df$x2, x3 = df$x3, x4 = df$x4,
  d_f = ifelse(is.na(df$d), 0, df$d), od = as.numeric(!is.na(df$d)), eps = 1e-12, N = nrow(df),
  k1 = mean(df$x1, na.rm = TRUE), k2 = mean(df$x2), k3 = mean(df$x3), k4 = mean(df$x4, na.rm = TRUE))

code <- nimbleCode({
  for (i in 1:N) {
    # 不完整預測變項的模式：x1 | x2, x3；x4 | x1, x2, x3
    x1[i] ~ dnorm(m1 + q12 * (x2[i] - k2) + q13 * (x3[i] - k3), sd = s_x1)
    x4[i] ~ dnorm(m4 + q41 * (x1[i] - m1) + q42 * (x2[i] - k2) + q43 * (x3[i] - k3), sd = s_x4)
    # 傾向分數模式：為了數值穩定，估計時把 x 減去常數 k1..k4（樣本平均數）；估計後換回原尺度的係數 g
    u1[i] <- x1[i] - k1
    u2[i] <- x2[i] - k2
    u3[i] <- x3[i] - k3
    u4[i] <- x4[i] - k4
    eta[i] <- h0 + h1 * u1[i] + h2 * u2[i] + h3 * u3[i] + h4 * u4[i] + h12 * u1[i] * u2[i] + h13 * u1[i] * u3[i] +
      h14 * u1[i] * u4[i] + h23 * u2[i] * u3[i] + h24 * u2[i] * u4[i] + h34 * u3[i] * u4[i]
    pz[i, 2] <- ilogit(eta[i])
    pz[i, 1] <- 1 - pz[i, 2]
    z[i] ~ dcat(pz[i, 1:2])
    dv[i] <- z[i] - 1
    d_f[i] ~ dbern(od[i] * (eps + (1 - 2 * eps) * dv[i]))
    # 焦點模式
    y[i] ~ dnorm(b0 + b1 * dv[i], sd = s_y)
  }
})

inits <- list(m1 = 11.6, s_x1 = 3.3, m4 = 22, s_x4 = 4.4, b0 = 13.7, s_y = 6.1, b1 = 0, q12 = 0, q13 = 0, q41 = 0,
  q42 = 0, q43 = 0)
for (h in c("h0", paste0("h", 1:4), "h12", "h13", "h14", "h23", "h24", "h34")) inits[[h]] <- 0
fit <- jaba_ml(code, dat, inits = inits)
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y")
# 置中的係數 h 換回原尺度的 g：eta = h0 + sum hj (xj - kj) + sum hjk (xj - kj)(xk - kk)
k <- c(dat$k1, dat$k2, dat$k3, dat$k4)
H <- matrix(0, 4, 4)
pairs <- rbind(c(1, 2), c(1, 3), c(1, 4), c(2, 3), c(2, 4), c(3, 4))
for (p in seq_len(nrow(pairs))) {
  H[pairs[p, 1], pairs[p, 2]] <- est[paste0("h", pairs[p, 1], pairs[p, 2])]
}
Hs <- H + t(H)
hlin <- est[paste0("h", 1:4)]
glin <- hlin - drop(Hs %*% k)
est["g0"] <- est["h0"] - sum(hlin * k) + sum(H * outer(k, k))
est[paste0("g", 1:4)] <- glin
est[paste0("g", 5:10)] <- est[c("h12", "h13", "h14", "h23", "h24", "h34")]

blimp <- parse_blimp_out("4.21")
map <- list(b0 = "y::Intercept", b1 = "y::d", `s_y^2` = "y::Residual Var.",
  g0 = "logit(d)::Intercept", g1 = "logit(d)::x1", g2 = "logit(d)::x2", g3 = "logit(d)::x3", g4 = "logit(d)::x4",
  g5 = "logit(d)::x1*x2", g6 = "logit(d)::x1*x3", g7 = "logit(d)::x1*x4", g8 = "logit(d)::x2*x3",
  g9 = "logit(d)::x2*x4", g10 = "logit(d)::x3*x4", m1 = "x1::Grand Mean", m4 = "x4::Grand Mean")
cmp <- compare_blimp(est, blimp, map)
write_results("4_21", cmp, fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "x1", "x4", "d"))))
