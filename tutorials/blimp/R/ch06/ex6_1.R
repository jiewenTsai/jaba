# Ex6.1 兩層隨機截距迴歸：y_i ~ x1_i x2_i d1_i x3_j d2_j（grand mean 置中）
# d1_i 是有缺失的二元預測變數。jaba 的 marginalize 不接受「部分觀察」的離散變數，也不讓 Laplace 的
# 隨機效果進入被加總的區塊，所以 d1 缺失的列用 zeros trick 自己寫兩類的混合（見 notes/ch06.md）
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.1")
cl <- cluster_index(d$level2id)
J <- max(cl)
x3 <- cluster_value(d$x3_j, cl)
d2 <- cluster_value(d$d2_j, cl)
a <- which(!is.na(d$d1_i))
b <- which(is.na(d$d1_i))

code <- nimbleCode({
  for (j in 1:J) {
    # 第 2 層的不完整預測變數 x3_j
    x3[j] ~ dnorm(mu_x3 + g31 * (d2[j] - d2_bar), sd = s_x3)
    u_d1[j] ~ dnorm(0, sd = tau_d1)
    u_x1[j] ~ dnorm(0, sd = tau_x1)
    b0[j] ~ dnorm(0, sd = tau_y)
  }
  # d1 有觀察的列：d1 的 probit 模式、x1 的模式、分析模式
  for (i in 1:nA) {
    d1A[i] ~ dbern(phi(g20 + g21 * (x2A[i] - x2_bar) + g22 * (x3[clA[i]] - mu_x3) +
      g23 * (d2[clA[i]] - d2_bar) + u_d1[clA[i]]))
    x1A[i] ~ dnorm(mu_x1 + g11 * (d1A[i] - d1_bar) + g12 * (x2A[i] - x2_bar) + g13 * (x3[clA[i]] - mu_x3) +
      g14 * (d2[clA[i]] - d2_bar) + u_x1[clA[i]], sd = s_x1)
    yA[i] ~ dnorm(b00 + b0[clA[i]] + b1 * (x1A[i] - mu_x1) + b2 * (x2A[i] - x2_bar) + b3 * (d1A[i] - d1_bar) +
      b4 * (x3[clA[i]] - mu_x3) + b5 * d2[clA[i]], sd = s_y)
  }
  # d1 缺失的列：對 d1 = 0, 1 加總（x1 也缺失時，x1 用常態解析積分掉）
  for (i in 1:nB) {
    e1[i] <- (g20 + g21 * (x2B[i] - x2_bar) + g22 * (x3[clB[i]] - mu_x3) + g23 * (d2[clB[i]] - d2_bar) +
      u_d1[clB[i]])
    mx0[i] <- mu_x1 + g11 * (0 - d1_bar) + g12 * (x2B[i] - x2_bar) + g13 * (x3[clB[i]] - mu_x3) +
      g14 * (d2[clB[i]] - d2_bar) + u_x1[clB[i]]
    mx1[i] <- mx0[i] + g11
    xu0[i] <- ox1B[i] * x1B[i] + (1 - ox1B[i]) * mx0[i]
    xu1[i] <- ox1B[i] * x1B[i] + (1 - ox1B[i]) * mx1[i]
    sdy[i] <- sqrt(s_y^2 + (1 - ox1B[i]) * b1^2 * s_x1^2)
    my0[i] <- b00 + b0[clB[i]] + b1 * (xu0[i] - mu_x1) + b2 * (x2B[i] - x2_bar) + b3 * (0 - d1_bar) +
      b4 * (x3[clB[i]] - mu_x3) + b5 * d2[clB[i]]
    my1[i] <- my0[i] + b3 + b1 * (xu1[i] - xu0[i])
    ll0[i] <- log(phi(-e1[i])) + ox1B[i] * (-log(s_x1) - 0.5 * ((x1B[i] - mx0[i]) / s_x1)^2) +
      oyB[i] * (-log(sdy[i]) - 0.5 * ((yB[i] - my0[i]) / sdy[i])^2)
    ll1[i] <- log(phi(e1[i])) + ox1B[i] * (-log(s_x1) - 0.5 * ((x1B[i] - mx1[i]) / s_x1)^2) +
      oyB[i] * (-log(sdy[i]) - 0.5 * ((yB[i] - my1[i]) / sdy[i])^2)
    zeros[i] ~ dpois(C - log(exp(ll0[i]) + exp(ll1[i])))
  }
})

fill0 <- function(x) ifelse(is.na(x), 0, x)
dat <- list(yA = d$y_i[a], x1A = d$x1_i[a], x2A = d$x2_i[a], d1A = d$d1_i[a], clA = cl[a],
  yB = fill0(d$y_i[b]), oyB = as.numeric(!is.na(d$y_i[b])), x1B = fill0(d$x1_i[b]),
  ox1B = as.numeric(!is.na(d$x1_i[b])), x2B = d$x2_i[b], clB = cl[b], zeros = rep(0, length(b)), C = 1000,
  x3 = x3, d2 = d2, nA = length(a), nB = length(b), J = J,
  x2_bar = mean(d$x2_i), d2_bar = mean(d2), d1_bar = mean(d$d1_i, na.rm = TRUE))

inits <- list(mu_x3 = mean(x3, na.rm = TRUE), s_x3 = sd(x3, na.rm = TRUE), mu_x1 = mean(d$x1_i, na.rm = TRUE),
  s_x1 = sd(d$x1_i, na.rm = TRUE), b00 = mean(d$y_i, na.rm = TRUE), s_y = sd(d$y_i, na.rm = TRUE),
  tau_y = 1, tau_x1 = 1, tau_d1 = 0.5, g22 = 0)
fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
est <- add_squares(est, c("tau_y", "s_y"))

blimp <- parse_blimp_out("6.1")
map <- list(b00 = "y_i::Intercept", b1 = "y_i::x1_i", b2 = "y_i::x2_i", b3 = "y_i::d1_i",
  b4 = "y_i::x3_j", b5 = "y_i::d2_j", `tau_y^2` = "y_i::L2 : Var(Intercept)",
  `s_y^2` = "y_i::Residual Var.", mu_x1 = "x1_i::Grand Mean", mu_x3 = "x3_j::Grand Mean")
cmp <- compare_blimp(est, blimp, map)
cmp$note <- ""
cmp$note[cmp$parameter == "b00"] <- "d1 centred at its observed proportion (Blimp: model-based mean)"
# zeros trick 的常數 C 加進了 -logLik：扣掉（-logLik 不含 d1 缺失列的 2π 常數，見 notes）
fit$nll <- fit$nll - 1000 * length(b)
write_results("ex6_1", cmp, fit, n_obs = nrow(d),
  n_missing = sum(is.na(d[c("y_i", "x1_i", "d1_i")])) + sum(is.na(x3)),
  note_fit = "d1-missing rows by the zeros trick (constant C removed)")
