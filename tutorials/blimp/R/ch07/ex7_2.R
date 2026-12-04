# Ex 7.2 Pattern mixture model for linear regression（Blimp 7.2a 只有截距差、7.2b 截距與 d1 斜率都差）
# 缺失指標 ymis 當預測變數；差異參數不可估計，用 Cohen's d = 0.2 乘殘差 SD 固定
source("tutorials/blimp/R/ch07/ex7_common.R")

d <- read_blimp("7.2")
ymis <- as.integer(is.na(d$y))

code_7_2 <- function(slope_diff) {
  # 7.2b 多一項：d1 × ymis 的斜率差 = -d × s_y
  extra <- if (slope_diff) quote(-cohensd * s_y * d1[i] * ymis[i]) else 0
  code <- substitute(nimbleCode({
    for (i in 1:N) {
      # 缺失型態的模型：P(ymis = 1) = Φ(mu_m)
      ymis[i] ~ dbern(phi(mu_m))
      # predictor models（Blimp：x1 d1 d2 ~ ymis，依序條件化）；完整的 d1、d2 用 probit
      d2[i] ~ dbern(phi(k0 + k1 * ymis[i]))
      d1[i] ~ dbern(phi(h0 + h1 * (d2[i] - md2) + h2 * ymis[i]))
      x1[i] ~ dnorm(mx1 + f1 * (d1[i] - md1) + f2 * (d2[i] - md2) + f3 * (ymis[i] - mm), sd = s_x1)
      # Blimp 的輸出顯示它把 d2 也做了總平均置中（Grand Mean Centered: x1 d2），這裡照做
      # focal model：截距差 b0diff = d × s_y 固定（敏感度參數）
      y[i] ~ dnorm(b0obs + cohensd * s_y * ymis[i] + b1 * d1[i] + b2 * (d2[i] - md2) + b3 * (x1[i] - mx1) + EXTRA,
        sd = s_y)
      # auxiliary variables
      x3[i] ~ dnorm(c0 + c1 * y[i] + c2 * d1[i] + c3 * (d2[i] - md2) + c4 * (x1[i] - mx1), sd = s_x3)
      x2[i] ~ dnorm(e0 + e1 * x3[i] + e2 * y[i] + e3 * d1[i] + e4 * (d2[i] - md2) + e5 * (x1[i] - mx1), sd = s_x2)
    }
  }), list(EXTRA = extra))
  eval(code)
}

dat <- list(y = d$y, ymis = ymis, x1 = d$x1, x2 = d$x2, x3 = d$x3, d1 = d$d1, d2 = d$d2,
  md1 = mean(d$d1), md2 = mean(d$d2), mm = mean(ymis), cohensd = 0.2, N = nrow(d))
inits <- list(b0obs = 4, mx1 = 5.4, s_y = 1.4, s_x1 = 0.9, s_x2 = 0.9, s_x3 = 1, c0 = 2, e0 = 2, mu_m = -0.7)

run_one <- function(variant, k) {
  slope_diff <- variant == "b"
  code <- code_7_2(slope_diff)
  fit <- jaba_ml(code, dat, inits = inits)
  print(fit)
  est <- flat_values(fit)
  # 衍生量（Blimp 的 PARAMETERS）
  est["var_y"] <- est["s_y"]^2
  est["var_x1"] <- est["s_x1"]^2
  est["b0diff"] <- 0.2 * est["s_y"]
  est["p_mis"] <- pnorm(est["mu_m"])
  est["b0_mis"] <- est["b0obs"] + est["b0diff"]
  est["b0"] <- (1 - est["p_mis"]) * est["b0obs"] + est["p_mis"] * est["b0_mis"]
  est["x1_icept"] <- est["mx1"] - est["f1"] * dat$md1 - est["f3"] * dat$mm
  bl <- parse_blimp_out("7.2", k)
  ycoef <- if (slope_diff) "m.y" else "ymis"
  dot <- if (slope_diff) "." else "_"
  map <- list(b0obs = "y::Intercept", b0diff = paste0("y::", ycoef), b1 = "y::d1", b2 = "y::d2", b3 = "y::x1",
    var_y = "y::Residual Var.", mu_m = paste0(ycoef, "::Intercept"),
    h0 = "d1::Intercept", h1 = "d1::d2", h2 = paste0("d1::", ycoef), k0 = "d2::Intercept", k1 = paste0("d2::", ycoef),
    x1_icept = "x1::Intercept", f1 = "x1::d1", f2 = "x1::d2", f3 = paste0("x1::", ycoef), var_x1 = "x1::Residual Var.",
    c0 = "x3::Intercept", c1 = "x3::y", e0 = "x2::Intercept", e2 = "x2::y",
    p_mis = paste0("p", dot, "mis"), b0_mis = paste0("b0", dot, "mis"), b0 = "b0")
  if (slope_diff) {
    est["b1diff"] <- -0.2 * est["s_y"]
    est["b1_mis"] <- est["b1"] + est["b1diff"]
    est["b1_marg"] <- (1 - est["p_mis"]) * est["b1"] + est["p_mis"] * est["b1_mis"]
    map <- c(map, list(b1diff = "y::d1*m.y", b1_mis = "b1.mis", b1_marg = "b1"))
  }
  tab <- compare_blimp(est, bl, map)
  tab$model <- paste0("7.2", variant)
  tab$note <- ifelse(tab$parameter %in% c("b0diff", "b1diff"), "fixed: d = 0.2 times residual SD",
    ifelse(tab$parameter %in% c("p_mis", "b0_mis", "b0", "b1_mis", "b1_marg"), "derived (PARAMETERS)", ""))
  fr <- fit_row(fit, nrow(d), sum(ymis))
  fr$model <- paste0("7.2", variant)
  list(tab = tab, fit = fr)
}

ra <- run_one("a", 1)
rb <- run_one("b", 2)
write_results(rbind(ra$tab, rb$tab), rbind(ra$fit, rb$fit), "7_2")
