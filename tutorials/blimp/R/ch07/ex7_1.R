# Ex 7.1 Selection model for linear regression（Blimp 7.1a 聚焦 MNAR、7.1b 擴散 MNAR）
# 缺失指標 m 的 probit 模型含 y 本身；y 缺失時是潛在變數，jaba 用求積積分掉
source("tutorials/blimp/R/ch07/ex7_common.R")

d <- read_blimp("7.1")
m_y <- as.integer(is.na(d$y))

code_7_1 <- function(diffuse) {
  sel <- if (diffuse) quote(a0 + a1 * y[i] + a2 * d1[i]) else quote(a0 + a1 * y[i])
  code <- substitute(nimbleCode({
    for (i in 1:N) {
      # 不完整預測變數 x1 的模型（Blimp 的 predictor model：x1 ~ d1 d2）；mx1 就是 x1 的總平均
      x1[i] ~ dnorm(mx1 + g1 * (d1[i] - md1) + g2 * (d2[i] - md2), sd = s_x1)
      # focal model：x1 以模型估計的總平均置中
      y[i] ~ dnorm(b0 + b1 * d1[i] + b2 * d2[i] + b3 * (x1[i] - mx1), sd = s_y)
      # missingness model：probit，殘差變異 1、門檻 0
      m[i] ~ dbern(phi(SEL))
      # auxiliary variables（序列式指定）
      x3[i] ~ dnorm(c0 + c1 * y[i] + c2 * d1[i] + c3 * d2[i] + c4 * (x1[i] - mx1), sd = s_x3)
      x2[i] ~ dnorm(e0 + e1 * x3[i] + e2 * y[i] + e3 * d1[i] + e4 * d2[i] + e5 * (x1[i] - mx1), sd = s_x2)
    }
  }), list(SEL = sel))
  eval(code)
}

dat <- list(y = d$y, m = m_y, x1 = d$x1, x2 = d$x2, x3 = d$x3, d1 = d$d1, d2 = d$d2,
  md1 = mean(d$d1), md2 = mean(d$d2), N = nrow(d))
inits <- list(b0 = 4, mx1 = 5.4, s_y = 1.4, s_x1 = 0.9, s_x2 = 0.9, s_x3 = 1, c0 = 2, e0 = 2, a0 = -0.7)

map_common <- list(
  b0 = "y::Intercept", b1 = "y::d1", b2 = "y::d2", b3 = "y::x1", var_y = "y::Residual Var.",
  a0 = "y.missing::Intercept", a1 = "y.missing::y",
  c0 = "x3::Intercept", c1 = "x3::y", c2 = "x3::d1", c3 = "x3::d2", c4 = "x3::x1", var_x3 = "x3::Residual Var.",
  e0 = "x2::Intercept", e1 = "x2::x3", e2 = "x2::y", e5 = "x2::x1", var_x2 = "x2::Residual Var.",
  mx1 = "x1::Grand Mean", var_x1 = "x1::Residual Var.")

run_one <- function(variant, k) {
  diffuse <- variant == "b"
  code <- code_7_1(diffuse)
  fit <- jaba_ml(code, dat, inits = inits)
  print(fit)
  est <- flat_values(fit)
  est["var_y"] <- est["s_y"]^2
  est["var_x1"] <- est["s_x1"]^2
  est["var_x2"] <- est["s_x2"]^2
  est["var_x3"] <- est["s_x3"]^2
  map <- map_common
  if (diffuse) map$a2 <- "y.missing::d1"
  tab <- compare_blimp(est, parse_blimp_out("7.1", k), map)
  # ELGM：外層參數多（> 6），jaba 自動改用稀疏格點
  t0 <- proc.time()[["elapsed"]]
  fb <- tryCatch(jaba_elgm(code, dat, inits = inits), error = function(e) e)
  sec_b <- proc.time()[["elapsed"]] - t0
  if (!inherits(fb, "error")) {
    med <- bayes_medians(fb)
    # 中位數在單調轉換下不變：變異數的後驗中位數 = SD 中位數的平方
    for (v in c("y", "x1", "x2", "x3")) med[paste0("var_", v)] <- med[paste0("s_", v)]^2
    tab$bayes_median <- unname(med[tab$parameter])
  } else {
    message("ELGM failed: ", conditionMessage(fb))
  }
  tab$model <- paste0("7.1", variant)
  fr <- fit_row(fit, nrow(d), sum(m_y))
  fr$model <- paste0("7.1", variant)
  list(tab = tab, fit = fr, sec_b = sec_b)
}

ra <- run_one("a", 1)
rb <- run_one("b", 2)
tab <- rbind(ra$tab[, intersect(names(ra$tab), names(rb$tab))], rb$tab[, intersect(names(ra$tab), names(rb$tab))])
tab$note <- ifelse(tab$parameter %in% c("a1", "a2"), "MNAR selection parameter", "")
write_results(tab, rbind(ra$fit, rb$fit), "7_1")
cat("ELGM seconds:", ra$sec_b, rb$sec_b, "\n")
