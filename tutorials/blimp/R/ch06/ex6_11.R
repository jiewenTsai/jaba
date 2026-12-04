# Ex6.11 跨層交互作用：x_i（潛在組平均數置中）× m_j（總平均數置中），x_i 的斜率有隨機效果。
# 6.11a（混合模式寫法）與 6.11b（多層 SEM 寫法）是同一個模式，jaba 只估一次
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.11")
cl <- cluster_index(d$level2id)
J <- max(cl)
m <- cluster_value(d$m_j, cl)

code <- nimbleCode({
  for (j in 1:J) {
    m[j] ~ dnorm(mu_m, sd = s_m)
    u_x[j] ~ dnorm(0, sd = tau_x)
    mx[j] <- mu_x + g1 * (m[j] - mu_m) + u_x[j]
    b0[j] ~ dnorm(0, sd = tau0)
    b1[j] ~ dnorm(k10 * b0[j], sd = tau1c)
  }
  for (i in 1:N) {
    x[i] ~ dnorm(mx[cl[i]], sd = s_x)
    y[i] ~ dnorm(b00 + b0[cl[i]] + (b10 + b1[cl[i]]) * (x[i] - mx[cl[i]]) + b2 * (m[cl[i]] - mu_m) +
      b3 * (x[i] - mx[cl[i]]) * (m[cl[i]] - mu_m), sd = s_y)
  }
})

dat <- list(y = d$y_i, x = d$x_i, m = m, cl = cl, N = nrow(d), J = J)
inits <- list(mu_m = mean(m, na.rm = TRUE), s_m = sd(m, na.rm = TRUE), mu_x = mean(d$x_i, na.rm = TRUE),
  s_x = sd(d$x_i, na.rm = TRUE), tau_x = 1, b00 = mean(d$y_i, na.rm = TRUE), s_y = sd(d$y_i, na.rm = TRUE),
  tau0 = 1, tau1c = 0.3, k10 = 0)

fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
est["var_b0"] <- est["tau0"]^2
est["cov_b01"] <- est["k10"] * est["tau0"]^2
est["var_b1"] <- est["k10"]^2 * est["tau0"]^2 + est["tau1c"]^2
est["var_e"] <- est["s_y"]^2
# 單純斜率：m_j 在平均數 ± 1 SD 時 x_i 的斜率（Blimp 的 SIMPLE 用 m_j 的模式 SD）
est["slope_m_plus1sd"] <- est["b10"] + est["b3"] * est["s_m"]
est["slope_m_minus1sd"] <- est["b10"] - est["b3"] * est["s_m"]

map_a <- list(b00 = "y_i::Intercept", b10 = "y_i::x_i", b2 = "y_i::m_j", b3 = "y_i::x_i*m_j",
  var_b0 = "y_i::L2 : Var(Intercept)", cov_b01 = "y_i::L2 : Cov(x_i,Intercept)", var_b1 = "y_i::L2 : Var(x_i)",
  var_e = "y_i::Residual Var.", mu_x = "x_i::Grand Mean", mu_m = "m_j::Grand Mean")
cmp_a <- compare_blimp(est, parse_blimp_out("6.11", 1), map_a)
cmp_a$blimp_script <- "6.11a"
map_b <- list(b00 = "beta0_j::Intercept", b2 = "beta0_j::m_j", var_b0 = "beta0_j::Residual Var.",
  b10 = "beta1_j::Intercept", b3 = "beta1_j::m_j", var_b1 = "beta1_j::Residual Var.",
  cov_b01 = "Cov(beta0_j,beta1_j)", var_e = "y_i::Residual Var.")
cmp_b <- compare_blimp(est, parse_blimp_out("6.11", 2), map_b)
cmp_b$blimp_script <- "6.11b"
cmp <- rbind(cmp_a, cmp_b)
# SIMPLE 的單純斜率不在 parse_blimp_out() 讀的區段：直接從輸出檔抓 "x_i | m_j @ +1 SD" 之後的 Slope 列
simple_slope <- function(label) {
  out <- readLines(sort(list.files(blimp_folder("6.11"), "\\.blimp-out$", full.names = TRUE))[1])
  at <- grep(label, out, fixed = TRUE)[1]
  ln <- grep("^\\s*Slope", out[at:(at + 3)], value = TRUE)[1]
  as.numeric(strsplit(trimws(ln), "\\s+")[[1]][2:3])
}
sp <- simple_slope("x_i | m_j @ +1 SD")
sm <- simple_slope("x_i | m_j @ -1 SD")
cmp <- rbind(cmp, data.frame(parameter = c("slope_m_plus1sd", "slope_m_minus1sd"),
  jaba = c(est["slope_m_plus1sd"], est["slope_m_minus1sd"]), blimp = c(sp[1], sm[1]),
  blimp_sd = c(sp[2], sm[2]), diff_sd = NA, blimp_script = "6.11a SIMPLE"))
cmp$diff_sd <- (cmp$jaba - cmp$blimp) / cmp$blimp_sd
write_results("ex6_11", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d[c("y_i", "x_i")])) + sum(is.na(m)))
