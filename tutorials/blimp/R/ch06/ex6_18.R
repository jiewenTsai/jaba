# Ex6.18 兩層 MIMIC：4 個指標在第 1 層有一個因素 eta1（由 x1_i、x2_i 預測），在第 2 層有一個因素 eta2
# （由 x3_j 預測）；每個指標另有第 2 層的隨機截距。第一個指標的兩個負荷量固定為 1
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.18")
cl <- cluster_index(d$level2id)
J <- max(cl)
x3 <- cluster_value(d$x3_j, cl)
y <- as.matrix(d[c("y1_i", "y2_i", "y3_i", "y4_i")])

code <- nimbleCode({
  lam1[1] <- 1
  lam2[1] <- 1
  for (k in 2:4) {
    lam1[k] ~ dnorm(0, sd = 10)
    lam2[k] ~ dnorm(0, sd = 10)
  }
  for (j in 1:J) {
    eta2[j] ~ dnorm(c3 * (x3[j] - x3_bar), sd = psi2)
    for (k in 1:4) {
      u[j, k] ~ dnorm(0, sd = tau_u[k])
    }
  }
  for (i in 1:N) {
    eta1[i] ~ dnorm(c1 * (x1[i] - x1_bar) + c2 * (x2[i] - x2_bar), sd = psi1)
    for (k in 1:4) {
      y[i, k] ~ dnorm(nu[k] + lam1[k] * eta1[i] + lam2[k] * eta2[cl[i]] + u[cl[i], k], sd = s_e[k])
    }
  }
})

dat <- list(y = y, x1 = d$x1_i, x2 = d$x2_i, x3 = x3, cl = cl, N = nrow(d), J = J, x1_bar = mean(d$x1_i),
  x2_bar = mean(d$x2_i), x3_bar = mean(x3))
inits <- list(lam1 = c(NA, 1, 1, 1), lam2 = c(NA, 1, 1, 1), psi1 = 1, psi2 = 0.5, tau_u = rep(0.2, 4),
  s_e = rep(1, 4), nu = rep(0, 4))

fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
for (k in 1:4) {
  est[sprintf("var_u[%d]", k)] <- est[sprintf("tau_u[%d]", k)]^2
  est[sprintf("var_e[%d]", k)] <- est[sprintf("s_e[%d]", k)]^2
}
est["var_eta1"] <- est["psi1"]^2
est["var_eta2"] <- est["psi2"]^2

blimp <- parse_blimp_out("6.18")
map <- list(c1 = "laty_lev1::x1_i", c2 = "laty_lev1::x2_i", var_eta1 = "laty_lev1::Residual Var.",
  c3 = "laty_lev2::x3_j", var_eta2 = "laty_lev2::Residual Var.")
for (k in 1:4) {
  yk <- sprintf("y%d_i", k)
  map[[sprintf("nu[%d]", k)]] <- paste0(yk, "::Intercept")
  map[[sprintf("var_u[%d]", k)]] <- paste0(yk, "::L2 : Var(Intercept)")
  map[[sprintf("var_e[%d]", k)]] <- paste0(yk, "::Residual Var.")
  if (k > 1) {
    map[[sprintf("lam1[%d]", k)]] <- paste0(yk, "::laty_lev1")
    map[[sprintf("lam2[%d]", k)]] <- paste0(yk, "::laty_lev2")
  }
}
cmp <- compare_blimp(est, blimp, map)
write_results("ex6_18", cmp, fit, n_obs = nrow(d), n_missing = 0)
