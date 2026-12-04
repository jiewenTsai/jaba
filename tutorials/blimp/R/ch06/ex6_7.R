# Ex6.7 叢集內變異數不同質（Blimp OPTIONS: hev）：每個叢集有自己的殘差變異數，
# log(sigma_j^2) = omega0 + w_j，w_j ~ N(0, tau_w)（Kasim & Raudenbush 1998）
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.7")
cl <- cluster_index(d$level2id)
J <- max(cl)
x3 <- cluster_value(d$x3_j, cl)
dj <- cluster_value(d$d_j, cl)

code <- nimbleCode({
  for (j in 1:J) {
    x3[j] ~ dnorm(mu_x3 + g31 * (dj[j] - d_bar), sd = s_x3)
    m1[j] <- mu_x1 + g13 * (x3[j] - mu_x3) + g14 * (dj[j] - d_bar) + u_x1[j]
    u_x1[j] ~ dnorm(0, sd = tau_x1)
    u_x2[j] ~ dnorm(0, sd = tau_x2)
    b0[j] ~ dnorm(0, sd = tau0)
    b1[j] ~ dnorm(k10 * b0[j], sd = tau1c)
    # 叢集的對數殘差變異數
    w[j] ~ dnorm(0, sd = tau_w)
    sd_y[j] <- exp(0.5 * (omega0 + w[j]))
  }
  for (i in 1:N) {
    x1[i] ~ dnorm(m1[cl[i]], sd = s_x1)
    x2[i] ~ dnorm(mu_x2 + g21 * (x1[i] - m1[cl[i]]) + g22 * (m1[cl[i]] - mu_x1) + g23 * (x3[cl[i]] - mu_x3) +
      g24 * (dj[cl[i]] - d_bar) + u_x2[cl[i]], sd = s_x2)
    y[i] ~ dnorm(b00 + b0[cl[i]] + (b10 + b1[cl[i]]) * (x1[i] - m1[cl[i]]) + b2 * (x2[i] - mu_x2) +
      b3 * (x3[cl[i]] - mu_x3) + b4 * (dj[cl[i]] - d_bar), sd = sd_y[cl[i]])
  }
})

dat <- list(y = d$y_i, x1 = d$x1_i, x2 = d$x2_i, x3 = x3, dj = dj, cl = cl, N = nrow(d), J = J,
  d_bar = mean(dj))
inits <- list(mu_x3 = mean(x3, na.rm = TRUE), s_x3 = sd(x3, na.rm = TRUE), mu_x1 = mean(d$x1_i, na.rm = TRUE),
  s_x1 = sd(d$x1_i, na.rm = TRUE), mu_x2 = mean(d$x2_i, na.rm = TRUE), s_x2 = sd(d$x2_i, na.rm = TRUE),
  b00 = mean(d$y_i, na.rm = TRUE), omega0 = log(0.36), tau_w = 0.3, tau0 = 0.5, tau1c = 0.1, tau_x1 = 0.5,
  tau_x2 = 0.5, k10 = 0)

fit <- timed_ml(code, dat, inits = inits)
print(fit)
est <- flat_values(fit)
est["var_b0"] <- est["tau0"]^2
est["cov_b01"] <- est["k10"] * est["tau0"]^2
est["var_b1"] <- est["k10"]^2 * est["tau0"]^2 + est["tau1c"]^2
# 叢集殘差變異數的分配是對數常態：四分位數與平均數
est["q25_var"] <- exp(est["omega0"] + stats::qnorm(0.25) * est["tau_w"])
est["q50_var"] <- exp(est["omega0"])
est["mean_var"] <- exp(est["omega0"] + est["tau_w"]^2 / 2)
est["q75_var"] <- exp(est["omega0"] + stats::qnorm(0.75) * est["tau_w"])

blimp <- parse_blimp_out("6.7")
map <- list(b00 = "y_i::Intercept", b10 = "y_i::x1_i", b2 = "y_i::x2_i", b3 = "y_i::x3_j", b4 = "y_i::d_j",
  var_b0 = "y_i::L2 : Var(Intercept)", cov_b01 = "y_i::L2 : Cov(x1_i,Intercept)", var_b1 = "y_i::L2 : Var(x1_i)",
  q25_var = "y_i::Q25% Residual Var.", q50_var = "y_i::Q50% Residual Var.", mean_var = "y_i::Mean Residual Var.",
  q75_var = "y_i::Q75% Residual Var.")
cmp <- compare_blimp(est, blimp, map)
cmp <- rbind(cmp, data.frame(parameter = c("omega0", "tau_w^2"), jaba = c(est["omega0"], est["tau_w"]^2),
  blimp = NA, blimp_sd = NA, diff_sd = NA))
write_results("ex6_7", cmp, fit, n_obs = nrow(d), n_missing = sum(is.na(d[c("y_i", "x1_i", "x2_i")])) + sum(is.na(x3)))
