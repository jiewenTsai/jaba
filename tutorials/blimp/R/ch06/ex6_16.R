# Ex6.16 三層成長模式：測量時間點（第 1 層）在人（第 2 層）之內、人在叢集（第 3 層）之內。
# 6.16a：第 2、3 層都有相關的隨機截距與時間斜率；6.16b：第 3 層只有隨機截距。
# 每個第 3 層叢集連著它所有人的隨機效果（幾十維），jaba 用 Laplace
source("tutorials/blimp/R/ch06/ex6_common.R")

d <- read_blimp6("6.16")
l2 <- cluster_index(d$level2id)
l3 <- cluster_index(d$level3id)
J <- max(l2)
K <- max(l3)
dk <- as.numeric(cluster_value(d$d_k, l3) == max(d$d_k))

code_a <- nimbleCode({
  for (k in 1:K) {
    c0[k] ~ dnorm(0, sd = tau0_k)
    c1[k] ~ dnorm(r_k * c0[k], sd = tau1c_k)
  }
  for (j in 1:J) {
    b0[j] ~ dnorm(0, sd = tau0_j)
    b1[j] ~ dnorm(r_j * b0[j], sd = tau1c_j)
  }
  for (i in 1:N) {
    y[i] ~ dnorm(b00 + c0[l3[i]] + b0[l2[i]] + (b10 + c1[l3[i]] + b1[l2[i]]) * time[i] + b2 * dk[l3[i]] +
      b3 * time[i] * dk[l3[i]], sd = s_y)
  }
})

# 6.16b：第 3 層沒有隨機斜率
code_b <- nimbleCode({
  for (k in 1:K) {
    c0[k] ~ dnorm(0, sd = tau0_k)
  }
  for (j in 1:J) {
    b0[j] ~ dnorm(0, sd = tau0_j)
    b1[j] ~ dnorm(r_j * b0[j], sd = tau1c_j)
  }
  for (i in 1:N) {
    y[i] ~ dnorm(b00 + c0[l3[i]] + b0[l2[i]] + (b10 + b1[l2[i]]) * time[i] + b2 * dk[l3[i]] +
      b3 * time[i] * dk[l3[i]], sd = s_y)
  }
})

dat <- list(y = d$y_i, time = d$time_i, dk = dk, l2 = l2, l3 = l3, N = nrow(d), J = J, K = K)
inits <- list(b00 = mean(d$y_i, na.rm = TRUE), s_y = 3.5, tau0_k = 1.5, tau1c_k = 0.3, r_k = 0, tau0_j = 3,
  tau1c_j = 0.2, r_j = 0)

# 自動分層把每人的 b0、b1 放進求積、第 3 層的 c0、c1 放 Laplace：每個求積點都要做一次內層 Laplace，
# 記憶體超過 4 GB（std::bad_alloc，見 notes）。全部放 Laplace
fit_a <- timed_ml(code_a, dat, inits = inits, latent = list(random = c("c0", "c1", "b0", "b1", "y")))
print(fit_a)
fit_b <- timed_ml(code_b, dat, inits = inits[setdiff(names(inits), c("tau1c_k", "r_k"))],
  latent = list(random = c("c0", "b0", "b1", "y")))
print(fit_b)

vc <- function(est) {
  est["var_b0j"] <- est["tau0_j"]^2
  est["cov_b01j"] <- est["r_j"] * est["tau0_j"]^2
  est["var_b1j"] <- est["r_j"]^2 * est["tau0_j"]^2 + est["tau1c_j"]^2
  est["var_c0k"] <- est["tau0_k"]^2
  if (!is.na(est["r_k"])) {
    est["cov_c01k"] <- est["r_k"] * est["tau0_k"]^2
    est["var_c1k"] <- est["r_k"]^2 * est["tau0_k"]^2 + est["tau1c_k"]^2
  }
  est["var_e"] <- est["s_y"]^2
  est
}
est_a <- vc(flat_values(fit_a))
est_b <- vc(flat_values(fit_b))

map_a <- list(b00 = "y_i::Intercept", b10 = "y_i::time_i", b2 = "y_i::d_k.1", b3 = "y_i::time_i*d_k.1",
  var_b0j = "y_i::L2 : Var(Intercept)", cov_b01j = "y_i::L2 : Cov(time_i,Intercept)", var_b1j = "y_i::L2 : Var(time_i)",
  var_c0k = "y_i::L3 : Var(Intercept)", cov_c01k = "y_i::L3 : Cov(time_i,Intercept)", var_c1k = "y_i::L3 : Var(time_i)",
  var_e = "y_i::Residual Var.")
cmp_a <- compare_blimp(est_a, parse_blimp_out("6.16", 1), map_a)
cmp_a$model <- "6.16a"
map_b <- list(b00 = "y_i::Intercept", b10 = "y_i::time_i", b2 = "y_i::d_k.1", b3 = "y_i::time_i*d_k.1",
  var_b0j = "y_i::L2 : Var(Intercept[level2id])", var_b1j = "y_i::L2 : Var(time_i[level2id])",
  var_c0k = "y_i::L3 : Var(Intercept[level3id])", var_e = "y_i::Residual Var.")
cmp_b <- compare_blimp(est_b, parse_blimp_out("6.16", 2), map_b)
cmp_b$model <- "6.16b"
# 6.16b 的 L2 共變數那一列在 Blimp 輸出裡被拆成兩行，parse 讀不到：直接取
out <- readLines(sort(list.files(blimp_folder("6.16"), "\\.blimp-out$", full.names = TRUE))[2])
ln <- grep("L2:Cov(time_i[level2id],", out, fixed = TRUE)[1]
nums <- as.numeric(regmatches(out[ln], gregexpr("-?[0-9]+\\.[0-9]+", out[ln]))[[1]][1:2])
cmp_b <- rbind(cmp_b, data.frame(parameter = "cov_b01j", jaba = est_b["cov_b01j"], blimp = nums[1],
  blimp_sd = nums[2], diff_sd = (est_b["cov_b01j"] - nums[1]) / nums[2], model = "6.16b"))
cmp <- rbind(cmp_a, cmp_b)
fit_a$nll_b <- fit_b$nll
write_results("ex6_16", cmp, fit_a, n_obs = nrow(d), n_missing = sum(is.na(d$y_i)),
  note_fit = sprintf("6.16a shown; 6.16b: -logLik %.4f, %.1f s, convergence %d, max_grad %.2g", fit_b$nll,
    fit_b$sec_total, fit_b$convergence, fit_b$max_grad))
