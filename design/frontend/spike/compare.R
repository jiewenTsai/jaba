# 階段 0 原型的比對：自製前端（reader.R + codegen.R）對 jaba 現在的 nimble 前端
# 比兩件事：
#   1. 聯合密度：同一組完整參數（外層 + 潛在）下，兩邊的 -log p(y, u, θ) 相同
#   2. Laplace 積分後的外層目標函數 obj$fn 相同
# 兩邊都用 bayes = TRUE（先驗都算進去）、潛在變數都放 Laplace，參數都在原尺度
# 執行：在 jaba 原始碼目錄的上層執行 Rscript design/frontend/spike/compare.R，
# 或用 SPIKE_DIR 指定 spike 資料夾

library(jaba)
spike_dir <- Sys.getenv("SPIKE_DIR", "design/frontend/spike")
source(file.path(spike_dir, "reader.R"))
source(file.path(spike_dir, "codegen.R"))

# 同一個模式各建一次，在 n_pts 組隨機參數上比對
compare_frontends <- function(label, code, data, constants, fixed, random, draw_outer, draw_latent,
                              n_pts = 5, seed = 1) {
  mod <- suppressMessages(jaba(code, data = data, constants = constants, fixed = fixed, random = random,
    bayes = TRUE))
  stopifnot(length(mod$layers$log_par) == 0)
  ir <- bugs_ir(code, c(data, constants))
  full_names <- names(mod$obj$env$last.par)
  par_order <- unique(full_names)
  sp <- ir_to_rtmb(ir, c(data, constants))
  sp$parameters <- sp$parameters[par_order]
  obj_s <- RTMB::MakeADFun(sp$f, sp$parameters, random = random, silent = TRUE)
  set.seed(seed)
  rows <- lapply(seq_len(n_pts), \(k) {
    outer <- draw_outer()
    latent <- draw_latent()
    x_full <- c(outer, latent)
    joint_j <- mod$obj$env$f(x_full, order = 0)
    joint_s <- obj_s$env$f(x_full, order = 0)
    fn_j <- mod$obj$fn(outer)
    fn_s <- obj_s$fn(outer)
    data.frame(model = label, pt = k, joint_jaba = joint_j, joint_diff = joint_s - joint_j,
      laplace_jaba = fn_j, laplace_diff = fn_s - fn_j)
  })
  list(table = do.call(rbind, rows), ir = ir, code_text = sp$code_text)
}

# ---- 1. Seeds：左邊的 logit 連結、sd = 參數化、dunif ----
seeds_code <- nimbleCode({
  alpha0 ~ dnorm(0, sd = 10)
  alpha1 ~ dnorm(0, sd = 10)
  alpha2 ~ dnorm(0, sd = 10)
  alpha12 ~ dnorm(0, sd = 10)
  sigma ~ dunif(0, 10)
  for (i in 1:N) {
    b[i] ~ dnorm(0, sd = sigma)
    logit(p[i]) <- alpha0 + alpha1 * x1[i] + alpha2 * x2[i] + alpha12 * x1[i] * x2[i] + b[i]
    r[i] ~ dbin(p[i], n[i])
  }
})
seeds_data <- list(
  r = c(10, 23, 23, 26, 17, 5, 53, 55, 32, 46, 10, 8, 10, 8, 23, 0, 3, 22, 15, 32, 3),
  n = c(39, 62, 81, 51, 39, 6, 74, 72, 51, 79, 13, 16, 30, 28, 45, 4, 12, 41, 30, 51, 7),
  x1 = c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
  x2 = c(0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1)
)
res_seeds <- compare_frontends("Seeds", seeds_code, seeds_data, list(N = 21),
  fixed = c("alpha0", "alpha1", "alpha2", "alpha12", "sigma"), random = "b",
  draw_outer = \() c(rnorm(4, 0, 0.5), runif(1, 0.2, 1.5)), draw_latent = \() rnorm(21, 0, 0.5))

# ---- 2. HPV：dlogis 位置參數、ilogit、決定性節點串接、兩個概似 ----
hpv_code <- nimbleCode({
  for (i in 1:n) {
    u[i] ~ dlogis(0, 1)
    phi[i] <- ilogit(u[i])
    Z[i] ~ dbin(phi[i], N[i])
    Y[i] ~ dpois(T[i] * exp(th1 + th2 * phi[i]))
  }
  th1 ~ dnorm(0, sd = 100)
  th2 ~ dnorm(0, sd = 100)
})
hpv_data <- list(
  Z = c(7, 6, 10, 10, 1, 1, 10, 4, 35, 0, 10, 8, 4),
  N = c(111, 71, 162, 188, 145, 215, 166, 37, 173, 143, 229, 696, 93),
  Y = c(16, 215, 362, 97, 76, 62, 710, 56, 133, 28, 62, 413, 194),
  T = c(26983, 250930, 829348, 157775, 150467, 352445, 553066, 26751, 75815, 150302, 354993, 3683043,
    507218) / 1000
)
res_hpv <- compare_frontends("HPV", hpv_code, hpv_data, list(n = 13), fixed = c("th1", "th2"), random = "u",
  draw_outer = \() c(rnorm(1, -2.3, 0.1), rnorm(1, 20, 3)), draw_latent = \() rnorm(13, -2, 0.5))

# ---- 3. 2PL 寬格式：巢狀迴圈、矩陣資料 y[p, j]、分配參數裡的運算式 ----
set.seed(11)
n_person <- 300
n_item <- 10
a_true <- exp(rnorm(n_item, 0, 0.3))
b_true <- rnorm(n_item)
theta_true <- rnorm(n_person)
eta_true <- outer(theta_true, b_true, "-") * rep(a_true, each = n_person)
y_wide <- matrix(rbinom(n_person * n_item, 1, plogis(eta_true)), n_person, n_item)

wide_code <- nimbleCode({
  for (j in 1:J) {
    a[j] ~ dlnorm(0, sdlog = 1)
    b[j] ~ dnorm(0, sd = 2)
  }
  for (p in 1:P) {
    theta[p] ~ dnorm(0, sd = 1)
    for (j in 1:J) {
      y[p, j] ~ dbern(ilogit(a[j] * (theta[p] - b[j])))
    }
  }
})
res_wide <- compare_frontends("2PL wide", wide_code, list(y = y_wide), list(P = n_person, J = n_item),
  fixed = c("a", "b"), random = "theta",
  draw_outer = \() c(exp(rnorm(n_item, 0, 0.3)), rnorm(n_item)), draw_latent = \() rnorm(n_person))

# ---- 4. 2PL 長格式：巢狀索引 a[item[k]]、JAGS 精確度寫法 dnorm(0, 0.25)、左邊 logit ----
long_code <- nimbleCode({
  for (j in 1:J) {
    a[j] ~ dlnorm(0, 1)
    b[j] ~ dnorm(0, 0.25)
  }
  for (p in 1:P) {
    theta[p] ~ dnorm(0, 1)
  }
  for (k in 1:K) {
    logit(pr[k]) <- a[item[k]] * (theta[person[k]] - b[item[k]])
    y[k] ~ dbern(pr[k])
  }
})
make_long <- function(y_mat) {
  list(y = as.vector(y_mat), person = rep(seq_len(nrow(y_mat)), ncol(y_mat)),
    item = rep(seq_len(ncol(y_mat)), each = nrow(y_mat)))
}
long <- make_long(y_wide)
res_long <- compare_frontends("2PL long", long_code, list(y = long$y),
  list(person = long$person, item = long$item, K = length(long$y), P = n_person, J = n_item),
  fixed = c("a", "b"), random = "theta",
  draw_outer = \() c(exp(rnorm(n_item, 0, 0.3)), rnorm(n_item)), draw_latent = \() rnorm(n_person))

all_res <- list(res_seeds, res_hpv, res_wide, res_long)
tab <- do.call(rbind, lapply(all_res, `[[`, "table"))
cat("\n==== 兩個前端的差（自製 - nimble）====\n")
print(tab, digits = 6, row.names = FALSE)
cat("\n最大 |聯合密度差|：", format(max(abs(tab$joint_diff)), digits = 3), "\n")
cat("最大 |Laplace 目標差|：", format(max(abs(tab$laplace_diff)), digits = 3), "\n")

cat("\n==== HPV 的中介表示 ====\n")
print(ir_summary(res_hpv$ir), row.names = FALSE)
cat("\n==== HPV：自製前端產生的 RTMB 程式碼 ====\n")
cat(res_hpv$code_text, sep = "\n")

# ---- 5. 建模式的時間與記憶體：2PL 長格式，人數加大 ----
time_build <- function(n_person_big, n_item_big = 20) {
  set.seed(5)
  th <- rnorm(n_person_big)
  bb <- rnorm(n_item_big)
  y_big <- matrix(rbinom(n_person_big * n_item_big, 1, plogis(outer(th, bb, "-"))), n_person_big, n_item_big)
  lg <- make_long(y_big)
  cst <- list(person = lg$person, item = lg$item, K = length(lg$y), P = n_person_big, J = n_item_big)
  invisible(gc(reset = TRUE))
  t_j <- system.time(mod <- suppressMessages(jaba(long_code, data = list(y = lg$y), constants = cst,
    fixed = c("a", "b"), random = "theta", bayes = TRUE)))[["elapsed"]]
  mem_j <- sum(gc()[, 6])
  parts_j <- mod$timing
  rm(mod)
  invisible(gc(reset = TRUE))
  t0 <- proc.time()[["elapsed"]]
  ir <- bugs_ir(long_code, c(list(y = lg$y), cst))
  t1 <- proc.time()[["elapsed"]]
  sp <- ir_to_rtmb(ir, c(list(y = lg$y), cst))
  t2 <- proc.time()[["elapsed"]]
  obj_s <- RTMB::MakeADFun(sp$f, sp$parameters, random = "theta", silent = TRUE)
  t3 <- proc.time()[["elapsed"]]
  mem_s <- sum(gc()[, 6])
  data.frame(rows = length(lg$y), frontend = c("nimble", "spike"),
    total_sec = c(t_j, t3 - t0),
    parse_sec = c(parts_j[["parse"]], t1 - t0),
    generate_sec = c(parts_j[["generate"]], t2 - t1),
    tape_sec = c(parts_j[["tape"]], t3 - t2),
    peak_mb = c(mem_j, mem_s))
}
cat("\n==== 建模式的時間與記憶體（2PL 長格式，20 題）====\n")
timing <- do.call(rbind, lapply(c(500, 2000, 5000), time_build))
print(timing, digits = 4, row.names = FALSE)
