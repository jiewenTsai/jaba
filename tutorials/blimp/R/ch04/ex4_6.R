# Ex4.6 FCS 多重插補：jaba 不插補。模式為本的對應做法是寫一個聯合模式（依序分解），
# 遺漏值積分掉。x1、d2 完整（FIXED），d1（二元）、n1（4 類）、x2、y1 不完整：
#   d1 | x1, d2（probit）→ n1 | x1, d2, d1（多類別 logit）→ x2 | x1, d2, d1, n1 → y1 | 全部
# 鏈的最後一個（y1 | 其他）和 FCS 的 y1 插補模式是同一個條件分配，拿來對照
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.6")
dat <- list(y1 = df$y1, x2 = df$x2, x1c = df$x1 - mean(df$x1), d2c = df$d2 - mean(df$d2),
  df_ = ifelse(is.na(df$d1), 0, df$d1), od = as.numeric(!is.na(df$d1)),
  nh = outer(ifelse(is.na(df$n1), 1, df$n1), 1:4, "==") * 1, on = as.numeric(!is.na(df$n1)),
  one_d = rep(1, nrow(df)), one_n = rep(1, nrow(df)), eps = 1e-12, N = nrow(df))

code <- nimbleCode({
  c0[1] <- 0
  c1[1] <- 0
  c2[1] <- 0
  c3[1] <- 0
  for (i in 1:N) {
    # (d1, n1) 合成 8 類的 z（同 4.5）
    pd[i] <- phi(a0 + a1 * x1c[i] + a2 * d2c[i])
    for (k in 1:4) {
      e0[i, k] <- exp(c0[k] + c1[k] * x1c[i] + c2[k] * d2c[i])
      e1[i, k] <- exp(c0[k] + c1[k] * x1c[i] + c2[k] * d2c[i] + c3[k])
    }
    for (k in 1:4) {
      pz[i, k] <- (1 - pd[i]) * e0[i, k] / sum(e0[i, 1:4])
      pz[i, k + 4] <- pd[i] * e1[i, k] / sum(e1[i, 1:4])
    }
    z[i] ~ dcat(pz[i, 1:8])
    dz[i] <- step(z[i] - 4.5)
    nz[i] <- z[i] - 4 * dz[i]
    n2z[i] <- (nz[i] - 1) * (nz[i] - 3) * (nz[i] - 4) / 2
    n3z[i] <- -(nz[i] - 1) * (nz[i] - 2) * (nz[i] - 4) / 2
    n4z[i] <- (nz[i] - 1) * (nz[i] - 2) * (nz[i] - 3) / 6
    n1z[i] <- 1 - n2z[i] - n3z[i] - n4z[i]
    md_[i] <- dz[i] * df_[i] + (1 - dz[i]) * (1 - df_[i])
    mn_[i] <- n1z[i] * nh[i, 1] + n2z[i] * nh[i, 2] + n3z[i] * nh[i, 3] + n4z[i] * nh[i, 4]
    one_d[i] ~ dbern(1 - od[i] * (1 - eps - (1 - 2 * eps) * md_[i]))
    one_n[i] ~ dbern(1 - on[i] * (1 - eps - (1 - 2 * eps) * mn_[i]))
    # x2 | x1, d2, d1, n1
    x2[i] ~ dnorm(g0 + g1 * x1c[i] + g2 * d2c[i] + g3 * dz[i] + g4 * n2z[i] + g5 * n3z[i] + g6 * n4z[i],
      sd = s_x2)
    # y1 | x1, d1, d2, n1, x2
    y1[i] ~ dnorm(b0 + b1 * x1c[i] + b2 * dz[i] + b3 * d2c[i] + b4 * n2z[i] + b5 * n3z[i] + b6 * n4z[i] +
      b7 * x2[i], sd = s_y1)
  }
  for (k in 2:4) {
    c0[k] ~ dnorm(0, sd = 10)
    c1[k] ~ dnorm(0, sd = 10)
    c2[k] ~ dnorm(0, sd = 10)
    c3[k] ~ dnorm(0, sd = 10)
  }
})

fit <- jaba_ml(code, dat, inits = list(b0 = 10, s_y1 = 3, g0 = 8, s_x2 = 3))
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y1")

# FCS 的 y1 插補模式以 d1、n1 的「潛在反應」為預測變項（Blimp 的潛在變數 FCS），
# 和這裡用 0/1 虛擬編碼的條件迴歸不是同一組參數，所以不比斜率；改比模式隱含的邊際量
# （平均數、比例、SD），對照 Blimp 的 Grand Mean 與插補資料摘要（1000 組插補的平均）。
# 隱含的邊際量用模擬算：每人 200 次，從擬合的聯合模式抽 d1、n1、x2、y1
v <- jaba_values(fit)
set.seed(4060)
R <- 200
x1c <- rep(dat$x1c, R)
d2c <- rep(dat$d2c, R)
n_sim <- length(x1c)
d1s <- stats::rbinom(n_sim, 1, pnorm(v$a0 + v$a1 * x1c + v$a2 * d2c))
lin <- sapply(1:4, \(k) v$c0[k] + v$c1[k] * x1c + v$c2[k] * d2c + v$c3[k] * d1s)
pn <- exp(lin) / rowSums(exp(lin))
u <- stats::runif(n_sim)
n1s <- 1 + (u > pn[, 1]) + (u > rowSums(pn[, 1:2])) + (u > rowSums(pn[, 1:3]))
nd <- sapply(2:4, \(k) as.numeric(n1s == k))
x2s <- v$g0 + v$g1 * x1c + v$g2 * d2c + v$g3 * d1s + drop(nd %*% unlist(v[c("g4", "g5", "g6")])) +
  stats::rnorm(n_sim, 0, v$s_x2)
y1s <- v$b0 + v$b1 * x1c + v$b2 * d1s + v$b3 * d2c + drop(nd %*% unlist(v[c("b4", "b5", "b6")])) + v$b7 * x2s +
  stats::rnorm(n_sim, 0, v$s_y1)
marg <- c(mean_y1 = mean(y1s), sd_y1 = sd(y1s), p_d1 = mean(d1s), p_n1_2 = mean(n1s == 2),
  p_n1_3 = mean(n1s == 3), p_n1_4 = mean(n1s == 4), mean_x2 = mean(x2s), sd_x2 = sd(x2s))

# Blimp：Grand Mean（有後驗 SD）與插補資料摘要（沒有 SD）
out_lines <- readLines(list.files(blimp_folder("4.6"), pattern = "blimp-out$", full.names = TRUE)[1])
summ <- \(v, col) {
  ln <- grep(paste0("^\\s+", v, "\\s+-?[0-9]"), out_lines, value = TRUE)[1]
  as.numeric(strsplit(trimws(ln), "\\s+")[[1]][col + 1])
}
gm <- \(blk) {
  k <- grep(paste0("Missing variable:\\s+", blk, "\\b"), out_lines)
  ln <- grep("^Grand Mean ", out_lines[k:(k + 8)], value = TRUE)[1]
  as.numeric(strsplit(trimws(sub("Grand Mean", "", ln)), "\\s+")[[1]][1:2])
}
rows <- list(mean_y1 = gm("y1"), sd_y1 = c(summ("y1", 2), NA), p_d1 = c(summ("d1", 1), NA),
  p_n1_2 = c(summ("n1.2", 1), NA), p_n1_3 = c(summ("n1.3", 1), NA), p_n1_4 = c(summ("n1.4", 1), NA),
  mean_x2 = gm("x2"), sd_x2 = c(summ("x2", 2), NA))
cmp <- compare_rows(marg, rows)
cmp$note <- ifelse(is.na(cmp$blimp_sd), "Blimp: imputed-data summary (no posterior SD)", "Blimp: Grand Mean")
write_results("4_6", cmp, fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y1", "d1", "n1", "x2"))))
