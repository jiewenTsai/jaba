# Ex4.1 平均數、變異數、相關：x1 y1 y2 的三變量常態（都有遺漏）
# jaba 不接受「部分遺漏的 dmnorm 列」，所以把三變量常態寫成依序的條件迴歸（同一個聯合分配）
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.1")
dat <- list(x1 = df$x1, y1 = df$y1, y2 = df$y2, N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    x1[i] ~ dnorm(m1, sd = s1)
    y1[i] ~ dnorm(m2 + c21 * (x1[i] - m1), sd = s2)
    y2[i] ~ dnorm(m3 + c31 * (x1[i] - m1) + c32 * (y1[i] - m2), sd = s3)
  }
})

fit <- jaba_ml(code, dat, inits = list(m1 = 10, m2 = 4, m3 = 28, s1 = 3, s2 = 1, s3 = 4))
print(fit)
v <- jaba_values(fit)

# 由條件迴歸的參數還原共變異矩陣
S <- matrix(0, 3, 3)
S[1, 1] <- v$s1^2
S[2, 1] <- v$c21 * S[1, 1]
S[2, 2] <- v$c21^2 * S[1, 1] + v$s2^2
S[3, 1] <- v$c31 * S[1, 1] + v$c32 * S[2, 1]
S[3, 2] <- v$c31 * S[2, 1] + v$c32 * S[2, 2]
S[3, 3] <- v$c31 * S[3, 1] + v$c32 * S[3, 2] + v$s3^2
S[upper.tri(S)] <- t(S)[upper.tri(S)]
R <- stats::cov2cor(S)
est <- c(m_x1 = v$m1, m_y1 = v$m2, m_y2 = v$m3, var_x1 = S[1, 1], var_y1 = S[2, 2], var_y2 = S[3, 3],
  cov_x1_y1 = S[2, 1], cov_x1_y2 = S[3, 1], cov_y1_y2 = S[3, 2],
  cor_x1_y1 = R[2, 1], cor_x1_y2 = R[3, 1], cor_y1_y2 = R[3, 2])

blimp_a <- parse_blimp_out("4.1", 1)
map <- list(m_x1 = "x1::Intercept", m_y1 = "y1::Intercept", m_y2 = "y2::Intercept",
  var_x1 = "x1::Residual Var.", var_y1 = "y1::Residual Var.", var_y2 = "y2::Residual Var.",
  cov_x1_y1 = "y2::Cov(x1,y1)", cov_x1_y2 = "y2::Cov(x1,y2)", cov_y1_y2 = "y2::Cov(y1,y2)",
  cor_x1_y1 = "y2::Cor(x1,y1)", cor_x1_y2 = "y2::Cor(x1,y2)", cor_y1_y2 = "y2::Cor(y1,y2)")
cmp <- compare_blimp(est, blimp_a, map)
cmp$script <- "Ex4.1a"

# 4.1b：phantom 變數的參數化與分離先驗；只比相關（加上平均數、變異數）
blimp_b <- parse_blimp_out("4.1", 2)
map_b <- map[1:6]
map_b$cor_x1_y1 <- "y2::x1 <-> y1"
map_b$cor_x1_y2 <- "y2::x1 <-> y2"
map_b$cor_y1_y2 <- "y2::y1 <-> y2"
cmp_b <- compare_blimp(est, blimp_b, map_b)
cmp_b$script <- "Ex4.1b"

write_results("4_1", rbind(cmp, cmp_b),
  fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("x1", "y1", "y2"))))
