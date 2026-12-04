# Ex4.23 Wald 檢定：4.3 的迴歸，用 ML 的共變異矩陣自己算 Wald 卡方
source("tutorials/blimp/R/ch04/ex4_common.R")

df <- read_blimp("4.23")
dat <- list(y = df$y, x1 = df$x1, x2 = df$x2, d = df$d, dbar = mean(df$d), N = nrow(df))

code <- nimbleCode({
  for (i in 1:N) {
    y[i] ~ dnorm(b0 + b1 * (x1[i] - mu1) + b2 * (x2[i] - mu2) + b3 * d[i], sd = s_y)
    x1[i] ~ dnorm(mu1 + g11 * (d[i] - dbar), sd = s_x1)
    x2[i] ~ dnorm(mu2 + g21 * (x1[i] - mu1) + g22 * (d[i] - dbar), sd = s_x2)
  }
})

fit <- jaba_ml(code, dat)
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y")
sm <- summary(fit)
print(sm)

# 外層參數的共變異 = Hessian 的反矩陣（summary() 用的同一個 Hessian）
h <- outer_hessian(fit$model$obj, fit$par)
vc <- solve(h)
nm <- names(fit$par)
b <- c("b1", "b2", "b3")
idx <- match(b, nm)
beta <- fit$par[idx]
V <- vc[idx, idx]

tests <- list(
  `b1 = b2 = b3 = 0` = rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1)),
  `b1 = b2 = 0` = rbind(c(1, 0, 0), c(0, 1, 0)),
  `b1 = b2` = rbind(c(1, -1, 0))
)
wald <- do.call(rbind, lapply(names(tests), \(t) {
  w <- wald_test(beta, V, tests[[t]])
  data.frame(test = t, chisq = w[["chisq"]], df = w[["df"]], p = w[["p"]])
}))
# Blimp 的 Wald 統計量（Asparouhov & Muthén, 2021；後驗為本），從 .blimp-out 讀
out_lines <- readLines(list.files(blimp_folder("4.23"), pattern = "blimp-out$", full.names = TRUE))
blimp_w <- as.numeric(sub(".*\\s", "", trimws(grep("Wald Statistic", out_lines, value = TRUE))))
wald$blimp_chisq <- blimp_w
print(wald)
utils::write.csv(wald, file.path(res_dir, "ex4_23_wald.csv"), row.names = FALSE)

blimp <- parse_blimp_out("4.23")
map <- list(b0 = "y::Intercept", b1 = "y::x1", b2 = "y::x2", b3 = "y::d", `s_y^2` = "y::Residual Var.")
cmp <- compare_blimp(est, blimp, map)
cmp$se_ml <- c(sm$se[match(c("b0", "b1", "b2", "b3"), sm$par)], NA)
write_results("4_23", cmp, fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("y", "x1", "x2"))))
