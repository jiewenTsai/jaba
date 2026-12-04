# Ex4.17 量表總分當預測變項：yscale ~ xscale + d1 + d2，xscale = x1 + ... + x7（4 類順序題，有遺漏）
# 4.17a：沒有輔助變項；4.17b：加上 y1:y5 ~ yscale 當輔助變項
# 寫法見 ex4_scale_tools.R：遺漏題目的組合逐一列出，每人的邊際概似用 zeros trick 加進目標函數
source("tutorials/blimp/R/ch04/ex4_common.R")
source("tutorials/blimp/R/ch04/ex4_scale_tools.R")

chain <- c(paste0("x", 1:7), "d1", "d2")
ncat <- c(rep(4, 7), 2, 2)
items <- paste0("x", 1:7)
focal <- "b0 + b1 * xs + b2 * d1 + b3 * d2"

run_version <- function(k, aux) {
  df <- read_blimp("4.17", k)
  sm <- build_scale_model(df, chain, ncat, items, focal, y = "yscale", aux = aux)
  cat("rows in the long format:", sm$n_rows, "\n")
  inits <- list(b0 = 18, b1 = 0.25, s_y = 4.3)
  for (v in chain) inits[[paste0("a_", v)]] <- 0
  fit <- jaba_ml(sm$code, sm$data, inits = inits, latent = if (is.null(aux)) NULL else "u",
    dcat_sum_one = TRUE)
  print(fit)
  est <- ml_values(fit)
  est <- add_var(est, "s_y")
  est <- add_taus(est, chain, ncat)
  blimp <- parse_blimp_out("4.17", k)
  yb <- unique(blimp$block[blimp$parameter == "xscale"])[1]
  fm <- list(b0 = paste0(yb, "::Intercept"), b1 = paste0(yb, "::xscale"), b2 = paste0(yb, "::d1"),
    b3 = paste0(yb, "::d2"), `s_y^2` = paste0(yb, "::Residual Var."))
  cmp <- compare_blimp(est, blimp, scale_map(chain, ncat, fm, yb))
  cmp$script <- c("Ex4.17a", "Ex4.17b")[k]
  row <- fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("yscale", chain, aux)))
  row$neg_loglik <- row$neg_loglik - sm$const
  row$script <- cmp$script[1]
  list(cmp = cmp, row = row)
}

ra <- run_version(1, NULL)
rb <- run_version(2, paste0("y", 1:5))
write_results("4_17", rbind(ra$cmp, rb$cmp), rbind(ra$row, rb$row))
