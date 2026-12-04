# 第 4 章各例共用的小函數（只給 ch04 的腳本用；不改 blimp_helpers.R）
# 從 worktree 根目錄執行：Rscript tutorials/blimp/R/ch04/ex4_3.R

suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
source("tutorials/blimp/R/blimp_helpers.R")

res_dir <- "tutorials/blimp/results"

# jaba_values() 的結果攤平成具名向量：純量 "b0"，向量 "b[2]"，矩陣 "b[2, 3]"
flat_values <- function(vals) {
  out <- lapply(names(vals), \(nm) {
    x <- vals[[nm]]
    if (length(x) == 1) {
      return(stats::setNames(as.numeric(x), nm))
    }
    d <- dim(x)
    if (is.null(d)) {
      return(stats::setNames(as.numeric(x), paste0(nm, "[", seq_along(x), "]")))
    }
    idx <- arrayInd(seq_along(x), d)
    labs <- apply(idx, 1, paste, collapse = ", ")
    stats::setNames(as.numeric(x), paste0(nm, "[", labs, "]"))
  })
  unlist(out)
}

ml_values <- function(fit) flat_values(jaba_values(fit))

# 一列的配適資訊
fit_row <- function(fit, method = "ML", n_obs = NA, n_missing = NA, seconds = NULL) {
  data.frame(method = method, neg_loglik = fit$nll,
    seconds = if (is.null(seconds)) fit$sec_fit else seconds,
    convergence = fit$convergence, max_grad = fit$max_grad, n_obs = n_obs, n_missing = n_missing)
}

write_results <- function(ex, cmp, fit_tab) {
  utils::write.csv(cmp, file.path(res_dir, paste0("ex", ex, ".csv")), row.names = FALSE)
  utils::write.csv(fit_tab, file.path(res_dir, paste0("ex", ex, "_fit.csv")), row.names = FALSE)
  print(cmp, digits = 4)
  print(fit_tab)
  invisible(cmp)
}

# 變異數：Blimp 報變異數，BUGS 寫標準差。把 s_* 換成平方
add_var <- function(est, sd_name, var_name = paste0(sd_name, "^2")) {
  est[var_name] <- est[sd_name]^2
  est
}

# 遺漏值個數（data frame 的指定欄）
n_na <- function(df, vars) sum(is.na(df[, vars]))

# 以 ML 的共變異做 Wald 檢定：H0 是 L %*% beta = 0
wald_test <- function(est, vc, L) {
  d <- L %*% est
  stat <- as.numeric(t(d) %*% solve(L %*% vc %*% t(L)) %*% d)
  c(chisq = stat, df = nrow(L), p = stats::pchisq(stat, nrow(L), lower.tail = FALSE))
}

timed <- function(expr) {
  t0 <- proc.time()[["elapsed"]]
  val <- expr
  attr(val, "seconds") <- proc.time()[["elapsed"]] - t0
  val
}

# ELGM（jaba(method = "bayes")）的後驗中位數：log_par 的參數取原尺度表
bayes_median <- function(fb) {
  s <- fb$summary
  v <- stats::setNames(s$q500, s$par)
  if (!is.null(fb$summary_orig)) {
    o <- fb$summary_orig
    v <- c(v, stats::setNames(o$q500, o$par))
  }
  v
}

# 對照表加 bayes（後驗中位數）與 diff_sd_bayes 兩欄；"s^2" 用 s 的中位數平方（中位數在單調轉換下不變）
add_bayes <- function(cmp, fb) {
  med <- bayes_median(fb)
  cmp$bayes <- vapply(cmp$parameter, \(p) {
    if (p %in% names(med)) {
      return(unname(med[p]))
    }
    base <- sub("\\^2$", "", p)
    if (grepl("\\^2$", p) && base %in% names(med)) {
      return(unname(med[base]^2))
    }
    NA_real_
  }, numeric(1))
  cmp$diff_sd_bayes <- (cmp$bayes - cmp$blimp) / cmp$blimp_sd
  cmp
}

# 跑 ELGM 並回傳 list(fit, row)
run_bayes <- function(code, dat, n_obs = NA, n_missing = NA, ...) {
  t0 <- proc.time()[["elapsed"]]
  fb <- jaba(code, dat, method = "bayes", ...)
  sec <- proc.time()[["elapsed"]] - t0
  print(fb)
  row <- data.frame(method = paste("ELGM:", fb$method %||% "bayes"), neg_loglik = NA, seconds = sec,
    convergence = NA, max_grad = NA, n_obs = n_obs, n_missing = n_missing)
  list(fit = fb, row = row)
}

# Blimp 輸出裡同名區塊出現多次（例如多類別 logit 的 logit(y) 兩段）：取第 k 段的參數
blimp_pick <- function(blimp, block, parameter, k = 1, section = NULL) {
  sel <- which(blimp$block == block & blimp$parameter == parameter)
  if (!is.null(section)) sel <- intersect(sel, which(blimp$section == section))
  if (length(sel) < k) return(c(estimate = NA, sd = NA))
  c(estimate = blimp$estimate[sel[k]], sd = blimp$sd[sel[k]])
}

# 手寫的對照表：rows 是 list(jaba 名稱 = c(estimate, sd))
compare_rows <- function(jaba_est, rows) {
  out <- data.frame(parameter = names(rows), jaba = unname(jaba_est[names(rows)]),
    blimp = vapply(rows, \(r) unname(r[1]), numeric(1)), blimp_sd = vapply(rows, \(r) unname(r[2]), numeric(1)),
    row.names = NULL)
  out$diff_sd <- (out$jaba - out$blimp) / out$blimp_sd
  out
}
