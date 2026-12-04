# 第 7 章（MNAR）各例共用的小工具：載入 jaba 與 helpers、整理結果、寫 CSV
# 從 worktree 根目錄以 Rscript 執行各例腳本；各例腳本先 source 這個檔

suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
source("tutorials/blimp/R/blimp_helpers.R")
dir.create("tutorials/blimp/results", showWarnings = FALSE)

# jaba_ml 的估計攤平成命名向量：名字照 BUGS（b[2] 之類），原尺度
flat_values <- function(fit) {
  v <- jaba_values(fit)
  out <- unlist(lapply(names(v), \(nm) {
    x <- v[[nm]]
    if (length(x) == 1) return(stats::setNames(as.numeric(x), nm))
    idx <- if (is.null(dim(x))) as.character(seq_along(x)) else apply(arrayInd(seq_along(x), dim(x)), 1, paste, collapse = ", ")
    stats::setNames(as.numeric(x), paste0(nm, "[", idx, "]"))
  }))
  out
}

# 一列的配適摘要
fit_row <- function(fit, n_obs, n_missing, method = "ml") {
  data.frame(method = method, neg_loglik = fit$nll, seconds = round(fit$sec_fit, 2),
    convergence = fit$convergence, max_grad = signif(fit$max_grad, 3), n_obs = n_obs, n_missing = n_missing)
}

# 對照表加上 note 欄，寫檔
write_results <- function(tab, fit_tab, ex) {
  if (!"note" %in% names(tab)) tab$note <- ""
  tab$diff_sd[!is.finite(tab$diff_sd)] <- NA
  utils::write.csv(tab, sprintf("tutorials/blimp/results/ex%s.csv", ex), row.names = FALSE)
  utils::write.csv(fit_tab, sprintf("tutorials/blimp/results/ex%s_fit.csv", ex), row.names = FALSE)
  print(tab, digits = 3)
  print(fit_tab)
  invisible(tab)
}

# ELGM 的後驗中位數（原尺度）；log_par 的參數名字去掉 log()
bayes_medians <- function(fb) {
  sm <- fb$summary
  med <- sm$q500
  nm <- sm$par
  is_log <- grepl("^log\\(", nm)
  med[is_log] <- exp(med[is_log])
  nm[is_log] <- sub("^log\\((.*)\\)$", "\\1", nm[is_log])
  stats::setNames(med, nm)
}
