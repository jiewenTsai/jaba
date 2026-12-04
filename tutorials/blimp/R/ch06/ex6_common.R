# 第 6 章共用的小工具（只給 ch06 的腳本用；不改 blimp_helpers.R）
suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
source("tutorials/blimp/R/blimp_helpers.R")

# read_blimp() 遇到檔頭有 UTF-8 BOM 的資料（6.19、6.21）會多讀出一欄：這裡先去掉 BOM 再讀
read_blimp6 <- function(ex, k = 1) {
  out <- tryCatch(read_blimp(ex, k), error = function(e) NULL)
  if (!is.null(out)) return(out)
  script <- blimp_script(ex, k)
  file <- script_field(script, "DATA")
  vars <- strsplit(script_field(script, "VARIABLES"), " ")[[1]]
  vars <- unlist(lapply(vars, expand_colon))
  miss <- as.numeric(script_field(script, "MISSING"))
  lines <- readLines(file.path(blimp_folder(ex), file), warn = FALSE, encoding = "UTF-8")
  lines[1] <- sub("^﻿", "", lines[1])
  dat <- utils::read.table(text = lines, header = FALSE)
  names(dat) <- vars[seq_len(ncol(dat))]
  if (!is.na(miss)) dat[dat == miss] <- NA
  dat
}

# 叢集編號 → 1, 2, ..., J（依出現順序）
cluster_index <- function(id) {
  as.integer(factor(id, levels = unique(id)))
}

# 叢集層變數：每個叢集取第一個非 NA 的值（第 2 層變數在每一列重複）
cluster_value <- function(x, cl) {
  vapply(split(x, cl), \(v) {
    v <- v[!is.na(v)]
    if (length(v) == 0) NA_real_ else v[1]
  }, numeric(1))
}

# 估計 + 計時；回傳 fit 與牆鐘秒數
timed_ml <- function(code, dat, ...) {
  t0 <- proc.time()[["elapsed"]]
  fit <- jaba_ml(code, dat, ...)
  fit$sec_total <- proc.time()[["elapsed"]] - t0
  fit
}

# jaba_values() 的結果攤平成命名向量：b[1]、tau 等
flat_values <- function(fit) {
  v <- jaba_values(fit)
  out <- list()
  for (nm in names(v)) {
    x <- v[[nm]]
    if (length(x) == 1) {
      out[[nm]] <- as.numeric(x)
    } else if (is.null(dim(x))) {
      for (k in seq_along(x)) out[[sprintf("%s[%d]", nm, k)]] <- as.numeric(x[k])
    } else {
      idx <- arrayInd(seq_along(x), dim(x))
      for (k in seq_along(x)) out[[sprintf("%s[%s]", nm, paste(idx[k, ], collapse = ", "))]] <- as.numeric(x[k])
    }
  }
  unlist(out)
}

# 寫兩個結果檔：exN_M.csv（對照表）與 exN_M_fit.csv（一列）
write_results <- function(tag, cmp, fit, n_obs, n_missing, method = "ML", note_fit = "") {
  dir <- "tutorials/blimp/results"
  cmp$jaba <- round(cmp$jaba, 4)
  cmp$diff_sd <- round(cmp$diff_sd, 3)
  utils::write.csv(cmp, file.path(dir, paste0(tag, ".csv")), row.names = FALSE)
  fit_row <- data.frame(method = method, neg_loglik = round(fit$nll, 4),
    seconds = round(if (is.null(fit$sec_total)) fit$sec_fit else fit$sec_total, 2),
    convergence = fit$convergence, max_grad = signif(fit$max_grad, 3), n_obs = n_obs, n_missing = n_missing,
    layers = layer_text(fit$model), note = note_fit)
  utils::write.csv(fit_row, file.path(dir, paste0(tag, "_fit.csv")), row.names = FALSE)
  print(cmp)
  print(fit_row)
  invisible(cmp)
}

# 每層有哪些未知數（寫進 fit 檔，qmd 要說明用了求積或 Laplace）
layer_text <- function(model) {
  ly <- model$layers
  parts <- c(
    if (length(ly$sr) > 0) paste0("quadrature: ", paste(ly$sr, collapse = " ")),
    if (length(ly$random) > 0) paste0("Laplace: ", paste(ly$random, collapse = " ")),
    if (length(ly$marginalize) > 0) paste0("exact sum: ", paste(ly$marginalize, collapse = " ")))
  if (length(parts) == 0) "none" else paste(parts, collapse = "; ")
}

# 變異數比較用：把 SD 參數平方後放進估計向量
add_squares <- function(est, sds, names_out = paste0(sds, "^2")) {
  est[names_out] <- est[sds]^2
  est
}
