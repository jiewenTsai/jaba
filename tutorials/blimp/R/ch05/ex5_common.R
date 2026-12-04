# 第 5 章共用：載入 jaba 與 Blimp 輔助函數，輸出對照表與擬合摘要
# 用法：每個 ex5_k.R 開頭 source("tutorials/blimp/R/ch05/ex5_common.R")（從 worktree 根目錄執行）

suppressPackageStartupMessages(devtools::load_all(".", quiet = TRUE))
source("tutorials/blimp/R/blimp_helpers.R")

res_dir <- "tutorials/blimp/results"
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

# ML 估計的共變異：外層 Hessian 的反矩陣（與 summary() 相同的 Hessian）
ml_cov <- function(fit) {
  h <- outer_hessian(fit$model$obj, fit$par)
  solve(h)
}

# 原尺度的值（jaba_values）在任意參數向量 p 下
values_at <- function(fit, p) {
  fit2 <- fit
  fit2$par <- p
  jaba_values(fit2)
}

# 衍生量（間接效果等）的點估計與 delta 法 SE。f 接受 jaba_values() 的串列，回傳具名向量
derived_delta <- function(fit, f, cov = NULL) {
  est <- f(jaba_values(fit))
  if (is.null(cov)) cov <- tryCatch(ml_cov(fit), error = function(e) NULL)
  if (is.null(cov)) return(data.frame(parameter = names(est), est = unname(est), se = NA_real_))
  jac <- numDeriv::jacobian(\(p) f(values_at(fit, p)), as.numeric(fit$par))
  se <- sqrt(diag(jac %*% cov %*% t(jac)))
  invisible(fit$model$obj$fn(fit$par))
  data.frame(parameter = names(est), est = unname(est), se = se)
}

# 具名向量：把 jaba_values() 攤平成 "b[2]" 這種名稱
flat_values <- function(vals) {
  out <- lapply(names(vals), \(v) {
    x <- vals[[v]]
    if (length(x) == 1) return(stats::setNames(as.numeric(x), v))
    if (is.null(dim(x))) return(stats::setNames(as.numeric(x), sprintf("%s[%d]", v, seq_along(x))))
    idx <- arrayInd(seq_along(x), dim(x))
    stats::setNames(as.numeric(x), sprintf("%s[%s]", v, apply(idx, 1, paste, collapse = ", ")))
  })
  unlist(out)
}

# 對照表輸出；tab 至少有 parameter、jaba、blimp、blimp_sd
write_compare <- function(tab, ex) {
  if (!"diff_sd" %in% names(tab)) tab$diff_sd <- (tab$jaba - tab$blimp) / tab$blimp_sd
  if (!"note" %in% names(tab)) tab$note <- ""
  tab$note[is.na(tab$note)] <- ""
  path <- file.path(res_dir, sprintf("ex%s.csv", gsub(".", "_", ex, fixed = TRUE)))
  utils::write.csv(tab, path, row.names = FALSE)
  print(tab, digits = 4)
  invisible(tab)
}

# 一列擬合摘要
write_fit <- function(fit, ex, n_obs, n_missing, method = "ml", sec = NULL, extra = list()) {
  row <- data.frame(method = method, neg_loglik = fit$nll, seconds = if (is.null(sec)) fit$sec_fit else sec,
    convergence = fit$convergence, max_grad = fit$max_grad, n_obs = n_obs, n_missing = n_missing)
  for (nm in names(extra)) row[[nm]] <- extra[[nm]]
  path <- file.path(res_dir, sprintf("ex%s_fit.csv", gsub(".", "_", ex, fixed = TRUE)))
  utils::write.csv(row, path, row.names = FALSE)
  print(row)
  invisible(row)
}

# 多個擬合（同一例子的幾個腳本）：每個一列
fit_row <- function(fit, label, n_obs, n_missing, sec = NULL, method = "ml") {
  data.frame(model = label, method = method, neg_loglik = fit$nll,
    seconds = if (is.null(sec)) fit$sec_fit else sec, convergence = fit$convergence, max_grad = fit$max_grad,
    n_obs = n_obs, n_missing = n_missing)
}
write_fit_rows <- function(rows, ex) {
  row <- do.call(rbind, rows)
  path <- file.path(res_dir, sprintf("ex%s_fit.csv", gsub(".", "_", ex, fixed = TRUE)))
  utils::write.csv(row, path, row.names = FALSE)
  print(row)
  invisible(row)
}

# Blimp 某一列：block 與 parameter（可只給 parameter）。找不到時回 NA
blimp_row <- function(blimp, parameter, block = NULL, section = NULL, part = NULL) {
  sel <- blimp$parameter == parameter
  if (!is.null(block)) sel <- sel & blimp$block %in% block
  if (!is.null(section)) sel <- sel & blimp$section %in% section
  if (!is.null(part)) sel <- sel & blimp$part %in% part
  r <- blimp[which(sel), ]
  if (nrow(r) == 0) return(c(estimate = NA_real_, sd = NA_real_))
  c(estimate = r$estimate[1], sd = r$sd[1])
}

# 由一個「jaba 名稱 → Blimp 列（block、parameter、section）」的清單建表
build_compare <- function(jaba_est, blimp, spec, jaba_se = NULL) {
  rows <- lapply(names(spec), \(nm) {
    s <- spec[[nm]]
    b <- blimp_row(blimp, s$parameter, s$block, s$section, s$part)
    data.frame(parameter = nm, jaba = unname(jaba_est[nm]),
      jaba_se = if (is.null(jaba_se)) NA_real_ else unname(jaba_se[nm]),
      blimp = unname(b["estimate"]), blimp_sd = unname(b["sd"]))
  })
  do.call(rbind, rows)
}

# 簡寫：Blimp 列的規格
bp <- function(block, parameter, section = NULL, part = NULL) {
  list(block = block, parameter = parameter, section = section, part = part)
}

# ML 標準誤（原尺度），用 flat 名稱
ml_se_orig <- function(fit) {
  s <- summary(fit)
  stats::setNames(s$se_orig, s$par_orig)
}

# ML 估計與 SE（原尺度）：全部參數加上衍生量 f(values)（delta 法）
ml_table <- function(fit, f = NULL) {
  v <- flat_values(jaba_values(fit))
  se <- ml_se_orig(fit)
  se_v <- stats::setNames(rep(NA_real_, length(v)), names(v))
  common <- intersect(names(v), names(se))
  se_v[common] <- se[common]
  if (is.null(f)) return(list(est = v, se = se_v))
  dd <- derived_delta(fit, f)
  list(est = c(v, stats::setNames(dd$est, dd$parameter)), se = c(se_v, stats::setNames(dd$se, dd$parameter)))
}

# 標準的對照流程：ML 表 + Blimp 規格 (+ 貝氏中位數) → 寫檔
compare_and_write <- function(ex, ml, blimp, spec, bayes = NULL, note = NULL, write = TRUE, model = NULL) {
  tab <- build_compare(ml$est, blimp, spec, ml$se)
  tab$diff_sd <- (tab$jaba - tab$blimp) / tab$blimp_sd
  if (!is.null(bayes)) {
    tab$jaba_bayes <- unname(bayes[tab$parameter])
    tab$diff_sd_bayes <- (tab$jaba_bayes - tab$blimp) / tab$blimp_sd
  }
  tab$note <- ""
  if (!is.null(note)) tab$note[match(names(note), tab$parameter)] <- note
  if (!is.null(model)) tab <- cbind(model = model, tab)
  if (write) write_compare(tab, ex) else tab
}

# 抽樣矩陣（jaba_draws）的一欄，原尺度：log_par 的欄名是 log(v)
draw_col <- function(dr, nm) {
  if (nm %in% colnames(dr)) return(dr[, nm])
  lg <- sprintf("log(%s)", nm)
  if (lg %in% colnames(dr)) return(exp(dr[, lg]))
  stop("draw_col: no column ", nm, " in ", paste(colnames(dr), collapse = ", "))
}

# 貝氏擬合的後驗中位數（原尺度），由抽樣計算；fns 是額外的衍生量（函數接受 draw_col 的取值器）
bayes_medians <- function(bfit, names, fns = list()) {
  dr <- jaba_draws(bfit)
  g <- function(nm) draw_col(dr, nm)
  out <- vapply(names, \(nm) stats::median(g(nm)), numeric(1))
  for (nm in names(fns)) out[nm] <- stats::median(fns[[nm]](g))
  out
}

# 計時
tic <- function() proc.time()[["elapsed"]]
