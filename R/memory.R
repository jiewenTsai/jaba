# ---- 記憶體保護：ECM 求積的大陣列配置之前先估計 ------------------------------------
#
# 求積的陣列大小是 單位 × 節點（× 維度）。乘積格點 Q = n^D 長得很快，大模式可能在做任何
# 有用的事之前就把記憶體用光。這裡在建格點之前粗估主要陣列的位元組數（一個 double 8 bytes）：
#   事後權重   單位 × Q
#   節點陣列   單位 × Q × D（node_values()、適應式格點、node_stack() 都是這個大小）
#   列 × 節點  最大的子宣告的 列 × Q（eval_decl_nodes()、對數概似）
# R 計算時還有暫存的複本，所以這是下限；門檻因此只取實體記憶體的一半。
# 選項 jaba.cond.memory_limit_gb 改門檻（GB），Inf 關掉檢查。

# 實體記憶體（GB）：macOS 用 sysctl hw.memsize，Linux 用 /proc/meminfo 的 MemTotal。
# 讀不到時 NA（不檢查）。結果存起來，只讀一次
mem_cache <- new.env(parent = emptyenv())

physical_memory_gb <- function() {
  if (exists("gb", envir = mem_cache, inherits = FALSE)) return(get("gb", envir = mem_cache))
  gb <- NA_real_
  sys <- Sys.info()[["sysname"]]
  if (identical(sys, "Darwin")) {
    x <- tryCatch(suppressWarnings(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE, stderr = FALSE)),
      error = function(e) character())
    gb <- suppressWarnings(as.numeric(x[1])) / 2^30
  } else if (file.exists("/proc/meminfo")) {
    x <- tryCatch(readLines("/proc/meminfo", warn = FALSE), error = function(e) character())
    kb <- suppressWarnings(as.numeric(gsub("[^0-9]", "", grep("^MemTotal:", x, value = TRUE)[1])))
    gb <- kb / 2^20
  }
  if (length(gb) != 1 || !is.finite(gb) || gb <= 0) gb <- NA_real_
  assign("gb", gb, envir = mem_cache)
  gb
}

# 門檻（GB）：選項優先，否則實體記憶體的一半；都沒有時 Inf
memory_limit_gb <- function(physical = physical_memory_gb()) {
  opt <- getOption("jaba.cond.memory_limit_gb")
  if (!is.null(opt)) {
    if (!is.numeric(opt) || length(opt) != 1 || is.na(opt) || opt <= 0) {
      stop("jaba.cond: options(jaba.cond.memory_limit_gb = ) must be one positive number (Inf turns the check off)",
        call. = FALSE)
    }
    return(as.numeric(opt))
  }
  if (is.na(physical)) Inf else 0.5 * physical
}

# 主要陣列的位元組數。n_units、Q、D 用 double，避免整數溢位
ecm_memory_estimate <- function(cm, n_units, Q, D, decls = integer()) {
  n_units <- as.numeric(n_units)
  Q <- as.numeric(Q)
  rows <- max(c(0, vapply(decls, \(k) as.numeric(cm$ir$decls[[k]]$n_rows), numeric(1))))
  c(weights = 8 * n_units * Q, node_array = 8 * n_units * Q * D, rows_by_nodes = 8 * rows * Q)
}

# 估計超過門檻就報錯。回傳估計的 GB（不可見）
ecm_memory_check <- function(cm, n_units, Q, D, decls = integer()) {
  est <- ecm_memory_estimate(cm, n_units, Q, D, decls)
  gb <- sum(est) / 2^30
  if (!is.finite(gb)) return(invisible(NA_real_))  # n_nodes 不是數字：交給原本的檢查報錯
  physical <- physical_memory_gb()
  limit <- memory_limit_gb(physical)
  if (gb <= limit) return(invisible(gb))
  rows <- est[["rows_by_nodes"]] / (8 * as.numeric(Q))
  what <- switch(names(which.max(est)),
    weights = sprintf("the unit-by-node weights, %s units x %s nodes", fmt_n(n_units), fmt_n(Q)),
    node_array = sprintf("the node array, %s units x %s nodes x %d dimensions", fmt_n(n_units), fmt_n(Q), D),
    rows_by_nodes = sprintf("the row-by-node log-likelihood, %s rows x %s nodes", fmt_n(rows), fmt_n(Q)))
  src <- if (!is.null(getOption("jaba.cond.memory_limit_gb"))) {
    "options(jaba.cond.memory_limit_gb)"
  } else {
    sprintf("half of the %s GB of physical memory", fmt_gb(physical))
  }
  stop(sprintf(paste0("jaba.cond: the ECM quadrature would allocate about %s GB (largest array: %s), ",
    "above the limit of %s GB (%s). Use fewer nodes (n_nodes), n_nodes = \"stroud7\" for a 3- to 6-dimensional ",
    "multi_normal() variable, or set options(jaba.cond.memory_limit_gb = ...) (Inf turns the check off)."),
    fmt_gb(gb), what, fmt_gb(limit), src), call. = FALSE)
}

fmt_gb <- function(x) format(signif(x, 3), big.mark = ",", scientific = FALSE)
fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
