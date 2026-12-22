# 所有節點一次求值 ---------------------------------------------------------------------
#
# ECM 的 E 步要在每個積分節點上算子宣告的對數概似。逐節點迴圈在 R 層很慢（高階 DINA 有
# 168 個節點），這裡把積分變數擴成多一維「節點」的陣列：式子裡的 v[a, b] 改寫成
# v[a, b, .q]，索引格點每一欄重複 Q 次，.q 是節點編號。一次 eval 得到「列 × 節點」的矩陣。
# 結果和逐節點迴圈完全相同（同一個式子，只是一次算完），不支援的情況回傳 NULL，
# 呼叫端退回逐節點迴圈。

# 積分變數的名字
node_vars <- function(setup) {
  if (isTRUE(setup$joint)) return(vapply(setup$parts, `[[`, "", "var"))
  setup$latent
}

# 每個積分變數在所有節點上的值：原本的形狀再加最後一維節點
node_stack <- function(setup, values) {
  Q <- nrow(setup$nodes)
  vars <- node_vars(setup)
  out <- stats::setNames(lapply(vars, \(v) {
    x <- values[[v]]
    d <- if (is.null(dim(x))) length(x) else dim(x)
    array(0, c(d, Q))
  }), vars)
  for (q in seq_len(Q)) {
    vq <- set_node(setup, values, q)
    for (v in vars) {
      n <- length(vq[[v]])
      out[[v]][(q - 1) * n + seq_len(n)] <- vq[[v]]
    }
  }
  out
}

# v[...] 改寫成 v[..., .q]。積分變數沒有加索引就出現時不支援，回傳 NULL
stack_expr <- function(e, vars) {
  bad <- FALSE
  walk <- function(e) {
    if (is.name(e)) {
      if (as.character(e) %in% vars) bad <<- TRUE
      return(e)
    }
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) %in% vars) {
      args <- as.list(e)[-(1:2)]
      if (any(vapply(args, \(a) identical(a, quote(expr = )), logical(1)))) {
        bad <<- TRUE
        return(e)
      }
      args <- lapply(args, walk)
      return(as.call(c(as.name("["), e[[2]], args, as.name(".q"))))
    }
    for (i in seq_along(e)[-1]) {
      if (!identical(e[[i]], quote(expr = ))) e[[i]] <- walk(e[[i]])
    }
    e
  }
  out <- walk(e)
  if (bad) NULL else out
}

# 宣告 k 的式子在所有節點上的值（n_rows × Q）。不支援時回傳 NULL
eval_decl_nodes <- function(cm, setup, k, expr, values, stacked) {
  d <- cm$ir$decls[[k]]
  Q <- nrow(setup$nodes)
  vars <- names(stacked)
  if (!any(all.vars(expr) %in% vars)) {
    out <- eval_decl(cm, k, expr, values)
    return(matrix(out, d$n_rows, Q))
  }
  e <- stack_expr(expr, vars)
  if (is.null(e)) return(NULL)
  key <- as.character(k)
  cache <- setup$stack_cache
  index <- if (!is.null(cache)) cache[[key]]
  if (is.null(index)) {
    index <- lapply(as.data.frame(d$grid), \(col) rep(col, times = Q))
    index$.q <- rep(seq_len(Q), each = d$n_rows)
    if (!is.null(cache)) cache[[key]] <- index
  }
  env <- eval_env(cm, values)
  for (v in vars) assign(v, stacked[[v]], envir = env)
  out <- eval(matrix_index(e, c(d$index_names, ".q")), index, env)
  if (length(out) == 1) out <- rep(out, d$n_rows * Q)
  if (length(out) != d$n_rows * Q) return(NULL)
  attributes(out) <- NULL
  storage.mode(out) <- "double"
  dim(out) <- c(d$n_rows, Q)
  out
}

# 宣告 k 的左邊在所有節點上的值（n_rows × Q）
decl_target_nodes <- function(cm, setup, k, values, stacked) {
  d <- cm$ir$decls[[k]]
  Q <- nrow(setup$nodes)
  e <- cm$elem_of_row[[k]]
  if (!d$target %in% names(stacked)) return(matrix(values[[d$target]][e], d$n_rows, Q))
  x <- matrix(stacked[[d$target]], length(values[[d$target]]), Q)
  x[e, , drop = FALSE]
}

# 宣告 k 在所有節點上的對數概似（n_rows × Q）。和 decl_loglik() 同樣的式子
decl_loglik_nodes <- function(cm, setup, k, values, stacked) {
  d <- cm$ir$decls[[k]]
  if (is_ordinal_dist(d$dist) && !d$truncated) return(ordinal_loglik_nodes(cm, setup, k, values, stacked))
  if (d$dist == "dcatlogit" && !d$truncated) return(cat_loglik_nodes(cm, setup, k, values, stacked))
  if (d$truncated || d$dist %in% c("dmnorm", "ddirch", mat_dists) || is_cat_dist(d$dist)) return(NULL)
  fam <- cm$families[[k]]
  ev <- \(e) eval_decl_nodes(cm, setup, k, e, values, stacked)
  x <- decl_target_nodes(cm, setup, k, values, stacked)
  if (fam$type == "logit") {
    eta <- ev(fam$eta)
    size <- ev(fam$size)
    if (is.null(eta) || is.null(size)) return(NULL)
    return(.logit_loglik_nodes(dbl(x), eta, dbl(size)))
  }
  if (fam$type == "probit") {
    eta <- ev(fam$eta)
    if (is.null(eta)) return(NULL)
    return(matrix(stats::pnorm(ifelse(x > 0.5, eta, -eta), log.p = TRUE), nrow(x)))
  }
  exprs <- jaba.ir::ir_dist_args(d)
  args <- lapply(exprs, ev)
  if (any(vapply(args, is.null, logical(1)))) return(NULL)
  out <- dist_entry(d$dist)$logd(as.vector(x), lapply(args, as.vector))
  matrix(out, nrow(x))
}

# 依群組（列的單位）加總一個「列 × 節點」矩陣，回傳 n × Q
sum_by_nodes <- function(M, group, n) {
  out <- matrix(0, n, ncol(M))
  s <- rowsum(M, group, reorder = FALSE)
  out[as.integer(rownames(s)), ] <- s
  out
}

# 常態區塊一個子宣告在所有節點上的期望貢獻（和 cm_normal() 的逐節點迴圈相同）。
# 仿射係數 c0、c1 各一次求值，目前值的 eta = c0 + c1 x，所以期望擴充變數不必另外求值
child_normal_part_nodes <- function(cm, setup, b, child, values, weights) {
  fam <- cm$families[[child$decl]]
  if (!fam$type %in% c("logit", "probit", "gauss")) return(NULL)
  rows <- !is.na(child$elem)
  st <- stacked_of(setup)
  v0 <- values
  v0[[b$var]][] <- 0
  v1 <- values
  v1[[b$var]][] <- 1
  if (b$var %in% names(st)) return(NULL)
  eta0 <- eval_decl_nodes(cm, setup, child$decl, fam$eta, v0, st)
  eta1 <- eval_decl_nodes(cm, setup, child$decl, fam$eta, v1, st)
  if (is.null(eta0) || is.null(eta1)) return(NULL)
  all_rows <- all(rows)
  c0 <- if (all_rows) eta0 else eta0[rows, , drop = FALSE]
  c1 <- (if (all_rows) eta1 else eta1[rows, , drop = FALSE]) - c0
  e <- child$elem[rows]
  eta <- if (fam$type == "logit") NULL else c0 + c1 * values[[b$var]][e]
  W <- weights[latent_elem(setup, child$decl)[rows], , drop = FALSE]
  f <- row_freq(setup, child$decl)
  if (!is.null(f)) W <- W * f[rows]
  y <- decl_target_nodes(cm, setup, child$decl, values, st)[rows, , drop = FALSE]
  if (fam$type == "logit") {
    size <- eval_decl_nodes(cm, setup, child$decl, fam$size, values, st)
    if (is.null(size)) return(NULL)
    p <- .pg_normal_nodes(c0, c1, values[[b$var]][e], dbl(W), dbl(y), dbl(size[rows, , drop = FALSE]))
    return(list(prec = sum_by(as.vector(p$prec), e, b$n_elem), num = sum_by(as.vector(p$num), e, b$n_elem)))
  } else if (fam$type == "probit") {
    z <- probit_latent_mean(y, eta)
    prec_row <- W * c1^2
    num_row <- W * c1 * (z - c0)
  } else {
    resp <- if (fam$log_response) log(y) else y
    sc <- eval_decl_nodes(cm, setup, child$decl, fam$scale, values, st)
    if (is.null(sc)) return(NULL)
    s2 <- sc[rows, , drop = FALSE]^2
    prec_row <- W * c1^2 / s2
    num_row <- W * c1 * (resp - c0) / s2
  }
  list(prec = sum_by(rowSums(prec_row), e, b$n_elem), num = sum_by(rowSums(num_row), e, b$n_elem))
}

dbl <- function(x) {
  if (is.double(x)) return(x)
  storage.mode(x) <- "double"
  x
}

# 節點堆疊（node_stack()）的延遲建立：第一次用到時建，存在這個 ECM 階段的 stack_cache
stacked_of <- function(setup) {
  cache <- setup$stack_cache
  if (is.null(cache)) return(NULL)
  if (!exists(".stacked", envir = cache, inherits = FALSE)) {
    assign(".stacked", tryCatch(node_stack(setup, setup$stack_init), error = function(e) NULL), envir = cache)
  }
  get(".stacked", envir = cache, inherits = FALSE)
}
