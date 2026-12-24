# 宣告的式子編譯成 C++ 執行的程式（src/expr.cpp）-----------------------------------------
#
# 向量化求值的時間大多花在取元素（theta[person]、d[item, 1:3]）與配置暫存向量。
# 索引只由資料決定，所以編譯時算一次，之後 C++ 直接照編號取值、逐段計算。
# 只讀資料的式子算一次就留著。其他的（宣告, 式子）第一次用到時做三件事，結果存在 cm$prog：
#   1. 抽幾列，和逐列求值（一定對，但慢）比對向量化求值。不一致就永遠逐列求值，
#      避免 R 的循環規則或整體加總靜默算錯。
#   2. 編譯。有不認得的函數、經過類別變數的索引時不編譯，走 R 的向量化求值。
#   3. 編譯的結果和 R 的比對，一致才用。

expr_ops <- c("+" = 3L, "-" = 4L, "*" = 5L, "/" = 6L, "^" = 7L, pow = 7L)
expr_funs <- c(exp = 9L, log = 10L, sqrt = 11L, ilogit = 12L, expit = 12L, phi = 13L, iprobit = 13L, abs = 14L,
  log1p = 15L, expm1 = 16L)

# 回傳宣告 k 的式子在所有列上的值：長度 n 的向量或 n × L 的矩陣。
# r_eval() 是 R 的向量化求值；值的形狀由呼叫端整理
eval_rows <- function(cm, k, expr, values, r_eval) {
  if (is.null(cm$prog)) return(r_eval(values))
  hit <- row_entry(cm, k, expr, r_eval)
  switch(hit$kind,
    const = hit$x,
    vm = .expr_eval(hit$prog, values, cm$ir$decls[[k]]$n_rows),
    r = vector_eval(cm, k, expr, hit$call)(values),
    rows = eval_rows_vec(cm, k, expr, values))
}

# 整欄的 R 求值。call 是改寫過的式子：改寫只看式子，存在 cm$prog 的不必每次重做
vector_eval <- function(cm, k, expr, call = matrix_index(expr, d$index_names)) {
  d <- cm$ir$decls[[k]]
  \(values) eval(call, cm$grid_cols[[k]] %||% as.list(as.data.frame(d$grid)), eval_env(cm, values))
}

row_entry <- function(cm, k, expr, r_eval) {
  key <- as.character(k)
  # 索引表也要相同：換了列的模型（反應組型合併、CML 的每題一列）不能用原模型的程式
  grid <- cm$grid_cols[[k]]
  for (p in cm$prog[[key]]) if (identical(p$expr, expr) && identical(p$grid, grid)) return(p)
  hit <- c(list(expr = expr, grid = grid, call = matrix_index(expr, cm$ir$decls[[k]]$index_names)), keep_seed(expr_entry(cm, k, expr, r_eval)))
  cm$prog[[key]] <- c(cm$prog[[key]], list(hit))
  hit
}

# 融合迴圈的一個引數：編譯過的給程式，其他先求值。vector = TRUE 時每列是一段向量（切點）
row_arg <- function(cm, k, expr, values, vector = FALSE) {
  n <- cm$ir$decls[[k]]$n_rows
  if (is.null(expr)) return(list(x = 1, rows = 1L, cols = 1L))
  # 每列共用一個數（bernoulli 的 size = 1）：C++ 自己重複，不必展開成 n 個
  if (is.numeric(expr) && length(expr) == 1L) return(list(x = dbl(expr), rows = 1L, cols = 1L))
  if (!is.null(cm$prog)) {
    hit <- row_entry(cm, k, expr, vector_eval(cm, k, expr))
    if (hit$kind == "vm") return(list(prog = hit$prog))
  }
  x <- if (vector) eval_decl_mat(cm, k, expr, values) else eval_decl(cm, k, expr, values)
  list(x = dbl(as.vector(x)), rows = n, cols = if (vector) ncol(x) else 1L)
}

# 宣告 k 的對數機率依 group 加總：等於 sum_by(decl_loglik(cm, k, values), group, n)，
# 常見的概似在 C++ 裡一次做完
loglik_by <- function(cm, k, values, group, n) {
  d <- cm$ir$decls[[k]]
  fam <- cm$families[[k]]
  if (d$truncated || is.null(cm$prog) || length(group) != d$n_rows) return(sum_by(decl_loglik(cm, k, values), group, n))
  kind <- switch(fam$type, logit = 0L, probit = 1L, gauss = 2L,
    if (is_ordinal_dist(d$dist)) 3L else if (d$dist == "dcatlogit") 4L else -1L)
  if (kind < 0) return(sum_by(decl_loglik(cm, k, values), group, n))
  arg <- \(e, vector = FALSE) row_arg(cm, k, e, values, vector)
  otype <- 0L
  args <- if (kind == 0) {
    list(arg(fam$eta), arg(fam$size))
  } else if (kind == 1) {
    list(arg(fam$eta))
  } else if (kind == 2) {
    # 對數常態多一個 -log(y)，走原本的路
    if (fam$log_response) return(sum_by(decl_loglik(cm, k, values), group, n))
    list(arg(fam$eta), arg(fam$scale))
  } else {
    a <- jaba.ir::ir_dist_args(d)
    if (kind == 4) {
      list(arg(a$z, TRUE))
    } else {
      otype <- ordinal_type(d$dist)
      list(arg(a$eta), arg(a$cut, TRUE), if (is.null(a$disc)) arg(NULL) else arg(a$disc, TRUE))
    }
  }
  .loglik_by(kind, otype, args, values, dbl(decl_target(cm, k, values)), as.integer(group), as.integer(n))
}

expr_entry <- function(cm, k, expr, r_eval) {
  d <- cm$ir$decls[[k]]
  n <- d$n_rows
  used <- all.vars(expr)
  const <- !any(used %in% changing_vars(cm))
  # 沒有迴圈變數：整個式子只有一個值（或每列共用的一段），沒有逐列配對的問題
  if (!any(used %in% d$index_names)) {
    return(if (const) list(kind = "const", x = r_eval(cm$values)) else list(kind = "r"))
  }
  # 起始值常是 0，看不出錯：在擾動後的值上比對
  values <- jitter_values(cm, cm$values)
  out <- tryCatch(r_eval(values), error = function(e) NULL)
  rows <- unique(round(seq(1, n, length.out = min(n, 5))))
  by_row <- tryCatch(eval_rows_vec(cm, k, expr, values, rows), error = function(e) NULL)
  if (is.null(out)) return(list(kind = if (is.null(by_row)) "r" else "rows"))
  M <- if (is.matrix(out) && nrow(out) == n) out else if (length(out) == n) matrix(out, n) else if (length(out) == 1) matrix(out, n, 1)
  if (!is.null(by_row) && (is.null(M) || !same_values(M[rows, , drop = FALSE], by_row))) return(list(kind = "rows"))
  if (is.null(M)) return(list(kind = "r"))
  if (const) return(list(kind = "const", x = out))
  prog <- tryCatch(expr_compile(cm, k, expr, values), error = function(e) NULL)
  if (is.null(prog)) return(list(kind = "r"))
  ok <- all(vapply(list(values, jitter_values(cm, cm$values)), \(v) {
    a <- .expr_eval(prog, v, n)
    b <- r_eval(v)
    same_values(a, if (length(b) == 1) rep(b, n) else b)
  }, logical(1)))
  if (ok) list(kind = "vm", prog = prog) else list(kind = "r")
}

# 會變的是估計的變數與宣告左邊的變數（反應資料在 Geweke 檢查裡會重抽）。其餘是資料，只算一次
changing_vars <- function(cm) c(cm$est_vars, vapply(cm$ir$decls, `[[`, character(1), "target"))

same_values <- function(a, b, tol = 1e-10) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  if (length(a) != length(b)) return(FALSE)
  fin <- is.finite(a) & is.finite(b)
  all(fin | (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)) &&
    all(abs(a[fin] - b[fin]) <= tol * (1 + abs(b[fin])))
}

# 編譯：不支援時用 stop() 跳出，呼叫端改走 R
expr_compile <- function(cm, k, expr, values) {
  d <- cm$ir$decls[[k]]
  expr_program(matrix_index(expr, d$index_names), intersect(names(values), changing_vars(cm)), values, cm$grid_cols[[k]], eval_env(cm, values), d$n_rows)
}

expr_program <- function(e, vars, values, index, env, n) {
  op <- arg <- integer()
  leaf <- cons <- sub <- list()
  L <- 1L
  depth <- now <- 0L
  emit <- function(o, a = 0L, change = 0L) {
    op <<- c(op, o)
    arg <<- c(arg, a)
    now <<- now + change
    depth <<- max(depth, now)
  }
  # 值的形狀：1 或 n 列，1 或 L 欄
  shape <- function(x) {
    dims <- if (is.matrix(x)) dim(x) else c(length(x), 1L)
    if (!dims[1] %in% c(1L, n) || (is.matrix(x) && dims[1] != n)) stop("shape")
    if (dims[2] > 1L) {
      if (L > 1L && L != dims[2]) stop("shape")
      L <<- dims[2]
    }
    as.integer(dims)
  }
  reads <- function(e) any(all.vars(e) %in% vars)
  # 只讀一個變數的取值式：變數換成元素編號再求值，得到每列讀的編號
  is_leaf <- function(e) {
    if (is.name(e)) return(TRUE)
    fn <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
    if (fn %in% c("[", ".jc_slice")) return(is.name(e[[2]]) && !any(vapply(as.list(e)[-(1:2)], reads, logical(1))))
    fn == ".jc_rows" && is_leaf(e[[2]])
  }
  walk <- function(e) {
    if (!reads(e)) {
      x <- eval(e, index, env)
      if (!is.numeric(x) && !is.logical(x)) stop("type")
      s <- shape(x)
      cons <<- c(cons, list(list(x = as.numeric(x), rows = s[1], cols = s[2])))
      return(emit(1L, length(cons) - 1L, 1L))
    }
    if (is_leaf(e)) {
      v <- intersect(all.vars(e), vars)
      if (length(v) != 1) stop("leaf")
      x <- values[[v]]
      id <- seq_along(x)
      dim(id) <- dim(x)
      where <- list2env(stats::setNames(list(id), v), parent = env)
      i <- eval(e, index, where)
      if (anyNA(i)) stop("index")
      s <- shape(i)
      leaf <<- c(leaf, list(list(var = v, idx = as.integer(i) - 1L, size = length(x), rows = s[1], cols = s[2])))
      return(emit(0L, length(leaf) - 1L, 1L))
    }
    fn <- if (is.name(e[[1]])) as.character(e[[1]]) else stop("call")
    if (fn == "(") return(walk(e[[2]]))
    if (fn == ".jc_rowreduce") {
      f <- as.character(e[[2]])
      if (!f %in% c("sum", "prod")) stop("reduce")
      inner <- expr_program(e[[3]], vars, values, index, env, n)
      if (inner$L < 2L) stop("reduce")
      sub <<- c(sub, list(list(prog = inner, prod = as.integer(f == "prod"))))
      return(emit(2L, length(sub) - 1L, 1L))
    }
    if (length(e) == 2 && fn == "-") {
      walk(e[[2]])
      return(emit(8L))
    }
    if (length(e) == 3 && fn %in% names(expr_ops)) {
      walk(e[[2]])
      walk(e[[3]])
      return(emit(expr_ops[[fn]], 0L, -1L))
    }
    if (length(e) == 2 && fn %in% names(expr_funs) && is.null(names(e))) {
      walk(e[[2]])
      return(emit(expr_funs[[fn]]))
    }
    stop("function")
  }
  walk(e)
  list(op = op, arg = arg, leaf = leaf, cons = cons, sub = sub, L = as.integer(L), depth = as.integer(depth))
}

# 梯度可以和概似一起算的類別宣告：部分給分（PCM、GPCM、TPPCM）、名目 logit、累積 logit 與 probit（GRM）
has_score <- function(cm, k) {
  d <- cm$ir$decls[[k]]
  !d$truncated && (d$dist == "dcatlogit" || is_ordinal_dist(d$dist))
}

# C++ 核心的代碼：3 部分給分，4 名目 logit，5 累積 logit，6 累積 probit
score_kind <- function(dist) if (dist == "dcatlogit") 4L else c(3L, 5L, 6L)[ordinal_type(dist) + 1L]

# 宣告 k 的對數概似與各方向的導數，依 group 加總（n × (1 + 方向數)）。moved 是每個方向移動 h 之後的值，
# 沒讀到移動變數的引數不重算
score_by <- function(cm, k, values, moved, h, group, n) {
  d <- cm$ir$decls[[k]]
  if (length(group) != d$n_rows) return(NULL)
  a <- jaba.ir::ir_dist_args(d)
  exprs <- if (d$dist == "dcatlogit") list(a$z) else list(a$eta, a$cut, a$disc)
  vector <- if (d$dist == "dcatlogit") TRUE else c(FALSE, TRUE, TRUE)
  if (d$dist != "dcatlogit" && length(exprs) < 3) exprs[3] <- list(NULL)
  arg <- function(i, v) row_arg(cm, k, exprs[[i]], v, vector[i] && !is.null(exprs[[i]]))
  base <- lapply(seq_along(exprs), \(i) arg(i, values))
  reads <- lapply(exprs, all.vars)
  moved_args <- lapply(moved, \(v) {
    changed <- names(v)[!mapply(identical, v, values[names(v)])]
    lapply(seq_along(exprs), \(i) if (any(reads[[i]] %in% changed)) arg(i, v))
  })
  .score_by(score_kind(d$dist), base, values, moved_args, moved, h, dbl(decl_target(cm, k, values)),
    as.integer(group), as.integer(n))
}
