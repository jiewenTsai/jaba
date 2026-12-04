# jaba 前端（不經 nimble）：BUGS 語法樹 → 宣告層的中介表示（IR）
#
# 一個宣告（一行 ~ 或 <-，連同外層的 for 迴圈）是 IR 的一筆，不展開成逐節點的圖。
# 每筆記下迴圈格點（每列一組迴圈變數的值）和每個 v[...] 參考在格點上的索引欄，
# 之後產生程式碼時，v[i, j] 換成 v[線性位置向量]，整個宣告一次向量化算完。
#
# 目前處理：巢狀迴圈（內層範圍可依賴外層變數）、多重與巢狀索引（a[item[k]]）、
# 左邊的連結函數、dist_spec.R 的參數化。
# 還沒處理（明確報錯）：索引裡的範圍（x[1:3]）、多變量分配、T() 截斷、dinterval。
# 階段計畫見 research/frontend 分支的 design/frontend/README.md。

# base R 4.4 才有 %||%；DESCRIPTION 要求 R >= 4.1
`%||%` <- function(x, y) if (is.null(x)) y else x

# 左邊的連結函數 → 反函數（vec_fun 的名稱）
ir_link_inverse <- c(logit = "ilogit", log = "exp", probit = "iprobit", cloglog = "icloglog")

#' BUGS code to the declaration-level IR
#'
#' @param code A `nimbleCode()` / `quote()` object (a `{` call).
#' @param data Named list of data and constants (both are read the same way).
#' @return list(decls, vars, order, gid0, def, edges). See ir_row_graph().
#' @noRd
bugs_ir <- function(code, data) {
  if (is.call(code) && identical(code[[1]], as.name("model"))) code <- code[[2]]
  env <- list2env(data, parent = baseenv())
  flat <- ir_flatten(code)
  decls <- lapply(seq_along(flat), \(k) ir_read_decl(flat[[k]], k, env))
  vars <- ir_var_table(decls, data)
  decls <- lapply(decls, \(d) {
    d$kind <- if (d$op == "<-") "det" else if (vars[[d$target]]$data) "lik" else "prior"
    d
  })
  graph <- ir_row_graph(decls, vars)
  c(list(decls = decls, vars = vars, order = ir_decl_order(decls)), graph)
}

# 列層級的圖：每個宣告的第 r 列是一個「列」，全域編號 gid = gid0[k] + r。
# 不經 nimble 的逐節點展開，全部用索引欄向量化算：
# - def[[v]]：變數 v 每個元素（行優先線性位置）由哪一列定義，資料或沒定義的元素是 NA
# - edges：列 → 列的邊（from 的值被 to 用到），去掉重複；只連宣告的列，資料與常數不是列
ir_row_graph <- function(decls, vars) {
  n_rows <- vapply(decls, `[[`, integer(1), "n_rows")
  gid0 <- c(0L, cumsum(n_rows))[seq_along(decls)]
  def <- list()
  for (k in seq_along(decls)) {
    d <- decls[[k]]
    v <- d$target
    n_elem <- prod(vars[[v]]$dims)
    if (is.null(def[[v]])) def[[v]] <- rep(NA_integer_, n_elem)
    lin <- ir_linear_index(d$refs[[1]]$cols, vars[[v]]$dims) %||% rep(1L, d$n_rows)
    if (anyDuplicated(lin) || any(!is.na(def[[v]][lin]))) {
      stop(sprintf("jaba: some elements of `%s` are defined more than once", v), call. = FALSE)
    }
    def[[v]][lin] <- gid0[k] + seq_len(d$n_rows)
  }
  edge_list <- lapply(seq_along(decls), \(k) {
    d <- decls[[k]]
    to <- gid0[k] + seq_len(d$n_rows)
    # 有索引的參考（第 1 個是左邊，跳過）
    from_idx <- lapply(d$refs[-1], \(r) {
      if (is.null(def[[r$var]])) return(NULL)
      lin <- ir_linear_index(r$cols, vars[[r$var]]$dims)
      cbind(def[[r$var]][lin], to)
    })
    # 沒有索引的名稱是純量（BUGS 的向量一定要寫索引）
    from_bare <- lapply(intersect(ir_bare_names(d$args), names(def)), \(v) cbind(def[[v]][1], to))
    do.call(rbind, c(from_idx, from_bare))
  })
  edges <- do.call(rbind, edge_list)
  if (is.null(edges)) edges <- matrix(integer(0), 0, 2)
  edges <- unique(edges[!is.na(edges[, 1]), , drop = FALSE])
  list(gid0 = gid0, def = def, edges = data.frame(from = edges[, 1], to = edges[, 2]))
}

# 運算式裡不在 [ ] 前面的變數名稱（函數名稱不算）
ir_bare_names <- function(e) {
  if (is.list(e)) return(unique(unlist(lapply(e, ir_bare_names))))
  if (is.name(e)) return(as.character(e))
  if (!is.call(e)) return(character())
  parts <- if (identical(e[[1]], as.name("["))) as.list(e)[-(1:2)] else as.list(e)[-1]
  unique(unlist(lapply(parts, ir_bare_names)))
}

# { } 與 for 攤平：每個敘述帶著外層迴圈的 (變數, 範圍式) 清單
ir_flatten <- function(code, loops = list()) {
  if (is.call(code) && identical(code[[1]], as.name("{"))) {
    return(unlist(lapply(as.list(code)[-1], ir_flatten, loops = loops), recursive = FALSE))
  }
  if (is.call(code) && identical(code[[1]], as.name("for"))) {
    loop <- list(var = as.character(code[[2]]), range = code[[3]])
    return(ir_flatten(code[[4]], c(loops, list(loop))))
  }
  list(list(stmt = code, loops = loops))
}

# 迴圈格點：每一列是一組迴圈變數的值；內層範圍依賴外層變數時逐列求值
ir_loop_grid <- function(loops, env) {
  grid <- data.frame(.row = 1L)
  for (lp in loops) {
    uses_outer <- any(all.vars(lp$range) %in% names(grid))
    if (!uses_outer) {
      vals <- eval(lp$range, env)
      grid <- grid[rep(seq_len(nrow(grid)), each = length(vals)), , drop = FALSE]
      grid[[lp$var]] <- rep(vals, times = nrow(grid) / length(vals))
    } else {
      pieces <- lapply(seq_len(nrow(grid)), \(r) {
        vals <- eval(lp$range, as.list(grid[r, , drop = FALSE]), env)
        piece <- grid[rep(r, length(vals)), , drop = FALSE]
        piece[[lp$var]] <- vals
        piece
      })
      grid <- do.call(rbind, pieces)
    }
  }
  rownames(grid) <- NULL
  grid[setdiff(names(grid), ".row")]
}

# 運算式裡所有 v[...] 參考（含索引裡的巢狀參考，例如 a[item[k]] 的 item[k]）
ir_index_refs <- function(e) {
  if (!is.call(e)) return(list())
  if (identical(e[[1]], as.name("["))) {
    idx <- as.list(e)[-(1:2)]
    has_range <- vapply(idx, \(ix) is.call(ix) && identical(ix[[1]], as.name(":")), logical(1))
    if (any(has_range)) {
      stop(sprintf("jaba: ranges inside an index (%s) are not handled by the jaba front end yet", deparse1(e)),
        call. = FALSE)
    }
    inner <- unlist(lapply(idx, ir_index_refs), recursive = FALSE)
    return(c(list(list(var = as.character(e[[2]]), idx = idx, expr = e)), inner))
  }
  unlist(lapply(as.list(e)[-1], ir_index_refs), recursive = FALSE)
}

ir_read_decl <- function(item, k, env) {
  st <- item$stmt
  op <- if (is.call(st)) as.character(st[[1]]) else ""
  if (!op %in% c("~", "<-")) stop(sprintf("jaba: not a BUGS declaration: %s", deparse1(st)), call. = FALSE)
  lhs <- st[[2]]
  rhs <- st[[3]]
  link <- NA_character_
  if (op == "<-" && is.call(lhs) && as.character(lhs[[1]]) %in% names(ir_link_inverse)) {
    link <- as.character(lhs[[1]])
    lhs <- lhs[[2]]
  }
  if (op == "~" && is.call(rhs) && as.character(rhs[[1]]) %in% c("T", "I", "dinterval")) {
    stop(sprintf("jaba: %s() is not handled by the jaba front end yet", as.character(rhs[[1]])), call. = FALSE)
  }
  target <- if (is.call(lhs)) as.character(lhs[[2]]) else as.character(lhs)
  target_idx <- if (is.call(lhs)) as.list(lhs)[-(1:2)] else list()
  dist <- if (op == "~") standardize_dist(rhs) else NULL
  rhs_exprs <- if (op == "~") dist$args else list(value = rhs)
  loop_vars <- vapply(item$loops, `[[`, character(1), "var")
  grid <- ir_loop_grid(item$loops, env)
  n_rows <- max(1L, nrow(grid))
  # 每個參考的索引欄：在迴圈格點上向量化求值一次
  refs <- c(list(list(var = target, idx = target_idx, expr = lhs)),
    unlist(lapply(rhs_exprs, ir_index_refs), recursive = FALSE))
  refs <- lapply(refs, \(r) {
    r$cols <- lapply(r$idx, \(ix) {
      v <- eval(ix, as.list(grid), env)
      as.integer(rep_len(v, n_rows))
    })
    r
  })
  # 自我遞迴（x[t] ~ dnorm(x[t - 1], 1)）可以：同一宣告內的列之間有邊（見 ir_row_graph()）
  uses <- setdiff(unique(unlist(lapply(rhs_exprs, all.vars))), loop_vars)
  list(id = k, op = op, target = target, link = link, dist = dist$dist, args = rhs_exprs,
    loop_vars = loop_vars, n_rows = n_rows, grid = grid, refs = refs, uses = uses, text = deparse1(st))
}

# 變數表：資料（data 裡有）或未知數；未知數的維度取左邊各軸索引的最大值
ir_var_table <- function(decls, data) {
  lhs_vars <- unique(vapply(decls, `[[`, character(1), "target"))
  all_vars <- unique(c(lhs_vars, unlist(lapply(decls, `[[`, "uses"))))
  rows <- lapply(all_vars, \(v) {
    is_data <- v %in% names(data)
    dims <- if (is_data) {
      d <- dim(data[[v]])
      if (is.null(d)) length(data[[v]]) else d
    } else {
      if (!v %in% lhs_vars) stop(sprintf("jaba: `%s` is neither data nor defined in the code", v), call. = FALSE)
      lhs_refs <- lapply(Filter(\(d) d$target == v, decls), \(d) d$refs[[1]]$cols)
      n_axis <- length(lhs_refs[[1]])
      if (n_axis == 0) 1L else {
        vapply(seq_len(n_axis), \(a) max(unlist(lapply(lhs_refs, \(cc) cc[[a]]))), integer(1))
      }
    }
    list(name = v, data = is_data, dims = as.integer(dims))
  })
  stats::setNames(rows, all_vars)
}

# 各軸的索引欄 → 行優先的線性位置（和 R 陣列一致）
ir_linear_index <- function(cols, dims) {
  if (length(cols) == 0) return(NULL)
  lin <- cols[[1]]
  stride <- 1L
  for (a in seq_along(cols)[-1]) {
    stride <- stride * dims[a - 1]
    lin <- lin + (cols[[a]] - 1L) * stride
  }
  lin
}

# 宣告的計算順序：決定性宣告依彼此相依排序，隨機宣告放最後（只讀值，彼此不影響）
ir_decl_order <- function(decls) {
  det <- Filter(\(d) d$kind == "det", decls)
  det_target <- vapply(det, `[[`, character(1), "target")
  done <- character()
  ordered <- integer()
  remaining <- det
  while (length(remaining) > 0) {
    ready <- vapply(remaining, \(d) all(!d$uses %in% setdiff(det_target, c(done, d$target))), logical(1))
    if (!any(ready)) stop("jaba: the deterministic declarations form a cycle", call. = FALSE)
    ordered <- c(ordered, vapply(remaining[ready], `[[`, integer(1), "id"))
    done <- c(done, vapply(remaining[ready], `[[`, character(1), "target"))
    remaining <- remaining[!ready]
  }
  stoch <- vapply(Filter(\(d) d$kind != "det", decls), `[[`, integer(1), "id")
  c(ordered, stoch)
}

# 一個宣告的節點名稱，寫法和 nimble 相同（"y[3, 2]"、"alpha0"）
ir_node_names <- function(decl) {
  cols <- decl$refs[[1]]$cols
  if (length(cols) == 0) return(decl$target)
  sprintf("%s[%s]", decl$target, do.call(paste, c(cols, sep = ", ")))
}

# 每個宣告一列，給人看的 IR
ir_summary <- function(ir) {
  do.call(rbind, lapply(ir$decls, \(d) data.frame(id = d$id, kind = d$kind, target = d$target,
    dist = d$dist %||% NA_character_, link = d$link, rows = d$n_rows,
    loops = paste(d$loop_vars, collapse = ","), uses = paste(d$uses, collapse = ","))))
}
