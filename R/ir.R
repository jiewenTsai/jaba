# 中介表示（IR）：jaba_build() 唯一讀的模式描述
#
# 兩個產生器：
# - bugs_ir()：BUGS 語法樹直接讀（不經 nimble）
# - nimble_ir()：nimble 已剖析的模式轉過來（過渡期的預設，以及新讀取器還不支援的寫法）
#
# 一個宣告（一行 ~ 或 <-，連同外層的 for 迴圈）是 IR 的一筆，不展開成逐節點的圖。
# 每筆的欄位（兩個產生器相同）：
#   id、type（"stoch"／"determ"）、kind（"lik"／"prior"／"det"）、target（左邊的變數名稱）、
#   targetExpr、valueExpr（標準化後：dnorm(mean = , sd = ) 或決定性的式子）、distributionName、
#   truncated、code（原敘述，錯誤訊息用）、index_names、grid（迴圈格點，整數矩陣，每列一組迴圈變數值）、
#   n_rows、refs（每個 v[...] 參考在格點上的各軸索引，見 ir_ref()）
# 整個模式：decls、vars（變數表：dims、data、defined）、order（宣告的計算順序）、
#   列層級的圖（gid0、def、reads、edges，見 ir_assemble()）
#
# 多變量分配（dmnorm、dwish、dinvwish）和 nimble 一樣標準化成 Cholesky 參數（見 ir_lift_mv()）。

# base R 4.4 才有 %||%；DESCRIPTION 要求 R >= 4.1
`%||%` <- function(x, y) if (is.null(x)) y else x

# 左邊的連結函數 → 反函數（vec_fun 的名稱）
ir_link_inverse <- c(logit = "ilogit", log = "exp", probit = "iprobit", cloglog = "icloglog")

#' BUGS code to the IR, without nimble
#'
#' @param code A `nimbleCode()` / `quote()` object (a `{` call).
#' @param data Named list of data and constants (both are read the same way).
#' @param inits Named list of starting values; only used for the dimensions of variables that are neither
#'   data nor defined in the code (parameters without a prior).
#' @return The IR (see the top of R/ir.R).
#' @noRd
bugs_ir <- function(code, data, inits = list()) {
  if (is.call(code) && identical(code[[1]], as.name("model"))) code <- code[[2]]
  env <- list2env(data, parent = baseenv())
  flat <- ir_lift_mv(ir_flatten(code))
  targets <- unique(vapply(flat, \(item) ir_lhs_var(item$stmt), character(1)))
  decls <- lapply(seq_along(flat), \(k) ir_read_decl(flat[[k]], k, env, targets))
  vars <- ir_var_table(decls, data, inits)
  ir <- ir_assemble(decls, vars)
  ir_set_values(ir, lapply(vars, ir_fill_value, data = data, inits = inits), data)
}

#' nimble model to the IR
#'
#' Declarations come from nimble's declInfo (already standardized, including the lifted_* nodes);
#' the row graph is computed the same way as for bugs_ir().
#' @param m An uncompiled nimble model.
#' @param data Named list of data and constants.
#' @noRd
nimble_ir <- function(m, data) {
  env <- list2env(data, parent = baseenv())
  di <- m$modelDef$declInfo
  targets <- unique(vapply(di, \(d) all.vars(d$targetExpr)[1], character(1)))
  decls <- lapply(seq_along(di), \(k) {
    d <- di[[k]]
    idx_names <- nimble_index_names(d)
    grid <- if (length(idx_names) == 0) {
      matrix(integer(0), 1, 0)
    } else {
      um <- d$unrolledIndicesMatrix
      cols <- if (!is.null(colnames(um))) match(idx_names, colnames(um)) else seq_along(idx_names)
      g <- um[, cols, drop = FALSE]
      storage.mode(g) <- "integer"
      colnames(g) <- idx_names
      g
    }
    ir_decl(k, d$type, d$targetExpr, d$valueExpr, if (d$type == "stoch") d$distributionName else NA_character_,
      isTRUE(d$truncated), d$code, grid, env, targets)
  })
  var_names <- m$getVarNames(includeLogProb = FALSE)
  vars <- lapply(stats::setNames(var_names, var_names), \(v) {
    x <- m[[v]]
    dims <- dim(x) %||% length(x)
    list(name = v, data = v %in% names(data), defined = v %in% targets, dims = as.integer(dims))
  })
  ir <- ir_assemble(decls, vars)
  # 值照 nimble 模式裡的現值（含 jaba() 從先驗補的起始值，見 fill_inits()）
  ir_set_values(ir, lapply(stats::setNames(var_names, var_names), \(v) m[[v]]), data)
}

# nimble 宣告實際展開的索引變數名稱（lifted 純量節點會繼承迴圈情境，但沒有展開的索引）
nimble_index_names <- function(d) {
  um <- d$unrolledIndicesMatrix
  if (NCOL(um) == 0 || NROW(um) == 0) return(character(0))
  nm <- vapply(d$indexVariableExprs, deparse, character(1))
  if (!is.null(colnames(um))) return(intersect(nm, colnames(um)))
  nm[seq_len(min(length(nm), ncol(um)))]
}

# 一筆宣告。env：資料與常數（求索引用）；targets：所有宣告的左邊變數（它們當索引時是動態索引）
ir_decl <- function(id, type, targetExpr, valueExpr, distributionName, truncated, code, grid, env, targets) {
  n_rows <- nrow(grid)
  idx_names <- colnames(grid) %||% character()
  # 參數式子：隨機宣告是分配的引數（nimble 以 . 開頭的是替代參數化的副本，不算），決定性宣告是整個式子
  rhs <- if (type == "stoch") {
    a <- as.list(valueExpr)[-1]
    a[!startsWith(names(a), ".")]
  } else {
    list(value = valueExpr)
  }
  static_names <- c(idx_names, setdiff(ls(env), targets))
  grid_env <- c(as.list(as.data.frame(grid)), list())
  lhs_ref <- ir_ref(targetExpr, grid_env, env, static_names, n_rows)
  rhs_refs <- lapply(unlist(lapply(rhs, ir_index_refs), recursive = FALSE),
    ir_ref, grid_env = grid_env, env = env, static_names = static_names, n_rows = n_rows)
  bare <- setdiff(ir_bare_names(rhs), c(idx_names, vapply(rhs_refs, `[[`, character(1), "var")))
  bare_refs <- lapply(bare, \(v) list(var = v, bare = TRUE, axes = list()))
  list(id = id, type = type, kind = NA_character_, target = lhs_ref$var, targetExpr = targetExpr,
    valueExpr = valueExpr, distributionName = distributionName, truncated = truncated, code = code,
    index_names = idx_names, grid = grid, n_rows = n_rows, refs = c(list(lhs_ref), rhs_refs, bare_refs))
}

# 一個參考（v 或 v[...]）在格點上的各軸索引。每軸是：
# - 整數向量（每列一個值）；
# - 整數向量的清單（索引裡的範圍 a:b，每列一段）；
# - NULL（動態索引：索引依賴未知數，例如 mu[z[i]]，視為整軸都用到）
ir_ref <- function(e, grid_env, env, static_names, n_rows) {
  if (is.name(e)) return(list(var = as.character(e), bare = TRUE, axes = list()))
  idx <- as.list(e)[-(1:2)]
  axes <- lapply(idx, \(ix) {
    if (identical(ix, quote(expr = ))) return(NULL)
    if (!all(all.vars(ix) %in% static_names)) return(NULL)
    if (is.call(ix) && identical(ix[[1]], as.name(":"))) {
      lo <- rep_len(as.integer(eval(ix[[2]], grid_env, env)), n_rows)
      hi <- rep_len(as.integer(eval(ix[[3]], grid_env, env)), n_rows)
      if (anyNA(c(lo, hi))) return(NULL)
      return(mapply(seq.int, lo, hi, SIMPLIFY = FALSE))
    }
    v <- eval(ix, grid_env, env)
    if (!is.numeric(v) || anyNA(v)) return(NULL)
    if (length(v) > 1 && length(v) != n_rows) return(rep(list(as.integer(v)), n_rows))
    rep_len(as.integer(v), n_rows)
  })
  list(var = as.character(e[[2]]), bare = FALSE, axes = axes)
}

# 參考用到的元素：list(row, elem)，elem 是變數內行優先的線性位置
ir_ref_elems <- function(ref, dims, n_rows) {
  n_elem <- prod(dims)
  if (ref$bare) {
    return(list(row = rep(seq_len(n_rows), each = n_elem), elem = rep(seq_len(n_elem), n_rows)))
  }
  axes <- lapply(seq_along(ref$axes), \(a) ref$axes[[a]] %||% rep(list(seq_len(dims[a])), n_rows))
  if (!any(vapply(axes, is.list, logical(1)))) {
    return(list(row = seq_len(n_rows), elem = ir_linear_index(axes, dims)))
  }
  # 有範圍或動態軸：每列展開成各軸的笛卡兒積（第一軸變化最快，和行優先一致）
  axes <- lapply(axes, \(ax) if (is.list(ax)) ax else as.list(ax))
  len <- Reduce(`*`, lapply(axes, lengths))
  rep_each <- rep(1L, n_rows)
  cols <- vector("list", length(axes))
  for (a in seq_along(axes)) {
    cols[[a]] <- unlist(lapply(seq_len(n_rows), \(r) rep(rep(axes[[a]][[r]], each = rep_each[r]), length.out = len[r])))
    rep_each <- rep_each * lengths(axes[[a]])
  }
  list(row = rep(seq_len(n_rows), len), elem = ir_linear_index(cols, dims))
}

# 把宣告接成整個模式：kind、計算順序、列層級的圖。
# 每個宣告的第 r 列是一個「列」，全域編號 gid = gid0[k] + r。全部用索引欄向量化算，不逐節點展開：
# - def[[v]]：變數 v 每個元素（行優先線性位置）由哪一列定義；資料或沒定義的元素是 NA
# - reads：data.frame(var, elem, row)：第 row 列讀了 v 的第 elem 個元素（不含只當常數用的資料）
# - edges：data.frame(from, to)：列 → 列的邊（from 定義的值被 to 讀到），去掉重複
ir_assemble <- function(decls, vars) {
  decls <- lapply(decls, \(d) {
    d$kind <- if (d$type == "determ") "det" else if (vars[[d$target]]$data) "lik" else "prior"
    d
  })
  n_rows <- vapply(decls, `[[`, integer(1), "n_rows")
  gid0 <- c(0L, cumsum(n_rows))[seq_along(decls)]
  def <- list()
  for (k in seq_along(decls)) {
    d <- decls[[k]]
    v <- d$target
    if (is.null(def[[v]])) def[[v]] <- rep(NA_integer_, prod(vars[[v]]$dims))
    el <- ir_ref_elems(d$refs[[1]], vars[[v]]$dims, d$n_rows)
    if (anyDuplicated(el$elem) || any(!is.na(def[[v]][el$elem]))) {
      stop(sprintf("jaba: some elements of `%s` are defined more than once", v), call. = FALSE)
    }
    def[[v]][el$elem] <- gid0[k] + el$row
  }
  # 只當常數用的資料（共變數、索引）不必記
  tracked <- names(vars)[vapply(vars, \(x) x$defined || !x$data, logical(1))]
  # 每個變數一段（elem, row），變數內用數值鍵去重複（unique() 對 data.frame 會先貼成字串，十萬列時慢十倍）
  n_total <- sum(n_rows) + 1
  parts <- unlist(lapply(seq_along(decls), \(k) {
    d <- decls[[k]]
    lapply(Filter(\(r) r$var %in% tracked, d$refs[-1]), \(r) {
      el <- ir_ref_elems(r, vars[[r$var]]$dims, d$n_rows)
      list(var = r$var, elem = el$elem, row = gid0[k] + el$row)
    })
  }), recursive = FALSE)
  part_var <- vapply(parts, `[[`, character(1), "var")
  by_var <- lapply(split(parts, factor(part_var, levels = unique(part_var))), \(ps) {
    elem <- unlist(lapply(ps, `[[`, "elem"))
    row <- unlist(lapply(ps, `[[`, "row"))
    keep <- !duplicated(as.numeric(elem) * n_total + row)
    list(var = ps[[1]]$var, elem = elem[keep], row = row[keep])
  })
  n_by_var <- vapply(by_var, \(p) length(p$elem), integer(1))
  reads <- list2DF(list(var = rep(names(by_var), n_by_var),
    elem = as.integer(unlist(lapply(by_var, `[[`, "elem"), use.names = FALSE)),
    row = as.integer(unlist(lapply(by_var, `[[`, "row"), use.names = FALSE))))
  from <- unlist(lapply(by_var, \(p) {
    if (is.null(def[[p$var]])) rep(NA_integer_, length(p$elem)) else def[[p$var]][p$elem]
  }), use.names = FALSE)
  has_from <- !is.na(from)
  from <- from[has_from]
  to <- reads$row[has_from]
  keep <- !duplicated(as.numeric(from) * n_total + to)
  edges <- list2DF(list(from = as.integer(from[keep]), to = as.integer(to[keep])))
  order <- ir_decl_order(decls, gid0, edges)
  row_decl <- rep(seq_along(decls), n_rows)
  row_stoch <- vapply(decls, \(d) d$type == "stoch", logical(1))[row_decl]
  list(decls = decls, vars = vars, order = order, gid0 = gid0, def = def, reads = reads, edges = edges,
    row_decl = row_decl, row_stoch = row_stoch, cache = new.env(parent = emptyenv()))
}

# 列所屬的宣告
ir_row_decl <- function(ir, gid) findInterval(gid - 1L, ir$gid0)

# 宣告層的邊（不含自己到自己）
ir_decl_edges <- function(ir) {
  e <- data.frame(from = ir_row_decl(ir, ir$edges$from), to = ir_row_decl(ir, ir$edges$to))
  unique(e[e$from != e$to, , drop = FALSE])
}

# 宣告的計算順序：決定性宣告依彼此相依的拓撲順序（強連通分量攤平），隨機宣告放最後
ir_decl_order <- function(decls, gid0, edges) {
  e_from <- findInterval(edges$from - 1L, gid0)
  e_to <- findInterval(edges$to - 1L, gid0)
  keep <- e_from != e_to & !duplicated(e_from * (length(decls) + 1) + e_to)
  comps <- scc_topo(length(decls), e_from[keep], e_to[keep])
  ordered <- unlist(comps)
  is_det <- vapply(decls, \(d) d$type == "determ", logical(1))
  c(ordered[is_det[ordered]], which(!is_det))
}

# 運算式裡不在 [ ] 前面的變數名稱（函數名稱不算）
ir_bare_names <- function(e) {
  if (is.list(e)) return(unique(unlist(lapply(e, ir_bare_names))))
  if (is.name(e)) return(setdiff(as.character(e), ""))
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

# ---- 多變量分配：和 nimble 相同的標準化 ----
# dmnorm(mean, prec)／dmnorm(mean, cov = )／dmnorm(mean, cholesky = , prec_param = )
#   → dmnorm(mean = , cholesky = , prec_param = )，prec 時 prec_param = 1，cov 時 0
# dwish(R, df)／dwish(S = , df)、dinvwish(S, df)／dinvwish(R = , df)
#   → dwish(cholesky = , df = , scale_param = )，R 時 scale_param = 0，S 時 1
# 給的是矩陣（不是 Cholesky）時，加一筆提升的決定性宣告 lifted_chol_<k>[...] <- chol(矩陣)，
# 參數改讀它（build.R 的 lifted_chol_map() 再把它換回原矩陣，不在帶子上做分解）。
# 矩陣用到迴圈變數（例如 V[g[i], 1:2, 1:2]）時，提升的宣告逐列，左邊是 [i, 1:2, 1:2]；
# 沒用到時只有一筆，同一個矩陣式子共用
ir_mv_forms <- list(
  dmnorm = list(pos = c("mean", "prec"), mat = c(prec = 1, cov = 0), param = "prec_param"),
  dwish = list(pos = c("R", "df"), mat = c(R = 0, S = 1), param = "scale_param"),
  dinvwish = list(pos = c("S", "df"), mat = c(S = 1, R = 0), param = "scale_param")
)

ir_lift_mv <- function(flat) {
  out <- list()
  lifted <- list()
  for (item in flat) {
    st <- item$stmt
    rhs <- if (is.call(st) && identical(st[[1]], as.name("~"))) st[[3]] else NULL
    dist <- if (is.call(rhs)) as.character(rhs[[1]]) else ""
    form <- ir_mv_forms[[dist]]
    if (is.null(form)) {
      out <- c(out, list(item))
      next
    }
    args <- as.list(rhs)[-1]
    nm <- names(args) %||% rep("", length(args))
    free_pos <- setdiff(form$pos, nm)
    unnamed <- which(nm == "")
    if (length(unnamed) > length(free_pos)) stop(sprintf("jaba: too many arguments in %s", deparse1(rhs)), call. = FALSE)
    nm[unnamed] <- free_pos[seq_along(unnamed)]
    names(args) <- nm
    other <- setdiff(form$pos, names(form$mat))
    given <- intersect(names(form$mat), nm)
    if ("cholesky" %in% nm) {
      if (length(given) > 0 || !form$param %in% nm) {
        stop(sprintf("jaba: give `cholesky` with `%s` and no other matrix: %s", form$param, deparse1(rhs)), call. = FALSE)
      }
      chol_arg <- args$cholesky
      param <- args[[form$param]]
    } else {
      if (length(given) != 1) {
        stop(sprintf("jaba: %s() needs exactly one of %s: %s", dist, paste(names(form$mat), collapse = ", "),
          deparse1(rhs)), call. = FALSE)
      }
      mat <- args[[given]]
      if (!is.call(mat) || !identical(mat[[1]], as.name("["))) {
        stop(sprintf("jaba: write the matrix with its ranges, for example %s[1:2, 1:2]: %s", deparse1(mat),
          deparse1(st)), call. = FALSE)
      }
      param <- form$mat[[given]]
      lift <- ir_lift_chol(mat, item$loops, lifted)
      lifted <- lift$lifted
      if (!is.null(lift$item)) out <- c(out, list(lift$item))
      chol_arg <- lift$ref
    }
    unknown <- setdiff(nm, c(form$pos, names(form$mat), "cholesky", form$param))
    if (length(unknown) > 0) stop(sprintf("jaba: %s() has no parameter `%s`", dist, unknown[1]), call. = FALSE)
    new_args <- if (dist == "dmnorm") {
      list(mean = args$mean, cholesky = chol_arg, prec_param = param)
    } else {
      list(cholesky = chol_arg, df = args$df, scale_param = param)
    }
    if (any(vapply(new_args, is.null, logical(1)))) stop(sprintf("jaba: %s is missing an argument", deparse1(rhs)), call. = FALSE)
    st[[3]] <- as.call(c(list(as.name(dist)), new_args))
    out <- c(out, list(list(stmt = st, loops = item$loops)))
  }
  out
}

# 一個矩陣式子 mat（v[...]）的提升 chol 宣告。用到的迴圈（含它們範圍依賴的外層迴圈）留下，
# 左邊的索引：留下的迴圈變數，接著 mat 裡的範圍軸。lifted：已提升的（鍵 → 名稱），相同的共用
ir_lift_chol <- function(mat, loops, lifted) {
  loop_vars <- vapply(loops, `[[`, character(1), "var")
  keep <- loop_vars %in% all.vars(mat)
  # 留下的迴圈範圍用到的外層迴圈也要留下
  repeat {
    need <- loop_vars %in% unlist(lapply(loops[keep], \(lp) all.vars(lp$range)))
    if (all(!need | keep)) break
    keep <- keep | need
  }
  kept <- loops[keep]
  key <- paste(c(deparse1(mat), vapply(kept, \(lp) paste(lp$var, deparse1(lp$range)), character(1))), collapse = "|")
  ranges <- Filter(\(ix) is.call(ix) && identical(ix[[1]], as.name(":")), as.list(mat)[-(1:2)])
  idx <- c(lapply(loop_vars[keep], as.name), ranges)
  name <- lifted[[key]]
  item <- NULL
  if (is.null(name)) {
    name <- sprintf("lifted_chol_%d", length(lifted) + 1)
    lifted[[key]] <- name
    target <- if (length(idx) == 0) as.name(name) else as.call(c(list(as.name("["), as.name(name)), idx))
    item <- list(stmt = call("<-", target, call("chol", mat)), loops = kept)
  }
  ref <- if (length(idx) == 0) as.name(name) else as.call(c(list(as.name("["), as.name(name)), idx))
  list(ref = ref, item = item, lifted = lifted)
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
  g <- as.matrix(grid[setdiff(names(grid), ".row")])
  storage.mode(g) <- "integer"
  rownames(g) <- NULL
  if (ncol(g) == 0) g <- matrix(integer(0), 1, 0)
  g
}

# 運算式裡所有 v[...] 參考（含索引裡的巢狀參考，例如 a[item[k]] 的 item[k]）
ir_index_refs <- function(e) {
  if (!is.call(e)) return(list())
  if (identical(e[[1]], as.name("["))) {
    idx <- Filter(\(ix) !identical(ix, quote(expr = )), as.list(e)[-(1:2)])
    inner <- unlist(lapply(idx, ir_index_refs), recursive = FALSE)
    return(c(list(e), inner))
  }
  unlist(lapply(as.list(e)[-1], ir_index_refs), recursive = FALSE)
}

# 敘述左邊的變數名稱（連結函數裡的也算：logit(p[i]) 的 p）
ir_lhs_var <- function(st) {
  if (!is.call(st)) return("")
  lhs <- st[[2]]
  if (is.call(lhs) && as.character(lhs[[1]]) %in% names(ir_link_inverse)) lhs <- lhs[[2]]
  if (is.call(lhs)) as.character(lhs[[2]]) else as.character(lhs)
}

ir_read_decl <- function(item, k, env, targets) {
  st <- item$stmt
  op <- if (is.call(st)) as.character(st[[1]]) else ""
  if (!op %in% c("~", "<-")) stop(sprintf("jaba: not a BUGS declaration: %s", deparse1(st)), call. = FALSE)
  lhs <- st[[2]]
  rhs <- st[[3]]
  if (op == "<-" && is.call(lhs) && as.character(lhs[[1]]) %in% names(ir_link_inverse)) {
    rhs <- call(ir_link_inverse[[as.character(lhs[[1]])]], rhs)
    lhs <- lhs[[2]]
  }
  # 截斷 T(分配, 下界, 上界)：和 nimble 一樣標準化成分配加 lower_、upper_ 兩個引數，缺的界是 -Inf、Inf
  truncated <- op == "~" && is.call(rhs) && identical(rhs[[1]], as.name("T"))
  bounds <- NULL
  if (truncated) {
    if (length(rhs) != 4) stop(sprintf("jaba: T() needs a distribution and two bounds: %s", deparse1(st)), call. = FALSE)
    missing_bound <- \(b) identical(b, quote(expr = ))
    bounds <- list(lower_ = if (missing_bound(rhs[[3]])) -Inf else rhs[[3]],
      upper_ = if (missing_bound(rhs[[4]])) Inf else rhs[[4]])
    rhs <- rhs[[2]]
  }
  if (op == "~" && is.call(rhs) && identical(rhs[[1]], as.name("I"))) {
    stop(sprintf("jaba: write the bounds as T(): %s", deparse1(st)), call. = FALSE)
  }
  type <- if (op == "~") "stoch" else "determ"
  dist <- NA_character_
  if (type == "stoch") {
    sd <- standardize_dist(rhs)
    dist <- sd$dist
    rhs <- as.call(c(list(as.name(dist)), sd$args, bounds))
  }
  grid <- ir_loop_grid(item$loops, env)
  ir_decl(k, type, lhs, rhs, dist, truncated, st, grid, env, targets)
}

# 變數表：資料（data 裡有）或未知數。未知數的維度：inits 有就照它，否則取各軸用到的最大索引
ir_var_table <- function(decls, data, inits = list()) {
  targets <- unique(vapply(decls, `[[`, character(1), "target"))
  all_refs <- unlist(lapply(decls, `[[`, "refs"), recursive = FALSE)
  all_vars <- unique(c(targets, vapply(all_refs, `[[`, character(1), "var")))
  rows <- lapply(all_vars, \(v) {
    is_data <- v %in% names(data)
    src <- if (is_data) data[[v]] else inits[[v]]
    dims <- if (!is.null(src)) {
      dim(src) %||% length(src)
    } else {
      refs <- Filter(\(r) r$var == v && !r$bare, all_refs)
      n_axis <- if (length(refs) == 0) 0 else max(lengths(lapply(refs, `[[`, "axes")))
      if (n_axis == 0) 1L else {
        vapply(seq_len(n_axis), \(a) {
          vals <- unlist(lapply(refs, \(r) if (length(r$axes) >= a) unlist(r$axes[[a]])))
          if (length(vals) == 0) NA_integer_ else max(vals)
        }, integer(1))
      }
    }
    if (anyNA(dims)) stop(sprintf("jaba: cannot tell the dimensions of `%s`; give it in `inits`", v), call. = FALSE)
    list(name = v, data = is_data, defined = v %in% targets, dims = as.integer(dims))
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

# 一個宣告的節點名稱，寫法和 nimble 相同（"y[3, 2]"、"v[1, 1:2]"、"alpha0"）
ir_node_names <- function(decl) {
  axes <- decl$refs[[1]]$axes
  if (length(axes) == 0) return(rep(decl$target, decl$n_rows))
  txt <- lapply(axes, \(ax) {
    if (!is.list(ax)) return(as.character(ax))
    vapply(ax, \(s) if (length(s) == 1) as.character(s) else paste0(min(s), ":", max(s)), character(1))
  })
  sprintf("%s[%s]", decl$target, do.call(paste, c(txt, sep = ", ")))
}

# 隨機宣告標準化後的參數（分配的引數，不含 nimble 的 . 開頭副本與截斷界）
ir_dist_args <- function(decl) {
  a <- as.list(decl$valueExpr)[-1]
  a[!startsWith(names(a), ".") & !names(a) %in% c("lower_", "upper_")]
}

# ---- 值：資料、起始值，以及哪些元素觀測到 ----

# 變數的值（資料與 inits 合起來）、每個變數哪些元素觀測到、每列是不是資料（隨機且左邊元素全部觀測到）。
# values：具名清單，每個變數一個陣列（形狀照 vars 的 dims）
ir_set_values <- function(ir, values, data) {
  ir$values <- values
  ir$inputs <- data
  ir$observed <- lapply(ir$vars, \(x) {
    n <- prod(x$dims)
    if (!x$data) return(rep(FALSE, n))
    rep_len(!is.na(as.vector(data[[x$name]])), n)
  })
  row_obs <- ir$row_stoch
  for (v in names(ir$def)) {
    d <- ir$def[[v]]
    defined <- !is.na(d)
    unobserved <- if (ir$vars[[v]]$data) defined & !ir$observed[[v]] else defined
    row_obs[d[unobserved]] <- FALSE
  }
  ir$row_obs <- row_obs
  ir
}

# 資料與 inits 填成變數形狀的陣列；資料優先，其餘是 NA
ir_fill_value <- function(x, data, inits) {
  dims <- x$dims
  out <- if (length(dims) > 1) array(NA_real_, dims) else rep(NA_real_, dims)
  put <- function(out, src) {
    if (is.null(src)) return(out)
    src_dims <- dim(src) %||% length(src)
    vals <- as.numeric(src)
    if (length(vals) == length(out)) {
      keep <- !is.na(vals)
      out[keep] <- vals[keep]
      return(out)
    }
    # 比變數小的陣列放在前面的區塊（例如 inits 只給了 b[1:3]，模式用到 b[1:5]）
    if (length(src_dims) == length(dims) && all(src_dims <= dims)) {
      pos <- if (length(dims) == 1) seq_along(vals) else arrayInd(seq_along(vals), src_dims)
      keep <- !is.na(vals)
      if (is.matrix(pos)) out[pos[keep, , drop = FALSE]] <- vals[keep] else out[pos[keep]] <- vals[keep]
      return(out)
    }
    stop(sprintf("jaba: `%s` has %d values but the model uses %s", x$name, length(vals),
      paste(dims, collapse = " x ")), call. = FALSE)
  }
  out <- put(out, inits[[x$name]])
  put(out, data[[x$name]])
}

# ---- 圖上的查詢 ----

ir_n_rows <- function(ir) length(ir$row_decl)

# 宣告 k 的列
ir_decl_rows <- function(ir, k) ir$gid0[k] + seq_len(ir$decls[[k]]$n_rows)

# 定義變數 vars 某些元素的列（elems 給了時只看那些元素）
ir_var_rows <- function(ir, vars, elems = NULL) {
  out <- unlist(lapply(vars, \(v) {
    d <- ir$def[[v]]
    if (is.null(d)) return(integer())
    if (!is.null(elems)) d <- d[elems]
    d[!is.na(d)]
  }), use.names = FALSE)
  sort(unique(out))
}

# 讀到變數 vars（某些元素）的列
ir_var_readers <- function(ir, vars, elems = NULL) {
  sel <- ir$reads$var %in% vars
  if (!is.null(elems)) sel <- sel & ir$reads$elem %in% elems
  unique(ir$reads$row[sel])
}

ir_adjacency <- function(ir, dir) {
  key <- if (dir == "down") "child" else "parent"
  if (is.null(ir$cache[[key]])) {
    from <- if (dir == "down") ir$edges$from else ir$edges$to
    to <- if (dir == "down") ir$edges$to else ir$edges$from
    ir$cache[[key]] <- split(to, factor(from, levels = seq_len(ir_n_rows(ir))))
  }
  ir$cache[[key]]
}

# 下游（同 nimble 的 getDependencies）：從 seed 列出發，經過決定性列往下，碰到隨機列就停（隨機列本身算）。
# first：直接讀到起點的列（起點是沒有宣告的變數元素時用，例如沒有先驗的參數）
# through_stoch = TRUE：碰到隨機列也繼續往下（整個下游）
ir_dependents <- function(ir, seed, first = integer(), self = TRUE, stoch_only = FALSE, through_stoch = FALSE) {
  child <- ir_adjacency(ir, "down")
  go <- if (through_stoch) rep(TRUE, ir_n_rows(ir)) else !ir$row_stoch
  seen <- logical(ir_n_rows(ir))
  seen[seed] <- TRUE
  seen[first] <- TRUE
  frontier <- unique(c(seed, first[go[first]]))
  while (length(frontier) > 0) {
    kids <- unlist(child[frontier], use.names = FALSE)
    kids <- unique(kids[!seen[kids]])
    seen[kids] <- TRUE
    frontier <- kids[go[kids]]
  }
  out <- which(seen)
  if (!self) out <- setdiff(out, seed)
  if (stoch_only) out <- out[ir$row_stoch[out]]
  out
}

# 變數 vars 的下游：它們的列，以及讀到它們的列往下
ir_var_dependents <- function(ir, vars, ...) {
  ir_dependents(ir, ir_var_rows(ir, vars), ir_var_readers(ir, vars), ...)
}

# 隨機的父列（同 nimble 的 getParents(stochOnly = TRUE)）：往上經過決定性列，碰到隨機列就停
ir_stoch_parents <- function(ir, rows) {
  parent <- ir_adjacency(ir, "up")
  seen <- logical(ir_n_rows(ir))
  out <- integer()
  frontier <- unique(rows)
  while (length(frontier) > 0) {
    ups <- unlist(parent[frontier], use.names = FALSE)
    ups <- unique(ups[!seen[ups]])
    seen[ups] <- TRUE
    out <- c(out, ups[ir$row_stoch[ups]])
    frontier <- ups[!ir$row_stoch[ups]]
  }
  sort(unique(out))
}

# 一組列內部的相依深度：沒有組內父列的是第 1 層，其餘是組內父列最深一層 + 1（最長路徑）
ir_row_levels <- function(ir, gids) {
  sel <- ir$edges$from %in% gids & ir$edges$to %in% gids & ir$edges$from != ir$edges$to
  pos_f <- match(ir$edges$from[sel], gids)
  pos_t <- match(ir$edges$to[sel], gids)
  n <- length(gids)
  indeg <- tabulate(pos_t, n)
  kids <- split(pos_t, factor(pos_f, levels = seq_len(n)))
  lev <- integer(n)
  frontier <- which(indeg == 0)
  depth <- 1L
  while (length(frontier) > 0) {
    lev[frontier] <- depth
    k <- unlist(kids[frontier], use.names = FALSE)
    if (length(k) > 0) {
      cnt <- tabulate(k, n)
      indeg <- indeg - cnt
      frontier <- which(cnt > 0 & indeg == 0)
    } else {
      frontier <- integer()
    }
    depth <- depth + 1L
  }
  if (any(lev == 0)) stop("jaba: the model has a cycle between elements", call. = FALSE)
  lev
}

# 一組列的計算順序（拓撲順序；同一層依列編號）
ir_topo_order <- function(ir, gids) order(ir_row_levels(ir, gids), gids)

# 變數 v 的節點各自的元素位置：每個定義它的列一個節點；沒有任何宣告時整個變數是一個節点
# （同 nimble 的 expandNodeNames(v)）。stoch_only：只要隨機列
ir_node_elems <- function(ir, v, stoch_only = FALSE) {
  d <- ir$def[[v]]
  if (is.null(d) || all(is.na(d))) return(if (stoch_only) list() else list(seq_len(prod(ir$vars[[v]]$dims))))
  by_row <- split(seq_along(d), d)
  rows <- as.integer(names(by_row))
  keep <- if (stoch_only) ir$row_stoch[rows] else rep(TRUE, length(rows))
  unname(by_row[keep])
}

# 估計的元素：隨機宣告定義、沒有觀測到的元素（部分觀測的變數只估缺失的）。
# 沒有先驗宣告的參數：全部元素，扣掉有決定性宣告的（例如 mi[1] <- 0，mi[2] 估計）
ir_est_elems <- function(ir, v) {
  n <- prod(ir$vars[[v]]$dims)
  d <- ir$def[[v]] %||% rep(NA_integer_, n)
  defined <- !is.na(d)
  stoch <- rep(FALSE, n)
  stoch[defined] <- ir$row_stoch[d[defined]]
  est <- which(stoch & !ir$observed[[v]])
  if (length(est) > 0) return(est)
  which(!(defined & !stoch))
}

# 變數 v 沒有觀測的隨機列（同 nimble 的 expandNodeNames(v) 再取 isStoch 且不是 isData）
ir_latent_rows <- function(ir, v) {
  rows <- ir_var_rows(ir, v)
  rows[ir$row_stoch[rows] & !ir$row_obs[rows]]
}

# 列的分配名稱（決定性列是 NA）
ir_row_dist <- function(ir, g) {
  vapply(ir$decls, `[[`, character(1), "distributionName")[ir$row_decl[g]]
}

# 列定義的元素（左邊變數內的位置）
ir_row_elems <- function(ir, g) {
  d <- ir$decls[[ir$row_decl[g]]]
  which(ir$def[[d$target]] == g)
}

# 列 g 的分配參數 name 在目前值下的數值（同 nimble 的 getParam）；算不出來是 NA
ir_row_param <- function(ir, g, name, values = ir$values) {
  k <- ir$row_decl[g]
  d <- ir$decls[[k]]
  e <- ir_dist_args(d)[[name]]
  if (is.null(e)) return(NA_real_)
  index <- as.list(as.data.frame(d$grid[g - ir$gid0[k], , drop = FALSE]))
  env <- list2env(c(ir$inputs, values), parent = list2env(vec_fun, parent = baseenv()))
  val <- tryCatch(as.numeric(eval(e, index, env)), error = function(err) NA_real_)
  if (length(val) == 0) NA_real_ else val
}

# 隨機列 g 在 values 下的對數密度（同 nimble 對單一節點的 calculate()；不含截斷）
ir_row_logdens <- function(ir, g, values = ir$values) {
  d <- ir$decls[[ir$row_decl[g]]]
  arg_names <- names(ir_dist_args(d))
  args <- lapply(stats::setNames(arg_names, arg_names), \(nm) ir_row_param(ir, g, nm, values))
  x <- values[[d$target]][ir_row_elems(ir, g)]
  sum(do.call(vec_dist[[d$distributionName]], c(list(x), args)))
}

# 變數 vars 往下（經過隨機列也繼續）碰到的資料列（同 nimble 的 getDependencies(dataOnly = TRUE, downstream = TRUE)）
ir_data_dependents <- function(ir, vars, elems = NULL) {
  seed <- ir_var_rows(ir, vars, elems)
  rows <- ir_dependents(ir, seed, ir_var_readers(ir, vars, elems), through_stoch = TRUE)
  rows[ir$row_obs[rows]]
}

# 資料元素的個數（同 nimble 的 getNodeNames(dataOnly = TRUE, returnScalarComponents = TRUE)）
ir_n_data_elems <- function(ir) {
  sum(vapply(names(ir$def), \(v) {
    d <- ir$def[[v]]
    sum(!is.na(d) & ir$row_obs[d], na.rm = TRUE)
  }, numeric(1)))
}

# 元素名稱（"b[2]"、"S[1, 2]"、"a"）→ 變數與位置
ir_parse_elem <- function(ir, name) {
  v <- sub("\\[.*$", "", name)
  if (is.null(ir$vars[[v]])) return(NULL)
  if (!grepl("[", name, fixed = TRUE)) return(list(var = v, elem = 1L))
  sub_txt <- sub("^[^[]+\\[(.*)\\]$", "\\1", name)
  sub_val <- as.integer(trimws(strsplit(sub_txt, ",")[[1]]))
  dims <- ir$vars[[v]]$dims
  if (anyNA(sub_val) || length(sub_val) != length(dims)) return(NULL)
  list(var = v, elem = as.integer(1 + sum((sub_val - 1) * cumprod(c(1, dims[-length(dims)])))))
}

# 上游所有的列（經過隨機列也繼續往上），不含 rows 本身
ir_ancestors <- function(ir, rows) {
  parent <- ir_adjacency(ir, "up")
  seen <- logical(ir_n_rows(ir))
  frontier <- unique(rows)
  while (length(frontier) > 0) {
    ups <- unlist(parent[frontier], use.names = FALSE)
    ups <- unique(ups[!seen[ups]])
    seen[ups] <- TRUE
    frontier <- ups
  }
  setdiff(which(seen), rows)
}

# 決定性列的值（同 nimble 的 calculate()）：依拓撲順序逐列算 valueExpr，寫進 values 後回傳。
# values 預設是 IR 的現值；上游要先算的列由呼叫者一起給（見 ir_ancestors()）
ir_calculate <- function(ir, rows, values = ir$values) {
  rows <- unique(rows)
  rows <- rows[!ir$row_stoch[rows]]
  if (length(rows) == 0) return(values)
  rows <- rows[ir_topo_order(ir, rows)]
  fun_env <- list2env(utils::modifyList(vec_fun, .jaba_reg$fun %||% list()), parent = baseenv())
  env <- list2env(c(ir$inputs[setdiff(names(ir$inputs), names(values))], values), parent = fun_env)
  for (g in rows) {
    k <- ir$row_decl[g]
    d <- ir$decls[[k]]
    index <- as.list(as.data.frame(d$grid[g - ir$gid0[k], , drop = FALSE]))
    val <- eval(d$valueExpr, index, env)
    x <- env[[d$target]]
    x[ir_row_elems(ir, g)] <- as.vector(val)
    assign(d$target, x, envir = env)
  }
  for (v in names(values)) values[[v]] <- env[[v]]
  values
}

# 被讀到、卻沒有宣告定義也沒有觀測值的元素（nimble 的 RHSonly 節點），回傳元素名稱
ir_undefined_reads <- function(ir) {
  rd <- ir$reads
  out <- lapply(split(rd$elem, factor(rd$var, levels = unique(rd$var))), unique)
  unlist(lapply(names(out), \(v) {
    el <- sort(out[[v]])
    d <- ir$def[[v]]
    undefined <- if (is.null(d)) rep(TRUE, length(el)) else is.na(d[el])
    el <- el[undefined & !ir$observed[[v]][el]]
    if (length(el) == 0) character() else ir_elem_names(ir, v, el)
  }), use.names = FALSE) %||% character()
}

# 列的節點名稱（錯誤訊息用）
ir_row_name <- function(ir, g) {
  k <- ir$row_decl[g]
  ir_node_names(ir$decls[[k]])[g - ir$gid0[k]]
}

# 元素的名稱（"b[2]"、"S[1, 2]"、純量是 "a"）
ir_elem_names <- function(ir, v, elems) {
  dims <- ir$vars[[v]]$dims
  if (prod(dims) == 1 && length(dims) == 1) return(rep(v, length(elems)))
  sub <- arrayInd(elems, dims)
  sprintf("%s[%s]", v, apply(sub, 1, paste, collapse = ", "))
}

# 每個宣告一列，給人看的 IR
ir_summary <- function(ir) {
  do.call(rbind, lapply(ir$decls, \(d) data.frame(id = d$id, kind = d$kind, target = d$target,
    dist = d$distributionName, rows = d$n_rows, index = paste(d$index_names, collapse = ","))))
}
