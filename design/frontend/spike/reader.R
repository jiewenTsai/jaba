# 階段 0 原型：BUGS 語法樹 → 中介表示（不經 nimble）
# 只處理：迴圈（可巢狀，範圍可以依賴外層迴圈變數）、多重索引、左邊的連結函數、
# 常見分配的參數化。不處理：遞迴宣告、索引裡的範圍（x[1:3]）、多變量分配、T()、dinterval。

# 分配表：BUGS 位置參數的名稱、具名的替代參數化，全部轉成標準參數化
# 標準參數化 = 下面 canon 的名稱；alt 是「替代名稱 = list(換算成哪個標準參數, 換算式)」
alt_par <- function(to, expr) list(to = to, expr = expr)
dist_table <- list(
  dnorm = list(pos = c("mean", "tau"), canon = c("mean", "sd"),
    alt = list(tau = alt_par("sd", quote(1 / sqrt(tau))), var = alt_par("sd", quote(sqrt(var))))),
  dlnorm = list(pos = c("meanlog", "taulog"), canon = c("meanlog", "sdlog"),
    alt = list(taulog = alt_par("sdlog", quote(1 / sqrt(taulog))), varlog = alt_par("sdlog", quote(sqrt(varlog))))),
  dlogis = list(pos = c("location", "rate"), canon = c("location", "scale"),
    alt = list(rate = alt_par("scale", quote(1 / rate)))),
  dbin = list(pos = c("prob", "size"), canon = c("prob", "size"), alt = list()),
  dbinom = list(pos = c("prob", "size"), canon = c("prob", "size"), alt = list()),
  dbern = list(pos = "prob", canon = "prob", alt = list()),
  dpois = list(pos = "lambda", canon = "lambda", alt = list()),
  dunif = list(pos = c("min", "max"), canon = c("min", "max"), alt = list()),
  dgamma = list(pos = c("shape", "rate"), canon = c("shape", "rate"),
    alt = list(scale = alt_par("rate", quote(1 / scale))))
)

link_table <- c(logit = "plogis", log = "exp", probit = "pnorm", cloglog = "icloglog")

# 標準參數化：位置參數照 pos 命名；具名參數若是替代參數，換算成標準參數
standardize_dist <- function(call) {
  dist <- as.character(call[[1]])
  spec <- dist_table[[dist]]
  if (is.null(spec)) stop("spike: distribution not in the table: ", dist, call. = FALSE)
  args <- as.list(call)[-1]
  arg_names <- names(args)
  if (is.null(arg_names)) arg_names <- rep("", length(args))
  # 位置參數依序填入還沒被佔掉的位置。具名的 sd = 佔掉 tau 的位置：
  # 標準名稱 sd 所對應的替代名稱（tau、var）都算已給
  named <- arg_names[arg_names != ""]
  covers <- unlist(lapply(names(spec$alt), \(a) if (spec$alt[[a]]$to %in% named) a))
  free_pos <- setdiff(spec$pos, c(named, covers))
  unnamed <- which(arg_names == "")
  arg_names[unnamed] <- free_pos[seq_along(unnamed)]
  names(args) <- arg_names
  out <- list()
  for (nm in spec$canon) {
    if (nm %in% names(args)) {
      out[[nm]] <- args[[nm]]
      next
    }
    alt_nm <- intersect(names(spec$alt), names(args))
    alt_nm <- alt_nm[vapply(alt_nm, \(a) spec$alt[[a]]$to == nm, logical(1))]
    if (length(alt_nm) == 0) stop("spike: ", dist, "() needs `", nm, "`", call. = FALSE)
    out[[nm]] <- do.call(substitute, list(spec$alt[[alt_nm[1]]]$expr, args[alt_nm[1]]))
  }
  list(dist = dist, args = out)
}

# 把 { } 與 for 攤平：每個敘述帶著外層迴圈的 (變數, 範圍式) 清單
flatten_code <- function(code, loops = list()) {
  if (is.call(code) && identical(code[[1]], as.name("{"))) {
    return(unlist(lapply(as.list(code)[-1], flatten_code, loops = loops), recursive = FALSE))
  }
  if (is.call(code) && identical(code[[1]], as.name("for"))) {
    loop <- list(var = as.character(code[[2]]), range = code[[3]])
    return(flatten_code(code[[4]], c(loops, list(loop))))
  }
  list(list(stmt = code, loops = loops))
}

# 迴圈格點：每一列是一組迴圈變數的值；內層範圍可以依賴外層變數（逐列求值）
loop_grid <- function(loops, env) {
  grid <- data.frame(.row = 1L)
  for (lp in loops) {
    uses_outer <- any(all.vars(lp$range) %in% names(grid))
    if (!uses_outer) {
      vals <- eval(lp$range, env)
      grid <- grid[rep(seq_len(nrow(grid)), each = length(vals)), , drop = FALSE]
      grid[[lp$var]] <- rep(vals, times = nrow(grid) / length(vals))
    } else {
      pieces <- lapply(seq_len(nrow(grid)), \(r) {
        vals <- eval(lp$range, c(as.list(grid[r, , drop = FALSE]), as.list(env)))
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

# 一個宣告裡所有 v[...] 的參考：變數名與各位置的索引式
index_refs <- function(e) {
  if (!is.call(e)) return(list())
  if (identical(e[[1]], as.name("["))) {
    inner <- unlist(lapply(as.list(e)[-(1:2)], index_refs), recursive = FALSE)
    return(c(list(list(var = as.character(e[[2]]), idx = as.list(e)[-(1:2)], expr = e)), inner))
  }
  unlist(lapply(as.list(e)[-1], index_refs), recursive = FALSE)
}

# 主函數：BUGS 程式碼（語法樹）加資料 → 中介表示
bugs_ir <- function(code, data) {
  env <- list2env(data, parent = baseenv())
  flat <- flatten_code(code)
  decls <- lapply(seq_along(flat), \(k) read_decl(flat[[k]], k, env))
  vars <- var_table(decls, data)
  decls <- lapply(decls, add_kind, vars = vars)
  list(decls = decls, vars = vars, order = decl_order(decls))
}

read_decl <- function(item, k, env) {
  st <- item$stmt
  op <- as.character(st[[1]])
  if (!op %in% c("~", "<-")) stop("spike: not a declaration: ", deparse(st), call. = FALSE)
  lhs <- st[[2]]
  rhs <- st[[3]]
  link <- NA_character_
  if (op == "<-" && is.call(lhs) && as.character(lhs[[1]]) %in% names(link_table)) {
    link <- as.character(lhs[[1]])
    lhs <- lhs[[2]]
  }
  target_var <- if (is.call(lhs)) as.character(lhs[[2]]) else as.character(lhs)
  target_idx <- if (is.call(lhs)) as.list(lhs)[-(1:2)] else list()
  dist <- if (op == "~") standardize_dist(rhs) else NULL
  rhs_exprs <- if (op == "~") dist$args else list(value = rhs)
  grid <- loop_grid(item$loops, env)
  # 索引對照表：每個 v[...] 參考在迴圈格點上向量化求值一次
  refs <- c(list(list(var = target_var, idx = target_idx, expr = lhs)),
    unlist(lapply(rhs_exprs, index_refs), recursive = FALSE))
  refs <- lapply(refs, \(r) {
    r$cols <- lapply(r$idx, \(ix) {
      v <- eval(ix, c(as.list(grid), as.list(env)))
      as.integer(rep_len(v, max(1, nrow(grid))))
    })
    r
  })
  if (any(vapply(refs, \(r) r$var == target_var, logical(1))[-1])) {
    stop("spike: recursive declarations are not handled yet: ", deparse(st), call. = FALSE)
  }
  list(id = k, op = op, target = target_var, link = link, dist = dist$dist, args = rhs_exprs,
    loop_vars = vapply(item$loops, `[[`, character(1), "var"), n_rows = max(1, nrow(grid)),
    grid = grid, refs = refs, uses = setdiff(unique(unlist(lapply(rhs_exprs, all.vars))),
      vapply(item$loops, `[[`, character(1), "var")), text = paste(deparse(st), collapse = " "))
}

# 變數表：資料或未知；未知數的維度由左邊索引的最大值推出
var_table <- function(decls, data) {
  lhs_vars <- unique(vapply(decls, `[[`, character(1), "target"))
  all_vars <- unique(c(lhs_vars, unlist(lapply(decls, `[[`, "uses"))))
  rows <- lapply(all_vars, \(v) {
    is_data <- v %in% names(data)
    dims <- if (is_data) {
      d <- dim(data[[v]])
      if (is.null(d)) length(data[[v]]) else d
    } else {
      cols <- unlist(lapply(decls, \(d) Filter(\(r) r$var == v, d$refs)), recursive = FALSE)
      cols <- lapply(cols, `[[`, "cols")
      if (length(cols) == 0 || length(cols[[1]]) == 0) 1L else {
        n_axis <- length(cols[[1]])
        vapply(seq_len(n_axis), \(a) max(unlist(lapply(cols, \(cc) cc[[a]]))), integer(1))
      }
    }
    list(name = v, data = is_data, dims = as.integer(dims))
  })
  stats::setNames(rows, all_vars)
}

# 宣告種類：先驗（未知數 ~）、概似（資料 ~）、決定性（<-）
add_kind <- function(d, vars) {
  d$kind <- if (d$op == "<-") "det" else if (vars[[d$target]]$data) "lik" else "prior"
  d
}

# 宣告層的拓撲順序：決定性宣告依彼此的相依排序，隨機宣告放在最後（它們只讀值）
decl_order <- function(decls) {
  det <- Filter(\(d) d$kind == "det", decls)
  det_target <- vapply(det, `[[`, character(1), "target")
  done <- character()
  ordered <- integer()
  remaining <- det
  while (length(remaining) > 0) {
    ready <- vapply(remaining, \(d) all(!d$uses %in% setdiff(det_target, done)), logical(1))
    if (!any(ready)) stop("spike: cycle among deterministic declarations", call. = FALSE)
    ordered <- c(ordered, vapply(remaining[ready], `[[`, integer(1), "id"))
    done <- c(done, vapply(remaining[ready], `[[`, character(1), "target"))
    remaining <- remaining[!ready]
  }
  stoch <- vapply(Filter(\(d) d$kind != "det", decls), `[[`, integer(1), "id")
  c(ordered, stoch)
}

# 摘要：每個宣告一列，給人看的中介表示
ir_summary <- function(ir) {
  do.call(rbind, lapply(ir$decls, \(d) data.frame(id = d$id, kind = d$kind, target = d$target,
    dist = if (is.null(d$dist)) NA else d$dist, link = d$link, rows = d$n_rows,
    loops = paste(d$loop_vars, collapse = ","), uses = paste(d$uses, collapse = ","))))
}
