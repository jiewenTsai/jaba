# 反應組型壓縮（ECM） --------------------------------------------------------------
#
# 一個積分變數、一人一個單位時，資料完全相同的人（同樣的題目、反應、共變數）事後節點權重也相同。
# E 步與目標函數每個組型只要算一次，再乘上組型的人數（mirt、TAM 的作法）。
#
# 作法：
# - 子宣告只留每個組型代表人的列；積分變數的單位改成組型（unit_elems 指到代表人的元素）。
# - ecm_objective() 的目標函數是 sum(人數 × 對數邊際)，交給 CM 步的節點權重也乘上人數。
#   CM 步的每個加總都是「列的量 × 節點權重」，所以不用改，自動帶上次數。
# - 輸出（節點權重、eap、psd）展開回每個人。
#
# 組型的鍵：每一列的反應、讀到的估計變數元素（不含積分變數），以及積分變數設成同一個常數、
# 其他參數取三組值時的對數概似。共變數這類只出現在式子裡的資料由後者分辨。
# 一個人的鍵是他所有列的鍵（排序後）。
# 不在範圍內（不是單一的一維積分變數、子宣告的列不是剛好讀一個單位、沒有可以合併的人）
# 時回傳 NULL，照原本的路徑跑。

collapse_setup <- function(cm, plan, setup) {
  v <- setup$latent
  if (length(v) != 1 || isTRUE(setup$joint) || isTRUE(setup$discrete) || !is.null(setup$bifactor) ||
    !is.null(setup$grid_z) || !is.null(setup$node_array) || isTRUE(setup$prior_varies) ||
    !is.null(setup$unit_elems) || ncol(setup$nodes) != 1) {
    return(NULL)
  }
  N <- length(cm$values[[v]])
  kids <- setup$latent_children
  if (length(kids) == 0) return(NULL)
  decls <- vapply(kids, `[[`, integer(1), "decl")
  ir <- cm$ir
  for (ch in kids) {
    d <- ir$decls[[ch$decl]]
    # 每一列剛好讀一個單位，不經過類別索引，反應不是估計的變數
    if (isTRUE(ch$dynamic) || isTRUE(ch$multi) || anyNA(ch$elem) || d$type != "stoch" ||
      d$target %in% cm$est_vars || !is.null(cm$row_elems[[ch$decl]]) || d$dist %in% c("dmnorm", "ddirch", mat_dists)) {
      return(NULL)
    }
  }
  # 一列讀到積分變數的兩個元素（例如 theta[p] - theta[q]）不處理
  sel <- ir$reads$var == v
  e <- ir$reads$elem[sel]
  u <- unique(ir$reads$row[sel] * (N + 1) + e)
  if (anyDuplicated(u %/% (N + 1))) return(NULL)
  # 其他區塊讀到這些宣告的方式也要是固定的列（類別索引、multi_normal 的平均不處理）
  for (b in plan) {
    for (ch in b$children) if (ch$decl %in% decls && isTRUE(ch$dynamic)) return(NULL)
    for (ch in b$mvn_children) if (ch$decl %in% decls) return(NULL)
  }
  pat <- collapse_patterns(cm, setup, kids, N)
  if (is.null(pat) || pat$n_patterns >= N) return(NULL)
  rep_unit <- pat$rep
  is_rep <- logical(N)
  is_rep[rep_unit] <- TRUE
  cm_c <- cm
  # 列變了，編譯過的式子不能共用
  cm_c$prog <- new.env(parent = emptyenv())
  plan_c <- plan
  for (ch in kids) {
    k <- ch$decl
    keep <- is_rep[ch$elem]
    newpos <- cumsum(keep)
    grid <- ir$decls[[k]]$grid[keep, , drop = FALSE]
    cm_c$ir$decls[[k]]$grid <- grid
    cm_c$ir$decls[[k]]$n_rows <- sum(keep)
    cm_c$grid_cols[[k]] <- as.list(as.data.frame(grid))
    cm_c$elem_of_row[[k]] <- cm$elem_of_row[[k]][keep]
    cm_c$elem_same[k] <- FALSE
    if (length(cm$def_elems[[k]]) == length(keep)) cm_c$def_elems[[k]] <- cm$def_elems[[k]][keep]
    for (w in names(plan_c)) {
      plan_c[[w]]$children <- lapply(plan_c[[w]]$children, \(c) if (c$decl == k) collapse_child(c, keep, newpos) else c)
    }
  }
  setup_c <- setup
  setup_c$n_units <- pat$n_patterns
  setup_c$unit_elems <- matrix(rep_unit)
  # 子宣告每列讀的單位改成組型編號
  setup_c$latent_children <- lapply(plan_c[[v]]$children, \(c) {
    c$elem <- pat$pattern[c$elem]
    c
  })
  setup_c$freq <- pat$freq
  setup_c$pattern <- pat$pattern
  list(cm = cm_c, plan = plan_c, setup = setup_c)
}

# 子宣告的列只留 keep（plan 裡每列的元素、單位，以及一列讀好幾個元素時的列號）
collapse_child <- function(ch, keep, newpos) {
  ch$elem <- ch$elem[keep]
  if (!is.null(ch$unit_row)) ch$unit_row <- ch$unit_row[keep]
  if (!is.null(ch$row)) {
    sel <- keep[ch$row]
    ch$row_elem <- ch$row_elem[sel]
    ch$row <- newpos[ch$row[sel]]
  }
  ch
}

# 每個人的組型：pattern（長度 N，組型編號）、rep（每個組型的代表人）、freq（人數）。
# 鍵全部用整數碼向量化組合，不逐列、逐人呼叫 paste()
collapse_patterns <- function(cm, setup, kids, N) {
  v <- setup$latent
  ir <- cm$ir
  # 三組探測值：起始值與兩組擾動值，積分變數在所有元素都設成同一個常數，
  # 所以讀到哪個單位不影響結果，其他資料不同的列會得到不同的值
  probes <- keep_seed({
    set.seed(20261223)
    lapply(1:3, \(s) {
      vals <- if (s == 1) cm$values else jitter_values(cm, cm$values)
      vals[[v]][] <- c(0.3173, -1.2871, 0.8641)[s]
      vals
    })
  })
  # 子宣告的列讀到的其他估計變數（同一列重複讀到也無妨：相同的式子重複的方式相同）
  rd <- ir$reads
  keep <- rd$var != v & rd$var %in% cm$est_vars & ir$row_decl[rd$row] %in% vapply(kids, `[[`, integer(1), "decl")
  other_row <- rd$row[keep]
  other_decl <- ir$row_decl[other_row]
  other_id <- combine_codes(cbind(match(rd$var[keep], cm$est_vars), rd$elem[keep]))
  unit <- integer()
  code <- numeric()
  offset <- 0
  for (ch in kids) {
    k <- ch$decl
    n_rows <- ir$decls[[k]]$n_rows
    cols <- list(decl_target(cm, k, cm$values))
    for (vals in probes) {
      ll <- tryCatch(decl_loglik(cm, k, vals), error = function(e) NULL)
      if (is.null(ll) || length(ll) != n_rows) return(NULL)
      cols <- c(cols, list(ll))
    }
    # 讀到的其他估計變數元素（例如 a[item]、d[item, 1:L]），每列排序後補 0 成矩陣
    sel <- other_decl == k
    if (any(sel)) {
      M <- ragged_matrix(other_row[sel] - ir$gid0[k], other_id[sel], n_rows)
      cols <- c(cols, lapply(seq_len(ncol(M)), \(j) M[, j]))
    }
    kk <- combine_codes(do.call(cbind, cols))
    # 不同宣告的列不會相同：碼加上位移
    code <- c(code, kk + offset)
    offset <- offset + max(kk, 0)
    unit <- c(unit, ch$elem)
  }
  # 一個人的鍵：他所有列的碼（排序後），列數不同的人補 0
  pattern <- combine_codes(ragged_matrix(unit, code, N))
  P <- max(pattern)
  list(pattern = pattern, rep = match(seq_len(P), pattern), freq = tabulate(pattern, P), n_patterns = P)
}

# 每組（group 是 1..n）的值排序後排成一列，長度不同的補 0（值都 >= 1）
ragged_matrix <- function(group, x, n) {
  o <- order(group, x)
  group <- group[o]
  x <- x[o]
  cnt <- tabulate(group, n)
  M <- matrix(0, n, max(cnt, 1))
  if (length(x) > 0) M[cbind(group, sequence(cnt[cnt > 0]))] <- x
  M
}

# 矩陣每一列（數值，可含 NaN、Inf）完全相同的給同一個碼（1 起算）
combine_codes <- function(M) {
  code <- rep(1, nrow(M))
  for (j in seq_len(ncol(M))) {
    x <- match(M[, j], unique(M[, j]))
    u <- (code - 1) * max(x) + x
    code <- match(u, unique(u))
  }
  code
}
