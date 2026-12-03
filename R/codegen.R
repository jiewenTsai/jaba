# 程式產生：nimble 的宣告（declInfo）→ 向量化的 RTMB 程式文字

# 式子裡有沒有範圍索引（1:K）或非逐元素函數
expr_vectorizable <- function(e) {
  if (!is.call(e)) return(TRUE)
  fn <- as.character(e[[1]])
  if (fn == "[") {
    idx <- as.list(e)[-(1:2)]
    has_range <- any(vapply(idx, \(i) is.call(i) && identical(i[[1]], as.name(":")), logical(1)))
    if (has_range) return(FALSE)
    return(all(vapply(as.list(e)[-1], expr_vectorizable, logical(1))))
  }
  if (!fn %in% elementwise_fns) return(FALSE)
  all(vapply(as.list(e)[-1], expr_vectorizable, logical(1)))
}

# 把索引變數換成向量常數，二維以上的索引改成 cbind 矩陣索引
vectorize_expr <- function(e, sub) {
  if (is.name(e)) {
    nm <- as.character(e)
    if (nm %in% names(sub)) return(sub[[nm]])
    return(e)
  }
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("["))) {
    var <- e[[2]]
    idx <- lapply(as.list(e)[-(1:2)], vectorize_expr, sub = sub)
    if (length(idx) == 1) return(as.call(c(list(as.name("["), var), idx)))
    return(as.call(list(as.name("["), var, as.call(c(list(as.name("cbind")), idx)))))
  }
  as.call(c(list(e[[1]]), lapply(as.list(e)[-1], vectorize_expr, sub = sub)))
}

# 強連通分量（Tarjan），回傳依拓撲順序排好的分量清單
scc_topo <- function(n, from, to) {
  adj <- split(to, factor(from, levels = seq_len(n)))
  index <- integer(n)
  low <- integer(n)
  on_stack <- logical(n)
  stack <- integer(0)
  counter <- 0L
  comps <- list()
  strong <- function(v) {
    counter <<- counter + 1L
    index[v] <<- counter
    low[v] <<- counter
    stack <<- c(stack, v)
    on_stack[v] <<- TRUE
    for (w in adj[[v]]) {
      if (index[w] == 0L) {
        strong(w)
        low[v] <<- min(low[v], low[w])
      } else if (on_stack[w]) {
        low[v] <<- min(low[v], index[w])
      }
    }
    if (low[v] == index[v]) {
      comp <- integer(0)
      repeat {
        w <- stack[length(stack)]
        stack <<- stack[-length(stack)]
        on_stack[w] <<- FALSE
        comp <- c(comp, w)
        if (w == v) break
      }
      comps[[length(comps) + 1]] <<- comp
    }
  }
  for (v in seq_len(n)) if (index[v] == 0L) strong(v)
  rev(comps)
}

# 宣告實際展開的索引變數名稱（lifted 純量節點會繼承迴圈情境，但沒有展開的索引）
decl_index_names <- function(d) {
  um <- d$unrolledIndicesMatrix
  if (NCOL(um) == 0 || NROW(um) == 0) return(character(0))
  nm <- vapply(d$indexVariableExprs, deparse, character(1))
  if (!is.null(colnames(um))) return(intersect(nm, colnames(um)))
  nm[seq_len(min(length(nm), ncol(um)))]
}
index_col <- function(d, ix) {
  um <- d$unrolledIndicesMatrix
  if (!is.null(colnames(um))) return(match(ix, colnames(um)))
  match(ix, decl_index_names(d))
}

# ---- dcat 向量化：x 是資料、prob 是 v[..., a:b]（恰好一個範圍索引）----
# log p(x) = log v[..., x] − log Σ_k v[..., k]；向量化後是一行，不再逐列
# sum_one = TRUE：使用者保證機率已加總為 1，省掉正規化，只剩 log v[..., x]
dcat_vec_dens <- function(d, value, cenv, sum_one = FALSE) {
  prob <- as.list(value)[["prob"]]
  if (!is.call(prob) || !identical(prob[[1]], as.name("["))) return(NULL)
  idx <- as.list(prob)[-(1:2)]
  is_range <- vapply(idx, \(i) is.call(i) && identical(i[[1]], as.name(":")), logical(1))
  if (sum(is_range) != 1) return(NULL)
  pos <- which(is_range)
  rng <- tryCatch(eval(idx[[pos]], cenv), error = \(e) NULL)
  if (is.null(rng)) return(NULL)
  if (!all(vapply(idx[-pos], expr_vectorizable, logical(1)))) return(NULL)
  pick <- function(i_expr) {
    idx_k <- idx
    idx_k[[pos]] <- i_expr
    as.call(c(list(as.name("["), prob[[2]]), idx_k))
  }
  offset <- rng[1] - 1
  x_pos <- if (offset == 0) d$targetExpr else call("+", offset, d$targetExpr)
  p_x <- pick(x_pos)
  if (sum_one) return(call("log", p_x))
  p_sum <- Reduce(\(a, b) call("+", a, b), lapply(rng, \(k) pick(as.integer(k))))
  call("-", call("log", p_x), call("log", p_sum))
}

# ---- 多變量常態逐列宣告的分組 ----
# y[i, 1:J] ~ dmnorm(mu[grp[i], 1:J], cholesky = U[grp[i], 1:J, 1:J], ...)：
# 把每列參數式子裡的索引代入列值並求值（只含常數、資料與索引變數才行），
# 參數式子相同的列合成一組，一組只做一次分解，x 用矩陣一次算完
eval_index_expr <- function(e, env) {
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("["))) {
    idx <- lapply(as.list(e)[-(1:2)], \(ix) {
      vars <- all.vars(ix)
      if (".kz" %in% vars) {
        if (!identical(vars, ".kz")) stop("index mixes .kz and row values")
        return(ix)
      }
      v <- eval(ix, env)
      if (!is.numeric(v) || anyNA(v)) stop("index is not constant")
      v <- as.integer(v)
      if (length(v) == 1) return(v)
      if (all(diff(v) == 1)) return(call(":", v[1], v[length(v)]))
      as.call(c(list(as.name("c")), as.list(v)))
    })
    return(as.call(c(list(as.name("["), e[[2]]), idx)))
  }
  as.call(c(list(e[[1]]), lapply(as.list(e)[-1], eval_index_expr, env = env)))
}

mvn_group_plan <- function(d, value, gids, mp, cenv) {
  if (!identical(d$distributionName, "dmnorm")) return(NULL)
  x <- d$targetExpr
  if (!is.call(x) || !identical(x[[1]], as.name("["))) return(NULL)
  args <- as.list(value)[-1]
  drop <- names(args) %in% c("lower_", "upper_") | startsWith(names(args), ".")
  args <- args[!drop]
  idx_names <- decl_index_names(d)
  rows <- mp$graphID_2_unrolledIndicesMatrixRow[gids]
  plan <- tryCatch({
    lapply(seq_along(gids), \(r) {
      env <- new.env(parent = cenv)
      for (ix in idx_names) assign(ix, d$unrolledIndicesMatrix[rows[r], index_col(d, ix)], envir = env)
      arg_r <- lapply(args, eval_index_expr, env = env)
      x_idx <- lapply(as.list(x)[-(1:2)], \(ix) as.integer(eval(ix, env)))
      list(key = paste(deparse(arg_r, width.cutoff = 500), collapse = ""), args = arg_r, x_idx = x_idx)
    })
  }, error = \(e) NULL)
  if (is.null(plan)) return(NULL)
  keys <- vapply(plan, \(p) p$key, character(1))
  # 幾乎每列都不同（例如 nimble 把 chol(Sig[c[i], , ]) 提升成逐列節點）就不分組
  if (length(unique(keys)) > length(keys) / 2) return(NULL)
  x_len <- vapply(plan[[1]]$x_idx, length, integer(1))
  if (sum(x_len > 1) != 1) return(NULL)
  list(keys = keys, plan = plan, var = x[[2]], dim_x = max(x_len))
}

# ---- 提升的 chol 節點換回原矩陣 ----
# nimble 把 dmnorm(cov = X)、dwish(S = X) 的 X 提升成 lifted_chol[...] <- chol(X)，密度再由 Cholesky 重組 X；
# 參數剛好是某個提升節點的左邊時，改成 mat = X，跳過帶子上的 Cholesky（提升節點變成死碼，錄帶最佳化會刪掉）
lifted_chol_map <- function(decls) {
  out <- list()
  for (d in decls) {
    if (d$type != "determ") next
    v <- d$valueExpr
    if (!is.call(v) || !identical(v[[1]], as.name("chol"))) next
    out[[paste(deparse(d$targetExpr), collapse = "")]] <- v[[2]]
  }
  out
}
# 只以 ilogit(E)／expit(E) 定義的決定性變數 X（nimble 把 dbern(ilogit(eta)) 拆出的 lifted 節點，
# 或使用者寫的 p[i] <- ilogit(eta)）：改存 X__logit <- E，用到 X 的地方換成 ilogit(X__logit)。
# 這樣 dbern(prob = X[i]) 會變成 dbern(prob = ilogit(X__logit[i]))，再由 stmt_row 改成 logit 尺度的密度
logit_vars <- function(decls, exclude = character()) {
  tgt <- vapply(decls, \(d) all.vars(d$targetExpr)[1], character(1))
  is_logit <- vapply(decls, \(d) {
    v <- d$valueExpr
    d$type == "determ" && is.call(v) && length(v) == 2 && as.character(v[[1]]) %in% c("ilogit", "expit")
  }, logical(1))
  cand <- unique(tgt[is_logit])
  # 同一個變數若還有其他形式的宣告，就不改
  other <- unique(tgt[!is_logit])
  setdiff(cand, c(other, exclude))
}
logit_name <- function(v) if (length(v) == 0) character() else paste0(v, "__logit")
subst_logit <- function(e, lv) {
  if (length(lv) == 0) return(e)
  if (is.name(e)) {
    nm <- as.character(e)
    if (nm %in% lv) return(call("ilogit", as.name(logit_name(nm))))
    return(e)
  }
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) %in% lv) {
    inner <- e
    inner[[2]] <- as.name(logit_name(as.character(e[[2]])))
    if (length(e) > 2) for (i in 3:length(e)) inner[[i]] <- subst_logit(e[[i]], lv)
    return(call("ilogit", inner))
  }
  for (i in seq_along(e)[-1]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- subst_logit(e[[i]], lv)
  }
  e
}
# 目標 X[...] 改成 X__logit[...]（索引式子照樣改寫）
rename_logit_target <- function(e, lv) {
  if (is.name(e)) return(as.name(logit_name(as.character(e))))
  out <- e
  out[[2]] <- as.name(logit_name(as.character(e[[2]])))
  if (length(e) > 2) for (i in 3:length(e)) out[[i]] <- subst_logit(e[[i]], lv)
  out
}

subst_lifted_chol <- function(value, chol_map) {
  if (length(chol_map) == 0 || !is.call(value)) return(value)
  args <- as.list(value)
  if (!"cholesky" %in% names(args)) return(value)
  key <- paste(deparse(args$cholesky), collapse = "")
  if (is.null(chol_map[[key]])) return(value)
  names(args)[names(args) == "cholesky"] <- "mat"
  args$mat <- chol_map[[key]]
  as.call(args)
}

# ---- 離散索引節點的邊際化（marginalize = "z"）----
# 寫法：z[i] ~ dcat(prob[1:K]) 或 dcat(prob[i, 1:K])，下游用 z[i] 當索引（例如 lp[z[i], j]）。
# 做法：對 k = 1..K，把式子裡的 z[...] 換成常數 k，算出每組 i 的 log p(z_i = k) + Σ log p(子節點 | z_i = k)，
#       再用 logspace_add 對 k 加總，成本是 K 倍（不是 Lagrange 多項式寫法的 K² 倍）。
# 組別：從 z[i] 沿圖往下標記，經過決定性節點繼續傳，遇到隨機節點就停；一個節點收到兩個不同組別就報錯。

# 把式子裡的 z[...] 換成 .kz
subst_marg <- function(e, z) {
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("[")) && identical(e[[2]], as.name(z))) return(as.name(".kz"))
  as.call(c(list(e[[1]]), lapply(as.list(e)[-1], subst_marg, z = z)))
}

# 把式子裡的範圍索引 a:b 換成 .kz（dcat 的 prob[1:K] → prob[.kz]）
subst_range <- function(e) {
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name(":"))) return(as.name(".kz"))
  as.call(c(list(e[[1]]), lapply(as.list(e)[-1], subst_range)))
}

marg_setup <- function(m, mp, decls, z) {
  z_nodes <- m$expandNodeNames(z)
  z_gid <- m$modelDef$nodeName2GraphIDs(z_nodes)
  z_decl <- unique(mp$graphID_2_declID[z_gid])
  if (length(z_decl) != 1) stop("marginalize: ", z, " must come from a single declaration")
  dz <- decls[[z_decl]]
  if (!identical(dz$distributionName, "dcat")) stop("marginalize: ", z, " must be dcat()")
  n_class <- length(m$getParam(z_nodes[1], "prob"))
  # 組別編號 = z 宣告的展開列順序
  z_row <- mp$graphID_2_unrolledIndicesMatrixRow[z_gid]
  z_gid <- z_gid[order(z_row)]
  n_gid <- length(mp$types)
  label <- rep(NA_integer_, n_gid)
  label[z_gid] <- seq_along(z_gid)
  ord <- order(mp$edgesFrom)
  vf <- mp$edgesFrom[ord]
  vt <- mp$edgesTo[ord]
  is_stoch <- mp$types == "stoch"
  for (e in seq_along(vf)) {
    a <- vf[e]
    if (is.na(label[a])) next
    if (is_stoch[a] && !(a %in% z_gid)) next
    b <- vt[e]
    if (!is.na(label[b]) && label[b] != label[a]) {
      stop("marginalize: node ", mp$graphID_2_nodeName[b], " depends on more than one ", z, "[i]")
    }
    label[b] <- label[a]
  }
  labeled <- which(!is.na(label))
  block_decl <- setdiff(unique(mp$graphID_2_declID[labeled]), c(0, z_decl))
  for (k in block_decl) {
    d <- decls[[k]]
    if (d$type == "stoch" && anyNA(label[d$graphIDs])) {
      stop("marginalize: declaration mixes rows with and without ", z, ": ", deparse(d$code)[1])
    }
  }
  list(z = z, z_decl = z_decl, z_gid = z_gid, n_class = n_class, n_grp = length(z_gid), label = label,
    block_decl = block_decl)
}

# 主函數：介面和 bugs_rtmb() 相同；多回傳產生的程式文字 code_text
# marginalize：dcat 離散索引節點的名稱（目前一次一個），對它精確加總，不列進 fixed／random／sr
