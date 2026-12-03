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
# ---- 連結尺度的決定性變數 ----
# 機率或強度在原尺度上會溢位：ilogit(eta) 在 eta > 37 時等於 1，exp(eta) 在 |eta| > 709 時是 Inf 或 0，
# 接著 log(1 - p)、log(lambda)、Inf / Inf 變成 -Inf 或 NaN，sr 的格點加總再把它變成 NaN。
# 所以這些變數改存連結尺度，用到的地方換成反函數，密度再直接吃連結尺度（見 stmt_row）：
# - logit 類：只以 ilogit(E)／expit(E) 定義（含 nimble 的 lifted 節點與 logit(p) <- eta）→ X__logit <- E
# - log 類：只以 exp(E) 或正的常數定義（含 log(lambda) <- eta）→ X__log <- E（常數 c 存 log(c)）；
#   以及 softmax：只以 X[...] / sum(X[...範圍]) 定義、X 是 log 類 → P__log <- X__log[...] - .lse(X__log[...範圍])
# 回傳具名向量：名稱是變數，值是 "logit" 或 "log"
link_vars <- function(decls, exclude = character()) {
  tgt <- vapply(decls, \(d) all.vars(d$targetExpr)[1], character(1))
  is_determ <- vapply(decls, \(d) d$type == "determ", logical(1))
  unary <- function(v, funs) is.call(v) && length(v) == 2 && as.character(v[[1]]) %in% funs
  # 某變數的所有宣告都滿足 ok，而且至少一個滿足 need（排除只有常數的變數）
  all_decls <- function(ok, need = ok) {
    good <- vapply(seq_along(decls), \(k) is_determ[k] && ok(decls[[k]]$valueExpr), logical(1))
    must <- vapply(seq_along(decls), \(k) is_determ[k] && need(decls[[k]]$valueExpr), logical(1))
    cand <- unique(tgt[must])
    setdiff(cand, c(unique(tgt[!good]), exclude))
  }
  lv_logit <- all_decls(\(v) unary(v, c("ilogit", "expit")))
  is_pos_const <- function(v) is.numeric(v) && length(v) == 1 && v > 0
  lv_exp <- all_decls(\(v) unary(v, "exp") || is_pos_const(v), \(v) unary(v, "exp"))
  is_softmax <- function(v) {
    if (!is.call(v) || !identical(v[[1]], as.name("/")) || length(v) != 3) return(FALSE)
    num <- v[[2]]
    den <- v[[3]]
    is_x <- function(e) is.call(e) && identical(e[[1]], as.name("[")) && is.name(e[[2]]) &&
      as.character(e[[2]]) %in% lv_exp
    is_x(num) && unary(den, "sum") && is_x(den[[2]]) && identical(num[[2]], den[[2]][[2]])
  }
  lv_softmax <- all_decls(is_softmax)
  out <- c(setNames(rep("logit", length(lv_logit)), lv_logit), setNames(rep("log", length(lv_exp)), lv_exp),
    setNames(rep("log", length(lv_softmax)), lv_softmax))
  out[!duplicated(names(out))]
}
link_name <- function(v, lv) {
  if (length(v) == 0) return(character())
  paste0(v, "__", lv[v])
}
link_inverse <- function(kind) if (kind == "logit") "ilogit" else "exp"
subst_link <- function(e, lv) {
  if (length(lv) == 0) return(e)
  if (is.name(e)) {
    nm <- as.character(e)
    if (nm %in% names(lv)) return(call(link_inverse(lv[[nm]]), as.name(link_name(nm, lv))))
    return(e)
  }
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) %in% names(lv)) {
    nm <- as.character(e[[2]])
    return(call(link_inverse(lv[[nm]]), rename_link_target(e, lv)))
  }
  for (i in seq_along(e)[-1]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- subst_link(e[[i]], lv)
  }
  e
}
# 目標 X[...] 改成 X__logit[...] 或 X__log[...]（索引式子照樣改寫）
rename_link_target <- function(e, lv) {
  if (is.name(e)) return(as.name(link_name(as.character(e), lv)))
  out <- e
  out[[2]] <- as.name(link_name(as.character(e[[2]]), lv))
  if (length(e) > 2) for (i in 3:length(e)) out[[i]] <- subst_link(e[[i]], lv)
  out
}
# 連結尺度變數的定義式：ilogit(E) 或 exp(E) → E；常數 c → log(c)；softmax → X__log[k] - .lse(X__log[範圍])
link_value <- function(value, lv) {
  if (is.numeric(value)) return(log(value))
  if (identical(value[[1]], as.name("/"))) {
    num <- rename_link_target(value[[2]], lv)
    den <- rename_link_target(value[[3]][[2]], lv)
    return(call("-", num, call(".lse", den)))
  }
  subst_link(value[[2]], lv)
}
# log(exp(E)) → E：dcat 的 log(prob[y]) 遇到 softmax 變數時不必先取 exp 再取 log（避免 log(0)）
simplify_log_exp <- function(e) {
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- simplify_log_exp(e[[i]])
  }
  if (identical(e[[1]], as.name("log")) && length(e) == 2 && is.call(e[[2]]) &&
      identical(e[[2]][[1]], as.name("exp")) && length(e[[2]]) == 2) {
    return(e[[2]][[2]])
  }
  e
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
