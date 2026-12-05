# 程式產生：中介表示的宣告（R/ir.R）→ 向量化的 RTMB 程式文字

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
# 常數範圍的加總展開成逐項：sum(X[p, i, 1:4]) → X[p, i, 1] + ... + X[p, i, 4]，
# .lse(X[p, i, 1:4]) → .lse_n(X[p, i, 1], ..., X[p, i, 4])，prod(pow(a[i, 1:K], Q[j, 1:K])) → 逐項相乘，
# inprod(a[1:K], b[1:K]) → 逐項乘積的和。展開後就能向量化（每項是一個 cbind 索引）。
# 引數裡的範圍都要能在常數環境 env 算出（例如 1:4、1:K），而且長度相同；含迴圈索引（1:K[i]）的不展開
expand_ranges <- function(e, env) {
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- expand_ranges(e[[i]], env)
  }
  fn <- as.character(e[[1]])[1]
  if (fn == "inprod" && length(e) == 3) {
    e <- call("sum", call("*", e[[2]], e[[3]]))
    fn <- "sum"
  }
  if (!fn %in% c("sum", "prod", ".lse") || length(e) != 2) return(e)
  arg <- e[[2]]
  ranges <- list()
  multi_range <- FALSE
  is_range <- function(x) is.call(x) && identical(x[[1]], as.name(":"))
  collect <- function(x) {
    if (!is.call(x)) return(invisible())
    if (is_range(x)) {
      ranges[[length(ranges) + 1]] <<- x
      return(invisible())
    }
    # 同一個索引裡有兩個範圍（W[1:2, 1:2]）是外積，不是逐項配對：不展開，交給逐列迴圈
    if (identical(x[[1]], as.name("[")) && sum(vapply(as.list(x)[-(1:2)], is_range, logical(1))) > 1) {
      multi_range <<- TRUE
    }
    for (a in call_args(x)) collect(a)
  }
  collect(arg)
  if (length(ranges) == 0 || multi_range) return(e)
  # 不同的範圍式子（a[1:K] * b[1:J]）也不展開
  if (length(unique(vapply(ranges, \(r) paste(deparse(r), collapse = ""), character(1)))) > 1) return(e)
  vals <- lapply(ranges, \(r) tryCatch(eval(r, env), error = function(err) NULL))
  ok <- all(vapply(vals, \(v) is.numeric(v) && length(v) > 0 && length(v) <= 200, logical(1)))
  if (!ok || !all(vapply(vals, \(v) identical(as.numeric(v), as.numeric(vals[[1]])), logical(1)))) return(e)
  replace_range <- function(x, v) {
    if (!is.call(x)) return(x)
    if (identical(x[[1]], as.name(":"))) return(as.integer(v))
    as.call(c(list(x[[1]]), lapply(as.list(x)[-1], replace_range, v = v)))
  }
  terms <- lapply(vals[[1]], \(v) replace_range(arg, v))
  if (fn == ".lse") return(as.call(c(list(as.name(".lse_n")), terms)))
  op <- if (fn == "sum") "+" else "*"
  Reduce(\(acc, t) call(op, acc, t), terms[-1], terms[[1]])
}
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

# IR 宣告的迴圈索引名稱與它在格點（d$grid）裡的欄
decl_index_names <- function(d) d$index_names
index_col <- function(d, ix) match(ix, colnames(d$grid))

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
  if (sum_one) return(log_pos_call(p_x))
  p_sum <- Reduce(\(a, b) call("+", a, b), lapply(rng, \(k) pick(as.integer(k))))
  call("-", log_pos_call(p_x), call("log", p_sum))
}

# log(p) 的平滑正值版：log((p + sqrt(p^2 + 1e-30)) / 2)。p ≥ 1e-12 時和 log(p) 相同到 1e-6 的相對誤差以內；
# 累積機率相減（序位類別）在求積點很遠時會得到 0 或 -1e-17，log 會是 -Inf 或 NaN，整個目標函數跟著壞
log_pos_call <- function(p) {
  call("log", call("*", 0.5, call("+", p, call("sqrt", call("+", call("*", p, p), 1e-30)))))
}

# ---- 序位、部分給分、類別 logit 的向量化：向量引數拆成每欄一個引數 ----
# y[i] ~ dordlogit(eta[i], cut[item[i], 1:K]) → .d_dordlogit_cols(y[i], eta[i], cut[item[i], 1], ..., cut[item[i], K])
# 向量引數可以是式子（kappa[item[i], 1:K] / s[g[i]]、a[item[i], 1:K] * theta[p[i]] + c[item[i], 1:K]）：
# 式子裡每個範圍索引換成它的第 k 個值。範圍要能用常數算出，長度一致
vec_cols_args <- list(
  dordlogit = list(scalar = "eta", vec = "cut"),
  dordprobit = list(scalar = "eta", vec = "cut"),
  dpcm = list(scalar = c("eta", "disc"), vec = "cut"),
  dtppcm = list(scalar = "eta", vec = c("cut", "disc")),
  dcatlogit = list(scalar = character(), vec = "z")
)

split_cols <- function(e, cenv) {
  lens <- integer()
  walk <- function(x, k) {
    if (!is.call(x)) return(x)
    if (identical(x[[1]], as.name("["))) {
      for (p in seq_along(x)[-(1:2)]) {
        ix <- x[[p]]
        if (is.call(ix) && identical(ix[[1]], as.name(":"))) {
          r <- eval(ix, cenv)
          lens <<- c(lens, length(r))
          if (!is.null(k)) x[[p]] <- as.integer(r[k])
        } else if (!identical(ix, quote(expr = ))) {
          x[[p]] <- walk(ix, k)
        }
      }
      return(x)
    }
    for (p in seq_along(x)[-1]) x[[p]] <- walk(x[[p]], k)
    x
  }
  ok <- tryCatch({
    walk(e, NULL)
    TRUE
  }, error = \(err) FALSE)
  if (!ok || length(lens) == 0 || length(unique(lens)) != 1) return(NULL)
  lapply(seq_len(lens[1]), \(k) walk(e, k))
}

ordlogit_vec_dens <- function(d, value, cenv) {
  spec <- vec_cols_args[[d$distributionName]]
  args <- as.list(value)[-1]
  cols <- list()
  for (nm in spec$vec) {
    if (is.null(args[[nm]])) return(NULL)
    sp <- split_cols(args[[nm]], cenv)
    if (is.null(sp)) return(NULL)
    cols <- c(cols, sp)
  }
  scal <- args[intersect(spec$scalar, names(args))]
  dens_name <- paste0(".d_", d$distributionName, "_cols")
  as.call(c(list(as.name(dens_name), x = d$targetExpr), scal, unname(cols)))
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

mvn_group_plan <- function(d, value, rows, cenv) {
  if (!identical(d$distributionName, "dmnorm")) return(NULL)
  x <- d$targetExpr
  if (!is.call(x) || !identical(x[[1]], as.name("["))) return(NULL)
  args <- as.list(value)[-1]
  drop <- names(args) %in% c("lower_", "upper_") | startsWith(names(args), ".")
  args <- args[!drop]
  idx_names <- decl_index_names(d)
  plan <- tryCatch({
    lapply(seq_along(rows), \(r) {
      env <- new.env(parent = cenv)
      for (ix in idx_names) assign(ix, d$grid[rows[r], index_col(d, ix)], envir = env)
      arg_r <- lapply(args, eval_index_expr, env = env)
      x_idx <- lapply(as.list(x)[-(1:2)], \(ix) as.integer(eval(ix, env)))
      list(key = paste(deparse(arg_r, width.cutoff = 500), collapse = ""), args = arg_r, x_idx = x_idx)
    })
  }, error = \(e) NULL)
  if (is.null(plan)) return(NULL)
  keys <- vapply(plan, \(p) p$key, character(1))
  # 幾乎每列都不同（例如 chol(Sig[c[i], , ]) 提升成逐列節點）就不分組
  if (length(unique(keys)) > length(keys) / 2) return(NULL)
  x_len <- vapply(plan[[1]]$x_idx, length, integer(1))
  if (sum(x_len > 1) != 1) return(NULL)
  list(keys = keys, plan = plan, var = x[[2]], dim_x = max(x_len))
}

# ---- 提升的 chol 節點換回原矩陣 ----
# ir_lift_mv() 把 dmnorm(cov = X)、dwish(S = X) 的 X 提升成 lifted_chol[...] <- chol(X)，密度再由 Cholesky 重組 X；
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
# - logit 類：只以 ilogit(E)／expit(E) 定義（含 logit(p) <- eta）→ X__logit <- E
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
  lv_logit <- all_decls(\(v) unary(normalize_logistic(v), c("ilogit", "expit")))
  lv_probit <- all_decls(\(v) unary(v, c("phi", "iprobit")))
  lv_cloglog <- all_decls(\(v) unary(v, "icloglog"))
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
  out <- c(setNames(rep("logit", length(lv_logit)), lv_logit), setNames(rep("probit", length(lv_probit)), lv_probit),
    setNames(rep("cloglog", length(lv_cloglog)), lv_cloglog), setNames(rep("log", length(lv_exp)), lv_exp),
    setNames(rep("log", length(lv_softmax)), lv_softmax))
  out[!duplicated(names(out))]
}
link_name <- function(v, lv) {
  if (length(v) == 0) return(character())
  paste0(v, "__", lv[v])
}
link_inverse <- function(kind) {
  switch(kind, logit = "ilogit", probit = "phi", cloglog = "icloglog", log = "exp")
}
# 機率的反連結 → 連結種類（dbern/dbin 改寫成 dbern_<種類>，見 build.R 的 stmt_row）
prob_link_kind <- function(e) {
  if (!is.call(e) || length(e) != 2) return(NA_character_)
  f <- as.character(e[[1]])
  if (f %in% c("ilogit", "expit")) return("logit")
  if (f %in% c("phi", "iprobit")) return("probit")
  if (f == "icloglog") return("cloglog")
  NA_character_
}
# 手寫的 logistic 改成 ilogit，才能走 logit 尺度：
#   1 / (1 + exp(-E)) → ilogit(E)；1 / (1 + exp(E)) → ilogit(-E)；exp(E) / (1 + exp(E)) → ilogit(E)
normalize_logistic <- function(e) {
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1]) {
    if (!is.null(e[[i]]) && !identical(e[[i]], quote(expr = ))) e[[i]] <- normalize_logistic(e[[i]])
  }
  strip <- function(x) {
    while (is.call(x) && identical(x[[1]], as.name("(")) && length(x) == 2) x <- x[[2]]
    x
  }
  is_one <- function(x) is.numeric(x) && length(x) == 1 && x == 1
  is_exp <- function(x) is.call(x) && identical(x[[1]], as.name("exp")) && length(x) == 2
  # 1 + exp(A) 或 exp(A) + 1 → A；否則 NULL
  one_plus_exp <- function(x) {
    x <- strip(x)
    if (!is.call(x) || !identical(x[[1]], as.name("+")) || length(x) != 3) return(NULL)
    a <- strip(x[[2]])
    b <- strip(x[[3]])
    if (is_one(a) && is_exp(b)) return(b[[2]])
    if (is_one(b) && is_exp(a)) return(a[[2]])
    NULL
  }
  if (!identical(e[[1]], as.name("/")) || length(e) != 3) return(e)
  num <- strip(e[[2]])
  arg <- one_plus_exp(e[[3]])
  if (is.null(arg)) return(e)
  arg <- strip(arg)
  if (is_one(num)) {
    is_neg <- is.call(arg) && identical(arg[[1]], as.name("-")) && length(arg) == 2
    return(if (is_neg) call("ilogit", arg[[2]]) else call("ilogit", call("-", arg)))
  }
  if (is_exp(num) && identical(strip(num[[2]]), arg)) return(call("ilogit", arg))
  e
}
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
# 連結尺度變數的定義式：ilogit(E)、phi(E)、icloglog(E) 或 exp(E) → E；常數 c → log(c)；
# softmax → X__log[k] - .lse(X__log[範圍])
link_value <- function(value, lv) {
  if (is.numeric(value)) return(log(value))
  value <- normalize_logistic(value)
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
  # log_pos_call(exp(E))：exp 一定是正的，平滑不需要，直接是 E
  inner <- log_pos_arg(e)
  if (!is.null(inner) && is.call(inner) && identical(inner[[1]], as.name("exp")) && length(inner) == 2) {
    return(inner[[2]])
  }
  e
}

# log((p + sqrt(p * p + c)) * 0.5) 的 p（log_pos_call() 的形狀），否則 NULL
log_pos_arg <- function(e) {
  if (!is.call(e) || !identical(e[[1]], as.name("log")) || length(e) != 2) return(NULL)
  m <- e[[2]]
  if (!is.call(m) || !identical(m[[1]], as.name("*")) || !identical(m[[2]], 0.5)) return(NULL)
  s <- m[[3]]
  if (!is.call(s) || !identical(s[[1]], as.name("+")) || length(s) != 3) return(NULL)
  sq <- s[[3]]
  if (!is.call(sq) || !identical(sq[[1]], as.name("sqrt"))) return(NULL)
  s[[2]]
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

# 把式子裡的 z[...] 換成 .kz。多屬性（mz$multi）時 z[i, k] 換成狀態表的 .zA[.kz, k]：
# 第 .kz 個聯合狀態下，第 k 個屬性的值
subst_marg <- function(e, mz) {
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("[")) && identical(e[[2]], as.name(mz$z))) {
    if (!isTRUE(mz$multi)) return(as.name(".kz"))
    k_expr <- if (length(e) == 3) 1L else subst_marg(e[[4]], mz)
    return(call("[", as.name(".zA"), as.name(".kz"), k_expr))
  }
  as.call(c(list(e[[1]]), lapply(as.list(e)[-1], subst_marg, mz = mz)))
}

# 式子裡第一個常數範圍 a:b 的長度（沒有時 NA）
range_length <- function(e) {
  if (!is.call(e)) return(NA_integer_)
  if (identical(e[[1]], as.name(":")) && is.numeric(e[[2]]) && is.numeric(e[[3]])) {
    return(as.integer(e[[3]] - e[[2]] + 1))
  }
  for (k in seq_along(e)[-1]) {
    r <- range_length(e[[k]])
    if (!is.na(r)) return(r)
  }
  NA_integer_
}

# 把式子裡的範圍索引 a:b 換成 .kz（dcat 的 prob[1:K] → prob[.kz]）
subst_range <- function(e) {
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name(":"))) return(as.name(".kz"))
  as.call(c(list(e[[1]]), lapply(as.list(e)[-1], subst_range)))
}

marg_setup <- function(ir, z) {
  decls <- ir$decls
  z_gid <- ir_var_rows(ir, z)
  z_decl <- unique(ir$row_decl[z_gid])
  if (length(z_decl) != 1) stop("marginalize: ", z, " must come from a single declaration")
  dz <- decls[[z_decl]]
  multi <- identical(dz$distributionName, "dbern")
  # dcatlogit：類別的 logit（潛在類別迴歸，類別機率隨共變數變）
  if (!multi && !dz$distributionName %in% c("dcat", "dcatlogit")) {
    stop("marginalize: ", z, " must be dcat() or dcatlogit() (one class per unit) or dbern() (several binary ",
      "attributes per unit)")
  }
  # 組別編號 = z 宣告的展開列順序（列編號已依列順序排好）
  z_row <- z_gid - ir$gid0[z_decl]
  n_gid <- ir_n_rows(ir)
  label <- rep(NA_integer_, n_gid)
  state_tab <- NULL
  attr_of <- NULL
  if (multi) {
    # 多屬性：z[i, k] ~ dbern(...)，同一個 i 的 K 個屬性一起邊際化，聯合狀態 2^K 個
    # z[i] ~ dbern() 或 z[i, 1] ~ dbern() 是 K = 1（例如零膨脹的結構零），z[i, k] 是 K 個屬性
    tgt <- dz$targetExpr
    one_attr <- is.call(tgt) && is.name(tgt[[3]]) &&
      (length(tgt) == 3 || (length(tgt) == 4 && is.numeric(tgt[[4]]) && tgt[[4]] == 1))
    if (!one_attr && (!is.call(tgt) || length(tgt) != 4 || !is.name(tgt[[3]]) || !is.name(tgt[[4]]))) {
      stop("marginalize: write the attributes as ", z, "[i, k] ~ dbern(...), unit first and attribute second")
    }
    um <- dz$grid[z_row, , drop = FALSE]
    unit_val <- um[, index_col(dz, as.character(tgt[[3]]))]
    attr_of <- if (one_attr) rep(1L, length(unit_val)) else as.integer(um[, index_col(dz, as.character(tgt[[4]]))])
    n_attr <- length(unique(attr_of))
    if (any(table(unit_val) != n_attr) || n_attr > 12) {
      stop("marginalize: every unit needs the same attributes ", z, "[i, 1:K] (K <= 12)")
    }
    if (!identical(sort(unique(attr_of)), seq_len(n_attr))) {
      stop("marginalize: the attribute index of ", z, "[i, k] must run over 1:K")
    }
    label[z_gid] <- match(unit_val, unique(unit_val))
    state_tab <- as.matrix(expand.grid(rep(list(0:1), n_attr)))
    dimnames(state_tab) <- NULL
    n_class <- nrow(state_tab)
  } else {
    # 類別數 = prob（或 logit z）在第一列的長度；算不出來時（參數沒有值）取式子裡的範圍 a:b
    env <- list2env(c(ir$inputs, ir$values), parent = list2env(vec_fun, parent = baseenv()))
    prob <- as.list(dz$valueExpr)[[if (identical(dz$distributionName, "dcatlogit")) "z" else "prob"]]
    n_class <- tryCatch(length(eval(prob, as.list(as.data.frame(dz$grid)[z_row[1], , drop = FALSE]), env)),
      error = function(e) range_length(prob))
    if (is.na(n_class) || n_class < 2) stop("marginalize: cannot tell the number of classes of ", z)
    label[z_gid] <- seq_along(z_gid)
  }
  # 從 z 的列往下標記組別：經過決定性列繼續傳，遇到其他隨機列就停；一列收到兩個不同組別就報錯
  child <- ir_adjacency(ir, "down")
  frontier <- z_gid
  while (length(frontier) > 0) {
    to <- unlist(child[frontier], use.names = FALSE)
    from <- rep(frontier, lengths(child[frontier]))
    la <- label[from]
    n_lab <- tapply(la, to, \(x) length(unique(x)))
    clash <- c(to[!is.na(label[to]) & label[to] != la], as.integer(names(n_lab)[n_lab > 1]))
    if (length(clash) > 0) {
      stop("marginalize: node ", ir_row_name(ir, clash[1]), " depends on more than one ", z, "[i]")
    }
    new <- is.na(label[to])
    label[to[new]] <- la[new]
    fresh <- unique(to[new])
    frontier <- fresh[!ir$row_stoch[fresh]]
  }
  labeled <- which(!is.na(label))
  block_decl <- setdiff(unique(ir$row_decl[labeled]), z_decl)
  for (k in block_decl) {
    d <- decls[[k]]
    if (d$type == "stoch" && anyNA(label[ir_decl_rows(ir, k)])) {
      stop("marginalize: declaration mixes rows with and without ", z, ": ", deparse(d$code)[1])
    }
  }
  list(z = z, z_decl = z_decl, z_gid = z_gid, n_class = n_class, n_grp = length(unique(label[z_gid])),
    label = label, block_decl = block_decl, multi = multi, state_tab = state_tab, attr_of = attr_of)
}

