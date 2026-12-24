# 離散類別區塊：類別潛在變數、Dirichlet 權重、Beta 機率 ----------------------------------
#
# 三種新區塊（LCA、GMM、二元屬性的 CDM 共用）：
# - discrete：先驗是 dcat、dcatlogit 或 dbern 的變數。條件分配直接列舉每個可能值
#   （先驗加上所有子宣告的對數概似），精確抽樣。
# - dirichlet：先驗是 ddirch，每個讀到它的宣告都是 dcat(prob = w)。條件分配是
#   Dirichlet(alpha + 各類別個數)。
# - beta：先驗是沒有截斷的 dbeta，每個讀到它的宣告都是沒有連結函數的 dbern／dbin，
#   而且 prob 就是這個元素本身。條件分配是 Beta(a + Σy, b + Σ(n - y))。
#
# 類別變數出現在索引裡（p[item, cls[person]]、mu[z[i]]）時，一列讀到的元素依目前的類別而定，
# 這種子宣告叫動態子宣告：child$elem 由 child_at() 在目前的值上重算。

# ---- 向量值的分配引數（dcat 的 prob、ddirch 的 alpha）------------------------------------

# 宣告 k 的式子 expr，每一列得到一個向量：回傳 n_rows × K 的矩陣。
# 式子不含索引變數時只算一次
eval_rows_vec <- function(cm, k, expr, values, rows = seq_len(cm$ir$decls[[k]]$n_rows)) {
  d <- cm$ir$decls[[k]]
  env <- eval_env(cm, values)
  if (!any(all.vars(expr) %in% d$index_names)) {
    v <- as.numeric(eval(expr, list(), env))
    return(matrix(v, length(rows), length(v), byrow = TRUE))
  }
  rows <- lapply(rows, \(i) as.numeric(eval(expr, grid_row(cm, k, i), env)))
  do.call(rbind, rows)
}

# 第 i 列的迴圈變數（有名字的 list；grid 是矩陣，直接 as.list() 會掉名字）
grid_row <- function(cm, k, i) lapply(cm$grid_cols[[k]] %||% as.list(as.data.frame(cm$ir$decls[[k]]$grid)), `[`, i)

# dcat／dcatlogit 每一列的類別機率（n_rows × K）
cat_prob_matrix <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  args <- jaba.ir::ir_dist_args(d)
  if (d$dist == "dcat") {
    p <- eval_decl_mat(cm, k, args$prob, values)
    return(p / rowSums(p))
  }
  z <- eval_decl_mat(cm, k, args$z, values)
  z <- z - apply(z, 1, max)
  exp(z) / rowSums(exp(z))
}

ddirch_alpha <- function(cm, k, values) {
  as.numeric(eval_rows_vec(cm, k, jaba.ir::ir_dist_args(cm$ir$decls[[k]])$alpha, values)[1, ])
}

is_cat_dist <- function(dist) dist %in% c("dcat", "dcatlogit")

# 宣告 k 的對數密度與抽樣：向量值分配的特例（decl_loglik()、decl_simulate() 先問這裡）
vec_decl_loglik <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist %in% c("dmnorm", mat_dists)) return(mvn_decl_loglik(cm, k, values))
  if (is_ordinal_dist(d$dist)) return(ordinal_decl_loglik(cm, k, values))
  if (d$dist == "dcatlogit") {
    z <- eval_decl_mat(cm, k, jaba.ir::ir_dist_args(d)$z, values)
    return(.cat_loglik(z, dbl(decl_target(cm, k, values))))
  }
  if (is_cat_dist(d$dist)) {
    p <- cat_prob_matrix(cm, k, values)
    x <- decl_target(cm, k, values)
    ok <- !is.na(x) & x >= 1 & x <= ncol(p) & x == round(x)
    out <- rep(-Inf, d$n_rows)
    out[ok] <- log(p[cbind(which(ok), x[ok])])
    return(out)
  }
  if (d$dist == "ddirch") {
    a_mat <- eval_rows_vec(cm, k, jaba.ir::ir_dist_args(d)$alpha, values)
    rows <- cm$row_elems[[k]] %||% list(cm$def_elems[[k]])
    return(vapply(seq_along(rows), \(r) {
      a <- as.numeric(a_mat[r, ])
      x <- values[[d$target]][rows[[r]]]
      if (any(is.na(x)) || any(x < 0) || any(x == 0 & a < 1) || abs(sum(x) - 1) > 1e-8) return(-Inf)
      if (any(x == 0 & a > 1)) return(-Inf)
      lgamma(sum(a)) - sum(lgamma(a)) + sum(ifelse(a == 1, 0, (a - 1) * log(pmax(x, .Machine$double.xmin))))
    }, numeric(1)))
  }
  NULL
}

vec_decl_simulate <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist %in% c("dmnorm", mat_dists)) return(mvn_decl_simulate(cm, k, values))
  if (is_ordinal_dist(d$dist)) return(ordinal_decl_simulate(cm, k, values))
  if (is_cat_dist(d$dist)) return(draw_rows_cat(log(cat_prob_matrix(cm, k, values))))
  if (d$dist == "ddirch") {
    a_mat <- eval_rows_vec(cm, k, jaba.ir::ir_dist_args(d)$alpha, values)
    rows <- cm$row_elems[[k]] %||% list(cm$def_elems[[k]])
    return(unlist(lapply(seq_along(rows), \(r) rdirichlet_safe(as.numeric(a_mat[r, ])))))
  }
  NULL
}

# 數值穩定的單純形抽樣（alpha 極小時改走對數尺度，避免 rgamma 全下溢為 0 造成 0/0 = NaN）
rdirichlet_safe <- function(alpha) {
  g <- stats::rgamma(length(alpha), alpha)
  s <- sum(g)
  if (is.finite(s) && s > 0) return(g / s)
  lw <- log(stats::runif(length(alpha))) / pmax(alpha, .Machine$double.xmin)
  lw <- lw - max(lw)
  e <- exp(lw)
  e / sum(e)
}

# 每一列從對數權重（n × K）抽一個類別 1..K（整列 -Inf 或非有限時安全報錯，不靜默塞入 NA）
draw_rows_cat <- function(logw) {
  top <- if (ncol(logw) == 1) logw[, 1] else do.call(pmax, lapply(seq_len(ncol(logw)), \(j) logw[, j]))
  if (any(!is.finite(top))) stop("jaba: discrete conditional probabilities are all zero (-Inf) or NaN", call. = FALSE)
  logw <- logw - top
  p <- exp(logw)
  cum <- p
  if (ncol(p) > 1) for (j in 2:ncol(p)) cum[, j] <- cum[, j - 1] + p[, j]
  u <- stats::runif(nrow(p)) * cum[, ncol(p)]
  pmin(ncol(p), 1L + rowSums(cum < u))
}

# 離散變數可能的值
discrete_levels <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "dbern") return(c(0, 1))
  seq_len(ncol(cat_prob_matrix(cm, k, values)))
}

# ---- 動態子宣告：一列讀到的元素由類別變數決定 ---------------------------------------------

# 式子裡所有 v[...] 的呼叫
index_calls <- function(expr, v) {
  out <- list()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("[")) && identical(e[[2]], as.name(v))) out[[length(out) + 1]] <<- e
    for (i in seq_along(e)[-1]) {
      if (identical(e[[i]], quote(expr = ))) next
      walk(e[[i]])
    }
  }
  walk(expr)
  out
}

# 宣告 k 每一列讀的 v 元素（線性索引），由式子裡的索引在 values 上求值。
# 每一列只讀一個元素時才回傳，否則回傳 NULL
index_elem <- function(cm, k, v, values) {
  calls <- index_calls(cm$ir$decls[[k]]$rhs, v)
  if (length(calls) == 0) return(NULL)
  x <- values[[v]]
  dims <- if (is.null(dim(x))) length(x) else dim(x)
  out <- NULL
  for (cl in calls) {
    idx <- as.list(cl)[-(1:2)]
    if (length(idx) != length(dims) || any(vapply(idx, \(a) identical(a, quote(expr = )), logical(1)))) return(NULL)
    if (any(vapply(idx, \(a) is_slice_arg(a, cm$ir$decls[[k]]$index_names), logical(1)))) return(NULL)
    vals <- lapply(idx, \(a) eval_decl(cm, k, a, values))
    if (any(vapply(vals, \(a) any(is.na(a) | a != round(a)), logical(1)))) return(NULL)
    lin <- vals[[1]]
    stride <- 1
    for (j in seq_along(vals)[-1]) {
      stride <- stride * dims[j - 1]
      lin <- lin + (vals[[j]] - 1) * stride
    }
    if (!is.null(out) && !identical(out, lin)) return(NULL)
    out <- lin
  }
  as.integer(out)
}

# 子宣告在 values 上的元素對應（靜態子宣告原樣回傳）
child_at <- function(cm, child, values) {
  if (!isTRUE(child$dynamic)) return(child)
  child$elem <- index_elem(cm, child$decl, child$var, values)
  child
}

# ---- 區塊判定 ---------------------------------------------------------------------

# Dirichlet 區塊的子宣告：每個讀到 w 的宣告都要是 dcat(prob = w)（整個向量）
dirichlet_children <- function(cm, v) {
  ir <- cm$ir
  decls <- sort(unique(ir$row_decl[var_reads(cm, v)$row]))
  decls <- setdiff(decls, which(vapply(ir$decls, \(d) d$target == v, logical(1))))
  fail <- function() {
    stop(sprintf("jaba: `%s` has a dirichlet prior; every declaration that reads it must be categorical(%s)", v, v),
      call. = FALSE)
  }
  lapply(decls, \(k) {
    d <- ir$decls[[k]]
    if (d$type != "stoch" || d$dist != "dcat" || d$truncated) fail()
    values <- cm$values
    u <- stats::rgamma(length(values[[v]]), 1)
    values[[v]][] <- u / sum(u)
    p <- eval_rows_vec(cm, k, jaba.ir::ir_dist_args(d)$prob, values)
    if (ncol(p) != length(u) || max(abs(sweep(p, 2, values[[v]]))) > 0) fail()
    list(decl = k, target = d$target, var = v, elem = rep(NA_integer_, d$n_rows), type = "cat")
  })
}

# Beta 區塊：子宣告是沒有連結的 dbern／dbin，prob 就是元素本身，size 不依賴 v
is_prob_identity <- function(cm, v, child) {
  fam <- cm$families[[child$decl]]
  if (fam$type != "prob") return(FALSE)
  if (!isTRUE(child$dynamic) && all(expr_call_heads(fam$prob) %in% std_ast_funs) &&
      all(expr_call_heads(fam$size) %in% std_ast_funs)) {
    if (v %in% all.vars(fam$size)) return(FALSE)
    lf <- jaba.ir::ir_linear_form(fam$prob, v, env = cm$input_env)
    is_id <- lf$ok && lf$single_elem && identical(lf$degree, 1L) &&
      is.numeric(lf$c0) && length(lf$c0) == 1L && isTRUE(abs(lf$c0) < 1e-12) &&
      is.numeric(lf$c1) && length(lf$c1) == 1L && isTRUE(abs(lf$c1 - 1) < 1e-12)
    return(is_id)
  }
  for (state in 1:2) {
    values <- jitter_values(cm, cm$values)
    values[[v]][] <- stats::runif(length(values[[v]]), 0.05, 0.95)
    ch <- child_at(cm, child, values)
    if (is.null(ch$elem)) return(FALSE)
    rows <- !is.na(ch$elem)
    p <- eval_decl(cm, child$decl, fam$prob, values)[rows]
    if (max(abs(p - values[[v]][ch$elem[rows]])) > 1e-12) return(FALSE)
    if (!is.numeric(fam$size)) {
      values_2 <- values
      values_2[[v]][] <- stats::runif(length(values[[v]]), 0.05, 0.95)
      if (max(abs(eval_decl(cm, child$decl, fam$size, values) - eval_decl(cm, child$decl, fam$size, values_2))) > 0) {
        return(FALSE)
      }
    }
  }
  TRUE
}

# 變數 v 的先驗是不是離散（不參與擾動，也不走 MH）
is_discrete_var <- function(cm, v) {
  k <- defining_decl(cm, v)
  d <- cm$ir$decls[[k]]
  is_cat_dist(d$dist) || d$dist == "dbern"
}

defining_decl <- function(cm, v) {
  which(vapply(cm$ir$decls, \(d) d$target == v && d$type == "stoch", logical(1)))
}

# ---- Gibbs：抽離散、Dirichlet、Beta 區塊 -------------------------------------------------

# 離散區塊每個元素在每個可能值的對數條件密度（n_elem × 值的個數）。
# 若同一列讀到同一離散區塊的多個元素（isTRUE(b$coupled)），逐元素固定其餘元素計算精確條件對數密度
discrete_logtarget <- function(cm, b, values) {
  if (isTRUE(b$coupled)) return(discrete_coupled_logtarget(cm, b, values))
  sapply(b$levels, \(lv) {
    values[[b$var]][] <- lv
    block_logtarget(cm, b, values)
  })
}

discrete_coupled_logtarget <- function(cm, b, values) {
  out <- matrix(0, b$n_elem, length(b$levels))
  e_prior <- cm$elem_of_row[[b$prior_decl]]
  for (j in seq_len(b$n_elem)) {
    out[j, ] <- vapply(b$levels, \(lv) {
      vj <- values
      vj[[b$var]][j] <- lv
      lp <- sum(decl_loglik(cm, b$prior_decl, vj)[e_prior == j])
      for (ch in b$children) {
        ll <- decl_loglik(cm, ch$decl, vj)
        rows <- if (isTRUE(ch$multi)) unique(ch$row[ch$row_elem == j]) else which(child_at(cm, ch, vj)$elem == j)
        lp <- lp + sum(ll[rows])
      }
      lp
    }, numeric(1))
  }
  out
}

discrete_draw <- function(cm, b, values) {
  if (isTRUE(b$coupled)) {
    e_prior <- cm$elem_of_row[[b$prior_decl]]
    for (j in seq_len(b$n_elem)) {
      lw <- vapply(b$levels, \(lv) {
        values[[b$var]][j] <- lv
        lp <- sum(decl_loglik(cm, b$prior_decl, values)[e_prior == j])
        for (ch in b$children) {
          ll <- decl_loglik(cm, ch$decl, values)
          rows <- if (isTRUE(ch$multi)) unique(ch$row[ch$row_elem == j]) else which(child_at(cm, ch, values)$elem == j)
          lp <- lp + sum(ll[rows])
        }
        lp
      }, numeric(1))
      values[[b$var]][j] <- b$levels[draw_rows_cat(matrix(lw, nrow = 1))]
    }
    return(values)
  }
  lt <- matrix(discrete_logtarget(cm, b, values), nrow = b$n_elem)
  values[[b$var]][] <- b$levels[draw_rows_cat(lt)]
  values
}

# Dirichlet 區塊的類別個數（weight：每列權重，ECM 是事後權重）
child_dirichlet_part <- function(cm, b, child, values, weight = 1) {
  x <- decl_target(cm, child$decl, values)
  w <- rep_len(weight, length(x))
  sum_by(w, x, b$n_elem)
}

dirichlet_conditional <- function(cm, b, values, with_prior = TRUE) {
  a <- if (with_prior) ddirch_alpha(cm, b$prior_decl, values) else numeric(b$n_elem)
  for (child in b$children) a <- a + child_dirichlet_part(cm, b, child, values)
  a
}

dirichlet_draw <- function(cm, b, values) {
  values[[b$var]][] <- rdirichlet_safe(dirichlet_conditional(cm, b, values))
  values
}

# Beta 區塊的成功與失敗次數，依元素加總
child_beta_part <- function(cm, b, child, values, weight = 1) {
  child <- child_at(cm, child, values)
  if (is.null(child$elem)) stop(sprintf("jaba: dynamic index on `%s` reads multiple elements per row", b$var), call. = FALSE)
  fam <- cm$families[[child$decl]]
  rows <- used_rows(child$elem)
  n <- length(child$elem)
  w <- pick(rep_len(weight, n), rows)
  y <- pick(decl_target(cm, child$decl, values), rows)
  size <- pick(rep_len(eval_decl(cm, child$decl, fam$size, values), n), rows)
  e <- pick(child$elem, rows)
  list(a = sum_by(w * y, e, b$n_elem), b = sum_by(w * (size - y), e, b$n_elem))
}

prior_beta_part <- function(cm, b, values) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  out <- list(a = numeric(b$n_elem), b = numeric(b$n_elem))
  out$a[e] <- a$shape1
  out$b[e] <- a$shape2
  out
}

beta_conditional <- function(cm, b, values, with_prior = TRUE) {
  part <- if (with_prior) prior_beta_part(cm, b, values) else list(a = numeric(b$n_elem), b = numeric(b$n_elem))
  for (child in b$children) {
    p <- child_beta_part(cm, b, child, values)
    part$a <- part$a + p$a
    part$b <- part$b + p$b
  }
  part
}

beta_draw <- function(cm, b, values) {
  part <- beta_conditional(cm, b, values)
  values[[b$var]][] <- stats::rbeta(b$n_elem, part$a, part$b)
  enforce_fixed(cm, values)
}

# ---- 無界尺度（SQUAREM、cond_check_ecm()）-----------------------------------------------

# ordered() 無約束雙射（維持與原始變數相同的線性位置，使每個單位的第 h 個座標仍對應同一個位置群組）
ordered_to_free <- function(x, ord_tr) {
  u <- as.numeric(x)
  lo <- ord_tr$lower
  for (pos_b in ord_tr$blocks) {
    vals <- u[pos_b]
    u[pos_b[1L]] <- if (is.finite(lo)) log(pmax(vals[1L] - lo, 0)) else vals[1L]
    if (length(pos_b) > 1L) u[pos_b[-1L]] <- log(pmax(diff(vals), 0))
  }
  u
}

ordered_from_free <- function(u, ord_tr) {
  x <- as.numeric(u)
  lo <- ord_tr$lower
  for (pos_b in ord_tr$blocks) {
    ub <- x[pos_b]
    first_x <- if (is.finite(lo)) lo + exp(pmin(ub[1L], 700)) else ub[1L]
    x[pos_b] <- if (length(pos_b) == 1L) first_x else cumsum(c(first_x, exp(pmin(ub[-1L], 700))))
  }
  x
}

# Dirichlet 區塊用加法對數比 log(w_k / w_K)，少一維（夾在正值內部避免 x[K] = 0 時 0/0 = NaN 與 ±Inf 擴散）
# ordered_free = TRUE（cond_se、marginal_frame、cond_check_ecm）時 ordered() 走無約束對數差雙射；
# SQUAREM 外插維持原參數化（ordered_free = FALSE）以保持既有 cond_ecm 軌跡逐位一致
block_to_free <- function(b, x, ordered_free = FALSE) {
  if (ordered_free && !is.null(b$ordered_tr)) return(ordered_to_free(x, b$ordered_tr))
  if (b$update == "dirichlet") {
    xc <- pmax(x, .Machine$double.xmin)
    xc <- xc / sum(xc)
    return(log(xc[-length(xc)] / xc[length(xc)]))
  }
  if (b$update %in% c("invwishart", "wishart")) return(chol_to_free(matrix(x, b$dim)))
  to_free(x, b$support)
}

block_from_free <- function(b, u, ordered_free = FALSE) {
  if (ordered_free && !is.null(b$ordered_tr)) return(ordered_from_free(u, b$ordered_tr))
  if (b$update %in% c("invwishart", "wishart")) return(as.numeric(chol_from_free(u, b$dim)))
  if (b$update == "dirichlet") {
    uc <- pmin(pmax(u, -700), 700)
    z <- c(uc, 0)
    e <- exp(z - max(z))
    return(e / sum(e))
  }
  from_free(u, b$support)
}

block_n_free <- function(b) {
  if (b$update == "dirichlet") return(b$n_elem - 1L)
  if (b$update %in% c("invwishart", "wishart")) return(as.integer(b$dim * (b$dim + 1) / 2))
  b$n_elem
}


# ---- 聯合離散區塊：一個人的好幾個屬性一起抽（DINA 的 alpha[person, 1:K]） ------------------

# 矩陣形狀的離散變數，有宣告的某一列讀到同一列（同一個人）的好幾個元素
reads_several_in_row <- function(cm, v, prior_decl) {
  x <- cm$values[[v]]
  if (length(dim(x)) != 2) return(FALSE)
  ir <- cm$ir
  reads <- var_reads(cm, v)
  reads <- reads[ir$row_decl[reads$row] != prior_decl, ]
  any(duplicated(reads$row))
}

# 單位是矩陣的列（第一維）。每個讀到它的宣告，每一列只能讀同一個人的元素
plan_discrete_joint <- function(cm, v, prior_decl) {
  ir <- cm$ir
  x <- cm$values[[v]]
  n <- nrow(x)
  D <- ncol(x)
  unit_of <- rep(seq_len(n), D)
  reads <- var_reads(cm, v)
  decl <- ir$row_decl[reads$row]
  children <- lapply(setdiff(sort(unique(decl)), prior_decl), \(k) {
    d <- ir$decls[[k]]
    if (d$type != "stoch") {
      stop(sprintf("jaba: `%s` is read by a deterministic declaration; it has to be read by stochastic ones", v),
        call. = FALSE)
    }
    sub <- reads[decl == k, ]
    units <- tapply(unit_of[sub$elem], sub$row, \(u) if (length(unique(u)) == 1) u[1] else NA_integer_)
    if (anyNA(units)) {
      stop(sprintf("jaba: a row of `%s` reads elements of `%s` from different rows (persons)", d$target, v),
        call. = FALSE)
    }
    unit <- rep(NA_integer_, d$n_rows)
    unit[as.integer(names(units)) - ir$gid0[k]] <- as.integer(units)
    list(decl = k, target = d$target, var = v, unit = unit, elem = unit, type = cm$families[[k]]$type)
  })
  levels <- discrete_levels(cm, prior_decl, cm$values)
  list(var = v, prior_decl = prior_decl, n_elem = n * D, children = children, update = "discrete_joint",
    levels = levels, support = range(levels), unit_elems = matrix(seq_len(n * D), n, D), n_units = n, dim = D,
    prior_unit = unit_of[cm$elem_of_row[[prior_decl]]],
    profiles = as.matrix(expand.grid(rep(list(levels), D))))
}

# 每個人在每個剖面的對數條件密度（人 × 剖面）：所有人同時設成同一個剖面，依人加總
joint_discrete_logtarget <- function(cm, b, values) {
  P <- b$profiles
  n <- b$n_units
  out <- matrix(0, n, nrow(P))
  for (p in seq_len(nrow(P))) {
    values[[b$var]][as.vector(b$unit_elems)] <- rep(P[p, ], each = n)
    out[, p] <- sum_by(decl_loglik(cm, b$prior_decl, values), b$prior_unit, n)
    for (ch in b$children) {
      rows <- !is.na(ch$unit)
      out[, p] <- out[, p] + sum_by(decl_loglik(cm, ch$decl, values)[rows], ch$unit[rows], n)
    }
  }
  out
}

discrete_joint_draw <- function(cm, b, values) {
  idx <- draw_rows_cat(joint_discrete_logtarget(cm, b, values))
  values[[b$var]][as.vector(b$unit_elems)] <- as.vector(b$profiles[idx, , drop = FALSE])
  values
}
