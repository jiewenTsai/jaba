# 相同情況的合併（ECM） ------------------------------------------------------------
#
# 一個積分變數、一人一個單位時，事後節點權重相同的人只要算一次 E 步，再乘上人數。
# 誰的權重相同，分兩種：
#
# 1. 作答組型：資料完全相同的人（同樣的題目、反應、共變數）。mirt、TAM 的作法。
# 2. 充分統計量：所有題目的斜率固定，或共用一個要估的斜率 c 時（Rasch、PCM，斜率是已知權重也可以），
#    log p(y | t) = c s(y) t + （只跟 y 有關的常數）+ （只跟 t 有關的項）。
#    所以事後分配只看作答的題目、先驗與總分 sum s(y)。題目相同、總分相同的人是同一類，不管答對哪幾題。
#    子宣告的列也合併成「類 × 題 × 反應」，附上次數。
#
# 合併是精確的：一類的對數概似取成員的平均，成員之間只差和 t 無關的常數，
#   sum_i log ∫ exp(l_i(t)) p(t) dt = n × log ∫ exp(mean_i l_i(t)) p(t) dt。
# CM 步的每個加總都是「列的量 × 節點權重」，權重乘上人數、列乘上次數就等於對每個人加總。
#
# 作法：
# - 子宣告只留代表的列（情況 1 是代表人的列，情況 2 是每個「類 × 題 × 反應」的第一列），
#   setup$row_freq 是每列的次數除以那一類的人數。
# - 積分變數的單位改成類。留下的列可能讀到同一類裡不同的人，所以設定積分變數時，
#   這些人都寫入那一類的值（setup$scatter）。
# - ecm_objective() 的目標函數是 sum(人數 × 對數邊際)，交給 CM 步的節點權重也乘上人數。
# - 輸出（節點權重、eap、psd）展開回每個人。
#
# 範圍：先驗可以是常數（固定的格點），也可以隨人或參數而變（多群組、潛在迴歸，適應式格點）。
# 不在範圍內（不是單一的一維積分變數、子宣告的列不是剛好讀一個單位、沒有可以合併的人）
# 時回傳 NULL，照原本的路徑跑。

collapse_setup <- function(cm, plan, setup) {
  v <- setup$latent
  joint <- isTRUE(setup$joint)
  if (length(v) != 1 || isTRUE(setup$discrete) || !is.null(setup$bifactor) || ncol(setup$nodes) != 1) return(NULL)
  if (joint) {
    if (length(setup$parts) != 1 || setup$parts[[1]]$discrete || !setup$parts[[1]]$block$update %in% c("normal", "mh")) {
      return(NULL)
    }
  } else if (!is.null(setup$grid_z) || !is.null(setup$node_array) || isTRUE(setup$prior_varies) || !is.null(setup$unit_elems)) {
    return(NULL)
  }
  N <- length(cm$values[[v]])
  kids <- setup$latent_children
  if (length(kids) == 0) return(NULL)
  # 依參數而定的先驗也是一列一個人，和子宣告一起決定誰可以合併
  priors <- lapply(setup$prior_list, \(p) list(decl = p$decl, elem = p$unit))
  ir <- cm$ir
  for (ch in kids) {
    d <- ir$decls[[ch$decl]]
    # 每一列剛好讀一個單位，不經過類別索引，反應不是估計的變數
    if (isTRUE(ch$dynamic) || isTRUE(ch$multi) || anyNA(ch$elem) || d$type != "stoch" ||
      d$target %in% cm$est_vars || !is.null(cm$row_elems[[ch$decl]]) || d$dist %in% c("dmnorm", "ddirch", mat_dists)) {
      return(NULL)
    }
  }
  for (p in priors) {
    if (!is.null(cm$row_elems[[p$decl]]) || anyNA(p$elem) || !setequal(p$elem, seq_len(N)) || anyDuplicated(p$elem)) return(NULL)
  }
  decls <- vapply(c(kids, priors), `[[`, integer(1), "decl")
  # 其他區塊讀到這些宣告的方式也要是固定的列（類別索引、multi_normal 的平均不處理）
  for (b in plan) {
    for (ch in b$children) if (ch$decl %in% decls && isTRUE(ch$dynamic)) return(NULL)
    for (ch in b$mvn_children) if (ch$decl %in% decls) return(NULL)
  }
  pat <- collapse_cached(cm, v, kids, priors, N)
  if (is.null(pat) || pat$n_patterns >= N) return(NULL)
  cm_c <- cm
  # 列變了，編譯過的式子不能共用
  cm_c$prog <- new.env(parent = emptyenv())
  cm_c$memo <- NULL
  plan_c <- plan
  units <- list()
  for (ch in c(kids, priors)) {
    k <- ch$decl
    keep <- logical(ir$decls[[k]]$n_rows)
    keep[pat$rows[[as.character(k)]]$at] <- TRUE
    newpos <- cumsum(keep)
    grid <- ir$decls[[k]]$grid[keep, , drop = FALSE]
    cm_c$ir$decls[[k]]$grid <- grid
    cm_c$ir$decls[[k]]$n_rows <- sum(keep)
    cm_c$grid_cols[[k]] <- as.list(as.data.frame(grid))
    cm_c$elem_of_row[[k]] <- cm$elem_of_row[[k]][keep]
    cm_c$elem_same[k] <- FALSE
    if (length(cm$def_elems[[k]]) == length(keep)) cm_c$def_elems[[k]] <- cm$def_elems[[k]][keep]
    units[[as.character(k)]] <- pat$pattern[ch$elem[keep]]
    for (w in names(plan_c)) {
      plan_c[[w]]$children <- lapply(plan_c[[w]]$children, \(c) if (c$decl == k) collapse_child(c, keep, newpos) else c)
    }
  }
  # 逐列的讀取關係只有規劃時要用，合併過的模型不留
  cm_c$ir$reads <- NULL
  unit_of <- \(k) units[[as.character(k)]]
  setup_c <- setup
  setup_c$n_units <- pat$n_patterns
  if (joint) {
    setup_c$parts[[1]]$unit_elems <- matrix(pat$rep)
    setup_c$row_unit <- units
    setup_c$prior_list <- lapply(priors, \(p) list(decl = p$decl, unit = unit_of(p$decl)))
    setup_c$latent_children <- lapply(kids, \(c) list(decl = c$decl, elem = unit_of(c$decl)))
    if (!is.null(setup$node_array)) setup_c$node_array <- setup$node_array[pat$rep, , , drop = FALSE]
  } else {
    setup_c$unit_elems <- matrix(pat$rep)
    # 子宣告每列讀的單位改成類的編號
    setup_c$latent_children <- lapply(plan_c[[v]]$children, \(c) {
      c$elem <- unit_of(c$decl)
      c
    })
  }
  setup_c$row_freq <- lapply(pat$rows, `[[`, "freq")
  setup_c$scatter <- list(elem = pat$used, unit = pat$pattern[pat$used])
  setup_c$freq <- pat$freq
  setup_c$pattern <- pat$pattern
  setup_c$by_score <- pat$by_score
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

# 以類為單位的格點展開回每個人（cond_ecm() 回傳的 setup 以人為單位）
expand_setup <- function(full, collapsed) {
  p <- collapsed$pattern
  if (!is.null(full$node_array)) full$node_array <- collapsed$node_array[p, , , drop = FALSE]
  if (is.matrix(collapsed$log_prior_nodes)) full$log_prior_nodes <- collapsed$log_prior_nodes[p, , drop = FALSE]
  full
}

# 分類只看資料，和起始值、固定哪些參數無關，所以同一個模型只算一次（cond_ecm() 會跑好幾個階段）
collapse_cached <- function(cm, v, kids, priors, N) {
  decls <- vapply(c(kids, priors), `[[`, integer(1), "decl")
  targets <- unique(vapply(cm$ir$decls[decls], `[[`, character(1), "target"))
  data <- cm$values[setdiff(targets, cm$est_vars)]
  hit <- cm$memo$collapse
  if (!is.null(hit) && identical(hit$v, v) && identical(hit$decls, decls) && identical(hit$data, data)) return(hit$pat)
  pat <- collapse_patterns(cm, v, kids, priors, N)
  if (!is.null(cm$memo)) cm$memo$collapse <- list(v = v, decls = decls, data = data, pat = pat)
  pat
}

# 確定性參數探測點（完全不呼叫亂數與 jitter_values，在自由尺度以確定性三角波微擾其他參數）
det_probe_values <- function(cm, v, step_id) {
  vals <- cm$values
  if (step_id > 1L) {
    wave_fn <- if (step_id == 2L) \(s) sin(1.7 * s + 0.3) else \(s) cos(2.3 * s + 0.7)
    for (w in setdiff(cm$est_vars, v)) {
      k <- defining_decl(cm, w)
      d <- cm$ir$decls[[k]]
      if (is_discrete_var(cm, w) || d$dist %in% c("ddirch", mat_dists)) next
      sup <- block_support(cm, k)
      x <- vals[[w]]
      if (w %in% names(cm$ordered)) {
        tr_w <- cm$graph_plan$transforms[[w]]
        if (!is.null(tr_w) && identical(tr_w$kind, "ordered") && !is.finite(sup[2])) {
          ord_tr <- list(blocks = tr_w$info$blocks, lower = tr_w$info$lower %||% -Inf)
          uw <- ordered_to_free(x, ord_tr)
          uw <- ifelse(is.finite(uw), uw, 0) + 0.25 * wave_fn(seq_along(uw))
          vals[[w]][] <- ordered_from_free(uw, ord_tr)
          next
        }
      }
      uw <- to_free(x, sup)
      uw <- ifelse(is.finite(uw), uw, 0) + 0.25 * wave_fn(seq_along(uw))
      vals[[w]][] <- from_free(uw, sup)
    }
    vals <- enforce_fixed(cm, vals)
  }
  vals[[v]][] <- c(0.3173, -1.2871, 0.8641)[step_id]
  vals
}

# 反應對積分變數的貢獻是不是「已知的分數 × 一個共同的倍數 × t」。是的話回傳每列的分數與基準反應，否則 NULL。
#   部分給分：前 y - 1 個 disc 的和 × eta 對 t 的斜率，logit：y × 斜率
# 倍數可以是要估的參數（所有題目共用一個斜率），但每題各有斜率時不行：總分的權重會隨參數變。
row_score <- function(cm, v, k, probes) {
  d <- cm$ir$decls[[k]]
  args <- jaba.ir::ir_dist_args(d)
  fam <- cm$families[[k]]
  if (d$truncated || d$target %in% unlist(lapply(args, all.vars))) return(NULL)
  pcm <- d$dist %in% c("dpcm", "dtppcm")
  if (pcm) {
    if (v %in% c(all.vars(args$cut), all.vars(args$disc))) return(NULL)
    eta <- args$eta
    L <- ncol(eval_decl_mat(cm, k, args$cut, cm$values))
  } else if (fam$type == "logit" && !any(all.vars(fam$size) %in% cm$est_vars)) {
    eta <- fam$eta
  } else {
    return(NULL)
  }
  # 符號快速判定：eta 對 v 為單一元素仿射，且斜率與 disc 完全不含自由估計參數時，無需多點探測
  if (all(expr_call_heads(eta) %in% std_ast_funs) &&
      (is.null(args$disc) || all(expr_call_heads(args$disc) %in% std_ast_funs))) {
    lf <- jaba.ir::ir_linear_form(eta, v, env = cm$input_env)
    if (!lf$ok || !lf$single_elem || !identical(lf$degree, 1L)) return(NULL)
    if (!expr_reads_free_est(cm, list(lf$c1, args$disc))) {
      vals0 <- probes[[1]]
      at0 <- function(t) { vals0[[v]][] <- t; eval_decl(cm, k, eta, vals0) }
      b0 <- at0(1) - at0(0)
      if (!all(is.finite(b0))) return(NULL)
      A <- if (!pcm) {
        matrix(b0)
      } else {
        disc <- if (is.null(args$disc)) 1 else eval_decl_mat(cm, k, args$disc, vals0)
        out <- matrix(disc, d$n_rows, L) * b0
        for (h in seq_len(L)[-1]) out[, h] <- out[, h] + out[, h - 1]
        out
      }
      ref <- which.max(abs(A))
      if (length(ref) == 0 || A[ref] == 0) return(NULL)
      A <- signif(A / A[ref], 12)
      y <- decl_target(cm, k, cm$values)
      return(if (pcm) list(score = cbind(0, A)[cbind(seq_along(y), y)], base = 1) else list(score = y * A[, 1], base = 0))
    }
  }
  # 每列每一類（基準類以外）的係數（共用純量斜率參數或含自訂函數時用兩組確定性探測點比對比例不變性）
  coefs <- lapply(probes[2:3], \(vals) {
    at <- function(t) {
      vals[[v]][] <- t
      eval_decl(cm, k, eta, vals)
    }
    a0 <- at(0)
    b <- at(1) - a0
    if (!all(is.finite(b)) || !near(a0 - 2.3 * b, at(-2.3))) return(NULL)
    if (!pcm) return(matrix(b))
    disc <- if (is.null(args$disc)) 1 else eval_decl_mat(cm, k, args$disc, vals)
    out <- matrix(disc, d$n_rows, L) * b
    for (h in seq_len(L)[-1]) out[, h] <- out[, h] + out[, h - 1]
    out
  })
  A <- coefs[[1]]
  B <- coefs[[2]]
  if (is.null(A) || is.null(B)) return(NULL)
  ref <- which.max(abs(A))
  if (length(ref) == 0 || A[ref] == 0 || !near(B, A * (B[ref] / A[ref]))) return(NULL)
  # 去掉捨入誤差：同樣的總分要得到同一個數
  A <- signif(A / A[ref], 12)
  y <- decl_target(cm, k, cm$values)
  if (pcm) list(score = cbind(0, A)[cbind(seq_along(y), y)], base = 1) else list(score = y * A[, 1], base = 0)
}

# 每個人的類：pattern（長度 N，類的編號）、rep（每一類的代表人）、freq（人數）、rows（每個宣告留下的列
# 與次數）、used（留下的列讀到的人）。鍵全部用整數碼向量化組合，不逐列、逐人呼叫 paste()。
collapse_patterns <- function(cm, v, kids, priors, N) {
  ir <- cm$ir
  decls <- vapply(c(kids, priors), `[[`, integer(1), "decl")
  if (is.null(ir$reads)) return(NULL)
  # 一列讀到積分變數的兩個元素（例如 theta[p] - theta[q]）不處理
  if (anyDuplicated(var_reads(cm, v)$row)) return(NULL)
  # 三組確定性探測值（零 jitter_values、零亂數）：若 ir_graph_plan 已確認宣告不含數值共變數資料則只需 1 次基準求值
  probes <- lapply(1:3, \(s) det_probe_values(cm, v, s))
  # 子宣告的列讀到的其他估計變數（同一列重複讀到也無妨：相同的式子重複的方式相同）
  others <- lapply(setdiff(cm$est_vars, v), \(w) {
    r <- var_reads(cm, w)
    k <- ir$row_decl[r$row]
    in_kids <- k %in% decls
    list(var = w, decl = k[in_kids], row = r$row[in_kids], elem = r$elem[in_kids])
  })
  unit <- integer()
  code <- numeric()
  offset <- 0
  total <- list()
  by_score <- list()
  for (ch in c(kids, priors)) {
    k <- ch$decl
    d <- ir$decls[[k]]
    is_prior <- d$target == v
    suff <- if (!is_prior) tryCatch(row_score(cm, v, k, probes), error = function(e) NULL)
    if (!is.null(suff)) total <- c(total, list(round(sum_by(suff$score, ch$elem, N), 8)))
    cols <- if (is_prior || !is.null(suff)) list() else list(decl_target(cm, k, cm$values))
    gp_k <- cm$graph_plan$decls[[k]]
    rhs_args <- jaba.ir::ir_dist_args(d)
    no_cov <- !is.null(gp_k) && length(gp_k$data_covariates) == 0L && !d$truncated &&
      all(unlist(lapply(rhs_args, expr_call_heads)) %in% std_ast_funs) &&
      !any(d$index_names %in% unlist(lapply(rhs_args, \(e) all.vars(if (is.call(e) && identical(e[[1L]], as.name("["))) e[[2L]] else e))))
    # 注意：當無數值共變數且迴圈變數未直接當數值時，讀到相同估計變數元素的列具有完全相同的概似形式，只需 1 組基準求值
    use_probes <- if (no_cov && !any(d$index_names %in% jaba.ir:::ir_value_vars(rhs_args))) probes[1L] else probes
    for (vals in use_probes) {
      if (!is.null(suff)) vals[[d$target]][] <- suff$base
      ll <- tryCatch(decl_loglik(cm, k, vals), error = function(e) NULL)
      if (is.null(ll) || length(ll) != d$n_rows) return(NULL)
      cols <- c(cols, list(ll))
    }
    # 讀到的其他估計變數元素（例如 a[item]、d[item, 1:L]），每列排序後補 0 成矩陣
    for (r in others) {
      sel <- r$decl == k
      if (!any(sel)) next
      M <- ragged_matrix(r$row[sel] - ir$gid0[k], r$elem[sel], d$n_rows)
      cols <- c(cols, lapply(seq_len(ncol(M)), \(j) M[, j]))
    }
    kk <- combine_codes(do.call(cbind, cols))
    if (!is.null(suff)) by_score[[as.character(k)]] <- combine_codes(cbind(kk, decl_target(cm, k, cm$values)))
    # 不同宣告的列不會相同：碼加上位移
    code <- c(code, kk + offset)
    offset <- offset + max(kk, 0)
    unit <- c(unit, ch$elem)
  }
  # 一個人的鍵：他所有列的碼（排序後），列數不同的人補 0，再加上總分
  pattern <- combine_codes(do.call(cbind, c(list(ragged_matrix(unit, code, N)), total)))
  P <- max(pattern)
  rep <- match(seq_len(P), pattern)
  freq <- tabulate(pattern, P)
  is_rep <- logical(N)
  is_rep[rep] <- TRUE
  used <- rep
  rows <- list()
  for (ch in c(kids, priors)) {
    key <- as.character(ch$decl)
    if (is.null(by_score[[key]])) {
      rows[[key]] <- list(at = which(is_rep[ch$elem]), freq = NULL)
      next
    }
    cls <- pattern[ch$elem]
    g <- combine_codes(cbind(cls, by_score[[key]]))
    at <- match(seq_len(max(g)), g)
    rows[[key]] <- list(at = at, freq = tabulate(g, length(at)) / freq[cls[at]])
    used <- c(used, ch$elem[at])
  }
  list(pattern = pattern, rep = rep, freq = freq, n_patterns = P, rows = rows, used = unique(used),
    by_score = length(by_score) > 0)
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

# 矩陣每一列（數值，可含 NaN、Inf）完全相同的給同一個碼（1 起算，依第一次出現的順序）
combine_codes <- function(M) {
  code <- rep(1, nrow(M))
  for (j in seq_len(ncol(M))) {
    x <- match(M[, j], unique(M[, j]))
    u <- (code - 1) * max(x) + x
    code <- match(u, unique(u))
  }
  code
}
