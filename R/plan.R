# 規劃器：決定每個區塊怎麼更新 --------------------------------------------------

#' Plan the block updates of a model
#'
#' Each estimated variable is one block. A block is updated by an exact normal
#' draw (`"normal"`) when its prior is normal (possibly truncated) and every
#' declaration that reads it has a logit, probit or normal likelihood in which
#' the block enters the linear predictor as an affine function and does not
#' enter the scale.
#'
#' A block is updated by an exact gamma draw (`"gamma"`) when its prior is
#' an untruncated gamma and every declaration that reads it is a normal (or
#' lognormal) likelihood whose mean does not depend on the block and whose
#' precision `1 / sd^2` is `c * x` with `c` free of the block, as in
#' `y ~ normal(mu, 1 / sqrt(tau))` (a precision with a gamma prior). In the
#' same way a block with an untruncated inverse gamma prior whose children
#' have variance `sd^2 = c * x`, as in `y ~ normal(mu, sqrt(s2))`, gets an exact
#' inverse gamma draw (`"invgamma"`).
#'
#' An asymmetric Laplace likelihood (`asymmetric_laplace()`, quantile
#' regression) also gives exact normal draws in [cond_gibbs()], through its
#' normal mixture (Kozumi & Kobayashi, 2011). [cond_ecm()] treats those blocks
#' as numerical ones.
#'
#' Otherwise the block gets random-walk Metropolis–Hastings
#' (`"mh"`), one independent proposal per element.
#'
#' The affine check is numerical: the linear predictor is evaluated with the
#' block at 0, at 1 and at random values, under two random states of the
#' other variables. A block passes only if the predictor equals
#' `c0 + c1 * x` to about 1e-8 in every case.
#'
#' v0.1 needs every row of a child declaration to read at most one element of
#' a block, and no deterministic declarations in between.
#'
#' @param cm A `jaba_cond` object from [cond_model()].
#' @return An object of class `jaba_cond_plan`: one entry per block.
#' @export
cond_plan <- function(cm) keep_seed(cond_plan_impl(cm))

# 規劃器的數值檢查用到亂數（擾動值），keep_seed() 讓使用者的 .Random.seed 不受影響
cond_plan_impl <- function(cm) {
  blocks <- lapply(cm$est_vars, \(v) plan_block(cm, v))
  names(blocks) <- cm$est_vars
  for (v in names(cm$fixed)) {
    b <- blocks[[v]]
    if (!b$update %in% c("mh", "normal", "lasso", "gamma", "invgamma", "beta") || length(b$mvn_children) > 0) {
      stop(sprintf("jaba.cond: fix() on `%s` is supported for MH and independent conjugate blocks; it is a %s block",
        v, b$update), call. = FALSE)
    }
    blocks[[v]]$free <- free_mask(cm, v, b$n_elem)
  }
  for (v in names(cm$ordered)) {
    if (blocks[[v]]$update != "mh") {
      stop(sprintf("jaba.cond: ordered() on `%s` needs an MH block; it is a %s block", v, blocks[[v]]$update),
        call. = FALSE)
    }
  }
  if (!is.null(cm$cml)) blocks <- plan_cml(cm, blocks)
  structure(blocks, class = "jaba_cond_plan")
}

# CML：題目參數合成一個 "cml" 區塊，theta 與它的超參數不更新
plan_cml <- function(cm, blocks) {
  cml <- cm$cml
  vars <- cml$item_vars
  free <- lapply(vars, \(v) free_mask(cm, v, length(cm$values[[v]])))
  names(free) <- vars
  blocks <- blocks[setdiff(names(blocks), c(cml$excluded, vars))]
  blocks$.cml <- list(var = ".cml", update = "cml", vars = vars, support = cml$support, free = free,
    n_elem = sum(lengths(free)), children = list())
  blocks
}

plan_block <- function(cm, v) {
  ir <- cm$ir
  prior_decl <- which(vapply(ir$decls, \(d) d$target == v && d$type == "stoch", logical(1)))
  if (length(prior_decl) != 1) {
    stop(sprintf("jaba.cond: `%s` must be defined by exactly one declaration in v0.1", v), call. = FALSE)
  }
  prior <- ir$decls[[prior_decl]]
  if (prior$dist == "dmnorm") return(plan_mvn_block(cm, v, prior_decl))
  if (prior$dist %in% mat_dists) return(plan_mat_block(cm, v, prior_decl))
  # 向量值與離散的先驗先處理：Dirichlet 的子宣告每列讀整個向量，不走 child_maps() 的檢查
  if (prior$dist == "ddirch") {
    return(list(var = v, prior_decl = prior_decl, n_elem = length(cm$values[[v]]),
      children = dirichlet_children(cm, v), update = "dirichlet", support = c(0, 1)))
  }
  if ((is_cat_dist(prior$dist) || prior$dist == "dbern") && reads_several_in_row(cm, v, prior_decl)) {
    return(plan_discrete_joint(cm, v, prior_decl))
  }
  # multi_normal() 的平均讀到 v（成長曲線的平均、潛在迴歸的係數）：這些宣告另外處理，常態區塊改成聯合抽樣
  mvn_kids <- mvn_mean_children(cm, v)
  children <- child_maps(cm, v, skip = vapply(mvn_kids, `[[`, integer(1), "decl"))
  if (length(mvn_kids) > 0) {
    ok <- prior$dist == "dnorm" && !prior$truncated &&
      all(vapply(children, `[[`, character(1), "type") %in% c("logit", "probit", "gauss")) &&
      all(vapply(children, \(ch) !isTRUE(ch$dynamic) && is_affine(cm, v, ch), logical(1))) &&
      all(vapply(mvn_kids, \(ch) is_mvn_mean_affine(cm, v, ch), logical(1)))
    if (!ok) {
      stop(sprintf(paste("jaba.cond: `%s` is read by the mean of a multi_normal(); v0.1 needs an untruncated normal",
        "prior and every reader affine in it"), v), call. = FALSE)
    }
    return(list(var = v, prior_decl = prior_decl, n_elem = prior$n_rows, children = children,
      mvn_children = mvn_kids, update = "normal", support = c(-Inf, Inf)))
  }
  if (is_cat_dist(prior$dist) || prior$dist == "dbern") {
    levels <- discrete_levels(cm, prior_decl, cm$values)
    coupled <- any(vapply(children, \(ch) isTRUE(ch$multi), logical(1)))
    return(list(var = v, prior_decl = prior_decl, n_elem = prior$n_rows, children = children,
      update = "discrete", levels = levels, support = range(levels), coupled = coupled))
  }
  is_ord <- v %in% names(cm$ordered)
  if (is_ord || any(vapply(children, \(ch) isTRUE(ch$multi), logical(1)))) {
    return(plan_unit_block(cm, v, prior_decl, children))
  }
  child_types <- vapply(children, `[[`, character(1), "type")
  normal_ok <- !is_ord && prior$dist == "dnorm" &&
    all(child_types %in% c("logit", "probit", "gauss", "ald")) &&
    all(vapply(children, \(ch) is_affine(cm, v, ch), logical(1)))
  scale_ok <- function(dist, power) {
    !is_ord && !normal_ok && prior$dist == dist && !prior$truncated && length(children) > 0 &&
      all(child_types == "gauss") &&
      all(vapply(children, \(ch) is_scale_linear(cm, v, ch, power), logical(1)))
  }
  gamma_ok <- scale_ok("dgamma", -2)
  invgamma_ok <- scale_ok("dinvgamma", 2)
  # Laplace 先驗（double_exponential()，也就是 tau = 0.5 的 dald）加上可以化成常態的子宣告：貝氏 lasso。
  # Gibbs 用常態的尺度混合（每個元素一個 tau2，1 / tau2 是逆高斯），ECM 用軟門檻的精確 CM 步
  lasso_ok <- !is_ord && prior$dist == "dald" && !prior$truncated && is_laplace_prior(cm, prior_decl) &&
    all(child_types %in% c("logit", "probit", "gauss")) &&
    all(vapply(children, \(ch) is_affine(cm, v, ch), logical(1)))
  beta_ok <- !is_ord && prior$dist == "dbeta" && !prior$truncated && length(children) > 0 &&
    all(vapply(children, \(ch) is_prob_identity(cm, v, ch), logical(1)))
  list(
    var = v,
    prior_decl = prior_decl,
    n_elem = prior$n_rows,
    children = children,
    update = if (normal_ok) "normal" else if (lasso_ok) "lasso" else if (gamma_ok) "gamma" else if (invgamma_ok) "invgamma"
      else if (beta_ok) "beta" else "mh",
    support = block_support(cm, prior_decl)
  )
}

# 式子裡出現的所有函數名稱（用來判斷是否含使用者自訂 R 函數而需退回數值檢查）
expr_call_heads <- function(e) {
  if (!is.call(e)) return(character())
  hd <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
  unique(c(hd, unlist(lapply(as.list(e)[-1L], expr_call_heads))))
}

std_ast_funs <- c(
  "+", "-", "*", "/", "^", "pow", "(", "[", ":", "c", "ifelse", "sum", "prod", "inprod",
  "exp", "log", "log1p", "expm1", "sqrt", "abs", "sin", "cos", "tan", "tanh",
  "ilogit", "inv_logit", "expit", "plogis", "logit", "qlogis",
  "phi", "Phi", "iprobit", "pnorm", "probit", "qnorm", "icloglog", "pmax", "pmin"
)

# 檢查式子讀到的估計變數中是否有任何「尚有自由元素未固定」的變數
expr_reads_free_est <- function(cm, exprs) {
  vs <- intersect(unique(unlist(lapply(exprs, all.vars))), cm$est_vars)
  if (length(vs) == 0L) return(FALSE)
  any(vapply(vs, \(w) any(free_mask(cm, w, length(cm$values[[w]]))), logical(1)))
}

# dald 的 tau 恆為 0.5，而且 mu、sigma 不讀未固定的估計變數（v0.1 的 lasso 只收常數的先驗）
is_laplace_prior <- function(cm, k) {
  da <- jaba.ir::ir_dist_args(cm$ir$decls[[k]])
  if (expr_reads_free_est(cm, da)) return(FALSE)
  a <- decl_args(cm, k, cm$values)
  all(a$tau == 0.5)
}

# 精確度與變異數區塊：子宣告是常態，平均不依賴 v，而且 sd^power = c * v[elem]（c 不依賴 v）。
# power = -2：精確度（gamma 先驗）。power = 2：變異數（inv_gamma 先驗）。
# 先用 jaba.ir::ir_scale_trait() 做零亂數符號判定；僅在含自訂 R 函數或動態索引時退回數值檢查
is_scale_linear <- function(cm, v, child, power) {
  fam <- cm$families[[child$decl]]
  if (!isTRUE(child$dynamic)) {
    eta_free <- !(v %in% all.vars(fam$eta))
    st <- jaba.ir::ir_scale_trait(fam$scale, v)
    want_kind <- if (power == -2) "precision" else if (power == 2) "variance" else ""
    if (eta_free && st$ok && identical(st$kind, want_kind) && all(expr_call_heads(fam$scale) %in% std_ast_funs)) {
      rows <- !is.na(child$elem)
      v1 <- cm$values
      v1[[v]][] <- 1
      c1 <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, fam$scale, v1)[rows]^power, error = function(e) NA_real_))
      e1 <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, fam$eta, v1), error = function(e) NA_real_))
      return(all(is.finite(c1)) && all(c1 > 0) && all(is.finite(e1)))
    }
    if (!st$ok && all(expr_call_heads(fam$scale) %in% std_ast_funs)) return(FALSE)
  }
  rows <- !is.na(child$elem)
  for (state in 1:2) {
    values <- jitter_values(cm, cm$values)
    child <- child_at(cm, child, values)
    rows <- !is.na(child$elem)
    values_1 <- values
    values_1[[v]][] <- 1
    c1 <- eval_decl(cm, child$decl, fam$scale, values_1)[rows]^power
    u <- stats::runif(length(values[[v]]), 0.2, 5)
    values_u <- values
    values_u[[v]][] <- u
    lhs <- eval_decl(cm, child$decl, fam$scale, values_u)[rows]^power
    pred <- c1 * u[child$elem[rows]]
    if (!all(is.finite(lhs)) || !all(is.finite(pred)) || any(c1 <= 0)) return(FALSE)
    if (max(abs(lhs - pred)) > 1e-8 * (1 + max(abs(lhs)))) return(FALSE)
    eta_1 <- eval_decl(cm, child$decl, fam$eta, values_1)
    eta_u <- eval_decl(cm, child$decl, fam$eta, values_u)
    if (!all(is.finite(eta_1)) || !all(is.finite(eta_u)) || max(abs(eta_1 - eta_u)) > 0) return(FALSE)
  }
  TRUE
}

# v 設成 1 時每列的 1 / sd^2（只取讀到 v 的列）。精確度區塊這是 c，變異數區塊這是 1 / c
precision_coef <- function(cm, v, child, values) {
  fam <- cm$families[[child$decl]]
  rows <- !is.na(child$elem)
  values[[v]][] <- 1
  1 / eval_decl(cm, child$decl, fam$scale, values)[rows]^2
}

# 讀到 v 的宣告，以及每一列讀的是 v 的哪個元素
child_maps <- function(cm, v, skip = integer()) {
  ir <- cm$ir
  reads <- var_reads(cm, v)
  decl <- ir$row_decl[reads$row]
  out <- lapply(setdiff(sort(unique(decl)), skip), \(k) {
    d <- ir$decls[[k]]
    if (d$type != "stoch") {
      stop(sprintf("jaba.cond: `%s` is read by a deterministic declaration; v0.1 needs it read by stochastic ones", v),
        call. = FALSE)
    }
    sub <- reads[decl == k, ]
    if (d$target == v) {
      stop(sprintf("jaba.cond: the prior of `%s` reads `%s` itself; v0.1 does not handle this", v, v), call. = FALSE)
    }
    if (anyDuplicated(sub$row)) {
      # 索引裡有類別變數（p[item, cls[person]]）：每列讀的元素依目前的類別而定
      elem <- index_elem(cm, k, v, cm$values)
      if (is.null(elem)) {
        # 一列讀好幾個元素（部分給分的步驟 d[item, 1:L]）：記下每列讀的元素，區塊改成以「單位」更新
        return(list(decl = k, target = d$target, var = v, elem = rep(NA_integer_, d$n_rows),
          type = cm$families[[k]]$type, multi = TRUE, row = sub$row - ir$gid0[k], row_elem = sub$elem))
      }
      return(list(decl = k, target = d$target, var = v, elem = elem, type = cm$families[[k]]$type, dynamic = TRUE))
    }
    elem <- rep(NA_integer_, d$n_rows)
    elem[sub$row - ir$gid0[k]] <- sub$elem
    list(decl = k, target = d$target, var = v, elem = elem, type = cm$families[[k]]$type)
  })
  out
}

# 先驗的支撐（MH 轉換用）：優先讀取 jaba.ir::ir_graph_plan() 預算好的靜態支撐域（含截斷界交集與動態界防護）
block_support <- function(cm, k) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "ddirch") return(c(0, 1))
  if (d$dist %in% c("dmnorm", mat_dists)) return(c(-Inf, Inf))
  if (is_cat_dist(d$dist)) return(c(1, ncol(cat_prob_matrix(cm, k, cm$values))))
  tr_v <- cm$graph_plan$transforms[[d$target]]
  if (!is.null(tr_v) && !is.null(tr_v$support)) return(tr_v$support)
  base <- dist_entry(d$dist)$support
  lo <- if (is.na(base[1])) -Inf else base[1]
  hi <- if (is.na(base[2])) Inf else base[2]
  if (d$dist == "dunif") {
    args <- jaba.ir::ir_dist_args(d)
    a <- decl_args(cm, k, cm$values)
    if (!any(all.vars(args$min) %in% cm$est_vars)) lo <- max(lo, min(a$min))
    if (!any(all.vars(args$max) %in% cm$est_vars)) hi <- min(hi, max(a$max))
  }
  if (d$truncated) {
    rhs <- as.list(d$rhs)
    b <- decl_bounds(cm, k, cm$values)
    if (!any(all.vars(rhs$lower_) %in% cm$est_vars)) lo <- max(lo, min(b$lower))
    if (!any(all.vars(rhs$upper_) %in% cm$est_vars)) hi <- min(hi, max(b$upper))
  }
  c(lo, hi)
}

# 線性預測式在 v 上是不是仿射，而且尺度（sd、size）不依賴 v
# 先用 jaba.ir::ir_linear_form() 做零亂數符號判定；僅在含自訂 R 函數或動態索引時退回數值檢查
is_affine <- function(cm, v, child) {
  fam <- cm$families[[child$decl]]
  scale_exprs <- Filter(Negate(is.null), list(fam$scale, fam$size, fam$tau))
  scales_free <- !any(vapply(scale_exprs, \(se) v %in% all.vars(se), logical(1)))
  if (!isTRUE(child$dynamic)) {
    lf <- jaba.ir::ir_linear_form(fam$eta, v, env = cm$input_env)
    if (scales_free && lf$ok && lf$single_elem && all(expr_call_heads(fam$eta) %in% std_ast_funs)) {
      coef0 <- suppressWarnings(tryCatch(affine_coef(cm, v, child, cm$values), error = function(e) NULL))
      if (!is.null(coef0) && all(is.finite(coef0$c0)) && all(is.finite(coef0$c1))) {
        s_ok <- all(vapply(scale_exprs, \(se) {
          sv <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, se, cm$values), error = function(e) NA_real_))
          all(is.finite(sv))
        }, logical(1)))
        if (s_ok) return(TRUE)
      }
    }
    if ((!scales_free || !lf$ok || !lf$single_elem) &&
        all(expr_call_heads(fam$eta) %in% std_ast_funs) &&
        all(unlist(lapply(scale_exprs, expr_call_heads)) %in% std_ast_funs)) {
      return(FALSE)
    }
  }
  s <- block_support(cm, defining_decl(cm, v))
  for (state in 1:2) {
    values <- jitter_values(cm, cm$values, include_discrete = TRUE)
    child <- child_at(cm, child, values)
    if (is.null(child$elem)) return(FALSE)
    n <- length(values[[v]])
    rows <- !is.na(child$elem)
    coef <- suppressWarnings(tryCatch(affine_coef(cm, v, child, values), error = function(e) NULL))
    if (is.null(coef) || !all(is.finite(coef$c0)) || !all(is.finite(coef$c1))) return(FALSE)
    # 涵蓋正負兩側（且留在支撐內），避免純量 abs(v) 或 sqrt(v) 造成假陽性或 NaN 當機
    u <- if (is.finite(s[1]) && is.finite(s[2])) {
      stats::runif(n, s[1] + 0.1 * (s[2] - s[1]), s[2] - 0.1 * (s[2] - s[1]))
    } else if (is.finite(s[1]) && s[1] >= 0) {
      s[1] + stats::runif(n, 0.2, 3.0)
    } else if (is.finite(s[2]) && s[2] <= 0) {
      s[2] - stats::runif(n, 0.2, 3.0)
    } else {
      (if (state == 1) -1 else 1) * stats::runif(n, 0.3, 2.5)
    }
    if (is.finite(s[1]) && s[1] < 0 && !is.finite(s[2])) {
      u <- if (state == 1) stats::runif(n, s[1] * 0.8, s[1] * 0.1) else stats::runif(n, 0.3, 2.5)
    }
    values_u <- values
    values_u[[v]][] <- u
    eta_u <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, fam$eta, values_u)[rows], error = function(e) NA_real_))
    pred <- coef$c0 + coef$c1 * u[child$elem[rows]]
    if (!all(is.finite(eta_u)) || !all(is.finite(pred))) return(FALSE)
    if (max(abs(eta_u - pred)) > 1e-8 * (1 + max(abs(eta_u)))) return(FALSE)
    for (scale_expr in Filter(Negate(is.null), list(fam$scale, fam$size, fam$tau))) {
      s0 <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, scale_expr, values), error = function(e) NA_real_))
      s_u <- suppressWarnings(tryCatch(eval_decl(cm, child$decl, scale_expr, values_u), error = function(e) NA_real_))
      if (!all(is.finite(s0)) || !all(is.finite(s_u)) || max(abs(s0 - s_u)) > 0) return(FALSE)
    }
  }
  TRUE
}

# eta = c0 + c1 * v[elem]：在支撐內取兩個不同點求 c0 與 c1（避免下界 > 0 時把 v 設成 0 跑到定義域外）
affine_coef <- function(cm, v, child, values) {
  fam <- cm$families[[child$decl]]
  rows <- used_rows(child$elem)
  s <- block_support(cm, defining_decl(cm, v))
  t0 <- if (is.finite(s[1]) && is.finite(s[2])) 0.25 * s[1] + 0.75 * s[2] else if (is.finite(s[1]) && s[1] > 0) s[1] + 0.5 else if (is.finite(s[2]) && s[2] < 1) s[2] - 1.5 else 0
  t1 <- if (is.finite(s[1]) && is.finite(s[2])) 0.75 * s[1] + 0.25 * s[2] else t0 + 1
  if (t0 == 0 && t1 == 1) {
    values[[v]][] <- 0
    eta0 <- eval_decl(cm, child$decl, fam$eta, values)
    values[[v]][] <- 1
    eta1 <- eval_decl(cm, child$decl, fam$eta, values)
    eta0 <- pick(eta0, rows)
    return(list(c0 = eta0, c1 = pick(eta1, rows) - eta0))
  }
  values[[v]][] <- t0
  eta0 <- pick(eval_decl(cm, child$decl, fam$eta, values), rows)
  values[[v]][] <- t1
  eta1 <- pick(eval_decl(cm, child$decl, fam$eta, values), rows)
  c1 <- (eta1 - eta0) / (t1 - t0)
  list(c0 = eta0 - c1 * t0, c1 = c1)
}

# 其他估計變數加一點擾動（嚴格留在支撐與 ordered() 錐內，且不漏掉零初值的單側有界變數）
jitter_values <- function(cm, values, include_discrete = FALSE) {
  for (w in cm$est_vars) {
    x <- values[[w]]
    k <- defining_decl(cm, w)
    d <- cm$ir$decls[[k]]
    if (is_discrete_var(cm, w)) {
      if (include_discrete) {
        n_lv <- if (d$dist == "dbern") 2L else ncol(cat_prob_matrix(cm, k, values))
        values[[w]][] <- if (d$dist == "dbern") stats::rbinom(length(x), 1, 0.5) else sample.int(max(2L, n_lv), length(x), TRUE)
      }
      next
    }
    if (d$dist %in% c("ddirch", mat_dists)) next
    s <- block_support(cm, k)
    lo <- rep(s[1], length(x))
    hi <- rep(s[2], length(x))
    if (d$truncated) {
      bd <- decl_bounds(cm, k, values)
      e <- cm$elem_of_row[[k]]
      lo[e] <- pmax(lo[e], bd$lower)
      hi[e] <- pmin(hi[e], bd$upper)
    }
    x_new <- vapply(seq_along(x), \(j) {
      sj <- c(lo[j], hi[j])
      uj <- to_free(x[j], sj)
      if (!is.finite(uj)) uj <- 0
      from_free(uj + stats::rnorm(1, 0, 0.3), sj)
    }, numeric(1))
    if (w %in% names(cm$ordered)) {
      ord <- cm$ordered[[w]]
      for (idx in split(seq_along(x_new), ord$slice)) x_new[idx] <- sort(x_new[idx])
    }
    values[[w]][] <- x_new
  }
  enforce_fixed(cm, values)
}

#' @export
print.jaba_cond_plan <- function(x, ...) {
  rows <- lapply(x, \(b) {
    kids <- vapply(c(b$children, b$mvn_children), \(ch) sprintf("%s (%s)", ch$target, ch$type), character(1))
    data.frame(
      block = b$var,
      n = b$n_elem,
      support = sprintf("(%s, %s)", b$support[1], b$support[2]),
      children = paste(kids, collapse = ", "),
      update = b$update
    )
  })
  tab <- do.call(rbind, rows)
  cat("jaba.cond plan: one block per variable\n")
  print(tab, row.names = FALSE)
  invisible(x)
}


# 一列讀到區塊好幾個元素時：同一列讀到的元素連成一個單位（例如一題的所有步驟）。
# 區塊用 MH（Gibbs）或逐座標牛頓（ECM）更新，每次只動每個單位的第 h 個元素，
# 目標函數是單位的總和（先驗加上讀到這個單位的列）
plan_unit_block <- function(cm, v, prior_decl, children) {
  n <- cm$ir$decls[[prior_decl]]$n_rows
  parent <- seq_len(n)
  find <- function(i) {
    while (parent[i] != i) i <- parent[i]
    i
  }
  for (ch in children) {
    if (!isTRUE(ch$multi)) next
    # 每列的第一個元素和同列的其他元素連在一起。同一組元素會在很多列重複出現，只看不同的配對
    first <- ch$row_elem[match(ch$row, ch$row)]
    new <- which(!duplicated(first * (n + 1) + ch$row_elem) & first != ch$row_elem)
    for (i in new) {
      r <- find(first[i])
      s <- find(ch$row_elem[i])
      if (s != r) parent[s] <- r
    }
  }
  # ordered() 耦合的相鄰元素也合併進同一個單位，避免同時提議後逐元素接受跳出排序錐或破壞細緻平衡
  ord <- cm$ordered[[v]]
  if (!is.null(ord)) {
    for (i in seq_along(ord$lo)) {
      r <- find(ord$lo[i])
      s <- find(ord$hi[i])
      if (s != r) parent[s] <- r
    }
  }
  root <- vapply(seq_len(n), find, integer(1))
  unit <- match(root, unique(root))
  pos <- stats::ave(seq_len(n), unit, FUN = seq_along)
  children <- lapply(children, \(ch) {
    if (isTRUE(ch$multi)) {
      first <- ch$row_elem[!duplicated(ch$row)]
      ch$unit_row <- rep(NA_integer_, length(ch$elem))
      ch$unit_row[unique(ch$row)] <- unit[first]
    } else if (isTRUE(ch$dynamic)) {
      if (max(unit) > 1) {
        stop(sprintf("jaba.cond: `%s` has multiple coupled units and is read through a discrete index", v), call. = FALSE)
      }
      ch$unit_row <- rep(NA_integer_, length(ch$elem))
    } else {
      ch$unit_row <- unit[ch$elem]
    }
    ch
  })
  sup <- block_support(cm, prior_decl)
  tr_v <- cm$graph_plan$transforms[[v]]
  ord_tr <- if (!is.null(ord) && !is.null(tr_v) && identical(tr_v$kind, "ordered") && !is.finite(sup[2])) {
    lo <- tr_v$info$lower %||% -Inf
    is_log <- logical(n)
    for (pos_b in tr_v$info$blocks) {
      if (is.finite(lo)) is_log[pos_b[1L]] <- TRUE
      if (length(pos_b) > 1L) is_log[pos_b[-1L]] <- TRUE
    }
    list(blocks = tr_v$info$blocks, lower = lo, is_log = is_log)
  }
  list(var = v, prior_decl = prior_decl, n_elem = n, children = children, update = "mh",
    support = sup, ordered_tr = ord_tr, unit = unit, n_unit = max(unit), pos = pos)
}

# 單位區塊每個單位的對數條件密度（不含擴充變數）
unit_logtarget <- function(cm, b, values, rows_ll = NULL) {
  out <- order_penalty(cm, b, values[[b$var]])
  out <- out + sum_by(decl_loglik(cm, b$prior_decl, values), b$unit[cm$elem_of_row[[b$prior_decl]]], b$n_unit)
  for (ch in b$children) {
    ur <- if (isTRUE(ch$dynamic)) {
      ca <- child_at(cm, ch, values)
      if (is.null(ca$elem)) stop(sprintf("jaba.cond: dynamic index on `%s` reads multiple elements per row", b$var), call. = FALSE)
      b$unit[ca$elem]
    } else {
      ch$unit_row
    }
    out <- out + loglik_by(cm, ch$decl, values, ur, b$n_unit)
  }
  out
}
