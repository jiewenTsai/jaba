# ECM 的起始值 --------------------------------------------------------------------------
#
# 多群組或縱貫資料的部分給分模型，各群的能力差很多，靠共同題目一群一群連起來。從難度全是 0 出發，
# EM 每一步只把資訊傳到相鄰的群，要走幾千步。條件概似不需要能力的分配，所以先用它得到難度：
#   1. CML 給難度的相對位置（斜率是要估的參數時當成 1）
#   2. 每個人的能力取平坦先驗下的事後平均，只看作答型態與總分。能力先驗平均是常數的那些人決定原點
#   3. 難度固定，先估先驗的參數（各群平均、變異），再交給 ECM 一起估

#' Starting values from the conditional likelihood
#'
#' For a partial credit or Rasch-type model whose ability prior has estimated
#' parameters (group means and variances, a latent regression), starting ECM
#' from zero difficulties can take thousands of iterations, because the groups
#' are linked only through their common items. `cond_start()` first estimates
#' the difficulties by conditional maximum likelihood, which needs no ability
#' distribution, sets the origin from the persons whose prior mean is fixed,
#' and then estimates the parameters of the ability prior with the
#' difficulties held. An estimated slope counts as 1 in the first step.
#'
#' [cond_ecm()] calls it when `init` is not given. For Gibbs sampling pass the
#' result as `init`.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param collapse Group persons with the same posterior, as in [cond_ecm()].
#' @return Starting values in the form of `cm$values`; `cm$values` itself when
#'   the model is outside this scope.
#' @export
cond_start <- function(cm, plan = cond_plan(cm), collapse = TRUE) {
  out <- tryCatch(keep_seed(start_cml(cm, plan, collapse)), error = function(e) NULL)
  out %||% cm$values
}

start_cml <- function(cm, plan, collapse = TRUE) {
  latent <- cm$latent$quadrature
  if (length(latent) != 1 || length(cm$latent$sum) > 0 || !is.null(cm$cml)) return(NULL)
  lb <- plan[[latent]]
  if (!varying_normal_prior(cm, lb)) return(NULL)
  cml <- cml_setup(cm, latent, any_slope = TRUE)
  cm1 <- cm
  cm1$cml <- cml
  free <- lapply(cml$item_vars, \(v) free_mask(cm, v, length(cm$values[[v]])))
  names(free) <- cml$item_vars
  # 只處理難度直接以加法進入、支撐是整條實數線的情況
  if (!all(vapply(cml$support, \(s) identical(from_free(0.37, s), 0.37), logical(1)))) return(NULL)
  sizes <- vapply(free, sum, numeric(1))
  unpack <- function(u) {
    values <- cm$values
    at <- 0
    for (v in cml$item_vars) {
      values[[v]][free[[v]]] <- u[at + seq_len(sizes[[v]])]
      at <- at + sizes[[v]]
    }
    values
  }
  u <- unlist(lapply(cml$item_vars, \(v) cm$values[[v]][free[[v]]]))
  f <- function(u) cml_loglik(cml, unpack(u))
  # 條件概似只決定相對位置，也可能有步驟沒有人通過：加很小的對角線
  fit <- cml_newton(cm1, u, unpack, f, "ml", 30, ridge0 = 1e-6)
  if (is.null(fit) || !all(is.finite(fit$u))) return(NULL)
  values <- unpack(pmax(pmin(fit$u, 15), -15))

  # 原點：整組難度能不能一起平移
  delta <- cml_delta(cml, values)
  th <- score_eap(cml, delta)
  a <- decl_args(cm, lb$prior_decl, cm$values)
  a_jit <- decl_args(cm, lb$prior_decl, jitter_values(cm, cm$values))
  n <- length(th)
  mean0 <- numeric(n)
  mean0[cm$elem_of_row[[lb$prior_decl]]] <- rep_len(a$mean, cm$ir$decls[[lb$prior_decl]]$n_rows)
  same <- logical(n)
  same[cm$elem_of_row[[lb$prior_decl]]] <- rep_len(a$mean == a_jit$mean, cm$ir$decls[[lb$prior_decl]]$n_rows)
  ref <- if (any(same & is.finite(th))) same & is.finite(th) else is.finite(th)
  shift <- mean(th[ref] - mean0[ref])
  if (all(unlist(free))) {
    for (v in cml$item_vars) {
      moved <- values
      moved[[v]][] <- moved[[v]] - shift
      if (max(abs(cml_delta(cml, moved) - (delta - shift))) < 1e-8) {
        values <- moved
        th <- th - shift
        break
      }
    }
  }
  values[[latent]][is.finite(th)] <- th[is.finite(th)]

  # 難度（與斜率）固定，只估能力先驗讀到的參數。固定的平均先放開，估完再整組平移回來
  px <- location_relax(cm, plan)
  cm2 <- px$cm %||% cm
  plan2 <- px$plan %||% plan
  setup <- ecm_setup(cm2, plan2, "ml", NULL)
  prior_vars <- unique(unlist(lapply(jaba.ir::ir_dist_args(cm$ir$decls[[lb$prior_decl]]), all.vars)))
  setup$params <- intersect(setup$params, prior_vars)
  setup$adaptive <- TRUE
  col <- if (isTRUE(collapse)) collapse_setup(cm2, plan2, setup)
  if (is.null(col)) col <- list(cm = cm2, plan = plan2, setup = setup)
  fit <- ecm_phases(col$cm, col$plan, col$setup, values, adapt_setup_numeric, 3, 50, 1e-2, TRUE, FALSE, 1, still = 0.02)
  if (is.null(px)) fit$values else px$back(fit$values)
}

# 參數擴展（PX-EM，Liu、Rubin 與 Wu，1998）的位置版：能力先驗的平均裡有一個元素用 fix() 固定時，
# 能力、難度、所有平均一起平移不改變概似，但固定住那個元素後 EM 沿這個方向每步只走一點點。
# 所以 ML 先在放開固定的模型上跑，收斂後平移回固定值。回傳放開後的模型、計畫，以及平移的函數。
# 平移不改變概似要用數值確認，任何一項不成立就回傳 NULL
#
# 檢查與放開後的計畫都要走過所有的列，而 cond_start() 與 cond_ecm() 各用一次，所以記住上次的結果
location_relax <- function(cm, plan) {
  key <- list(plan = plan, fixed = cm$fixed, values = cm$values)
  hit <- cm$memo$relax
  if (!is.null(hit) && identical(hit$key, key)) return(hit$out)
  out <- location_relax_impl(cm, plan)
  if (!is.null(cm$memo)) cm$memo$relax <- list(key = key, out = out)
  out
}

location_relax_impl <- function(cm, plan) {
  latent <- cm$latent$quadrature
  if (length(latent) != 1 || length(cm$latent$sum) > 0) return(NULL)
  lb <- plan[[latent]]
  prior <- cm$ir$decls[[lb$prior_decl]]
  if (is.null(lb) || prior$dist != "dnorm" || prior$truncated) return(NULL)
  mean_vars <- intersect(all.vars(jaba.ir::ir_dist_args(prior)$mean), names(cm$fixed))
  if (length(mean_vars) != 1) return(NULL)
  mu <- mean_vars
  at <- which(!free_mask(cm, mu, length(cm$values[[mu]])))
  if (length(at) != 1 || mu %in% names(cm$ordered)) return(NULL)
  children <- vapply(lb$children, `[[`, integer(1), "decl")
  decls <- cm$ir$decls
  # 概似裡的宣告（目標不是要估的變數）加上能力的先驗
  check <- which(vapply(seq_along(decls), \(k) decls[[k]]$type == "stoch" &&
    (k == lb$prior_decl || !decls[[k]]$target %in% cm$est_vars), logical(1)))
  total <- function(values) lapply(check, \(k) decl_loglik(cm, k, values))
  item_vars <- setdiff(intersect(unlist(lapply(children, \(k) lapply(jaba.ir::ir_dist_args(decls[[k]]), all.vars))), cm$est_vars),
    c(latent, mu))
  move <- function(values, v, sign, by) {
    values[[latent]][] <- values[[latent]] + by
    values[[mu]][] <- values[[mu]] + by
    values[[v]][] <- values[[v]] + sign * by
    values
  }
  base <- keep_seed({
    set.seed(20261222)
    jitter_values(cm, cm$values)
  })
  ll <- total(base)
  for (v in item_vars) {
    if (v %in% names(cm$fixed) || v %in% names(cm$ordered) || !identical(from_free(0.37, plan[[v]]$support), 0.37)) next
    for (sign in c(1, -1)) {
      if (!isTRUE(all.equal(total(move(base, v, sign, 0.731)), ll, tolerance = 1e-10))) next
      cm2 <- cm
      cm2$fixed[[mu]] <- NULL
      target <- cm$values[[mu]][at]
      return(list(cm = cm2, plan = cond_plan(cm2), back = \(values) {
        out <- move(values, v, sign, target - values[[mu]][at])
        out[[mu]][at] <- target
        out
      }))
    }
  }
  NULL
}

# 每個人在平坦（標準差 5 的常態）先驗下的能力事後平均。Rasch 家族只看作答型態與總分
score_eap <- function(cml, delta, grid = seq(-15, 15, by = 0.25)) {
  tau <- cbind(0, t(apply(delta, 1, cumsum)))
  if (cml$L == 1) tau <- cbind(0, delta)
  logden <- vapply(grid, \(t) {
    z <- sweep(-tau, 2, t * (0:cml$L), "+")
    m <- do.call(pmax, as.data.frame(z))
    m + log(rowSums(exp(z - m)))
  }, numeric(cml$J))
  logden <- matrix(logden, cml$J)
  out <- rep(NA_real_, length(cml$person_score))
  for (g in seq_along(cml$patterns)) {
    who <- which(cml$person_pattern == g)
    r <- cml$person_score[who]
    base <- -colSums(logden[cml$patterns[[g]] + 1, , drop = FALSE]) + stats::dnorm(grid, 0, 5, log = TRUE)
    for (s in unique(r)) {
      lp <- base + s * grid
      w <- exp(lp - max(lp))
      out[who[r == s]] <- sum(w * grid) / sum(w)
    }
  }
  out
}
