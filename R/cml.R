# 條件最大概似（CML）與貝氏 CML ------------------------------------------------------
#
# Rasch 家族（Rasch、PCM、RSM、LLTM：能力只以 theta[person] 進入、斜率是 1）中，總分是能力的
# 充分統計量。以總分為條件時能力消去，題目參數的條件概似是
#   log CL(delta) = -sum_i sum_l delta_il m_il - sum_g sum_r n_gr log gamma_gr(delta)，
# m_il 是第 i 題得分 >= l 的人數，gamma_gr 是作答型態 g（一組題目）總分 r 的初等對稱函數，
# n_gr 是型態 g 總分 r 的人數。CL 只能決定 delta 的相對位置，要用 fix() 固定一個元素。
#
# - cond_ecm()：prior = "ml" 是 CML，"map" 是 CL 乘上先驗的後驗眾數（牛頓法），附資訊矩陣的標準誤
# - cond_gibbs()：題目參數以 CL 乘上先驗為目標，逐元素隨機漫步 MH（Gibbs-within-MH）。
#   CL 不能拆成各題的乘積，所以逐元素依序接受。題目參數的超參數照原來的計畫更新
#
# 每一列的步驟參數 delta 由模型算出：部分給分是 cut - eta(theta = 0)，Bernoulli 是 -logit(theta = 0)，
# 所以 b[item] + c[step]（RSM）、設計矩陣乘權重（LLTM）都可以。哪幾列是同一題由 delta 的值分組。

cml_setup <- function(cm, latent, any_slope = FALSE) {
  if (!latent %in% cm$est_vars) stop(sprintf("jaba.cond: cml = `%s` is not an estimated variable", latent), call. = FALSE)
  decls <- cm$ir$decls
  reads <- lapply(decls, \(d) unique(unlist(lapply(jaba.ir::ir_dist_args(d), all.vars))))
  readers <- which(vapply(seq_along(decls), \(k) decls[[k]]$type == "stoch" && latent %in% reads[[k]], logical(1)))
  if (length(readers) != 1 || decls[[readers]]$target %in% cm$est_vars) {
    stop(sprintf("jaba.cond: CML needs `%s` to be read by exactly one observed declaration", latent), call. = FALSE)
  }
  k <- readers
  d <- decls[[k]]
  rt <- jaba.ir::ir_rasch_trait(cm$ir, k, latent, any_slope = any_slope, est_vars = cm$est_vars, templates = list())
  if (!rt$ok) {
    if (identical(rt$reason, "non-unit disc")) {
      stop("jaba.cond: CML needs the Rasch family; remove disc (the slope must be 1)", call. = FALSE)
    }
    if (identical(rt$reason, "unsupported distribution")) {
      stop("jaba.cond: CML is available for partial_credit() without disc and bernoulli(logit = )", call. = FALSE)
    }
    if (!any_slope || !all(expr_call_heads(jaba.ir::ir_dist_args(d)$eta %||% jaba.ir::ir_dist_args(d)$prob) %in% std_ast_funs)) {
      stop(sprintf("jaba.cond: CML needs `%s` to enter as %s[person] with slope 1", latent, latent), call. = FALSE)
    }
  }
  pred <- rt$pred
  cut <- rt$cut
  unit_slope <- rt$ok && is.numeric(rt$c1) && length(rt$c1) == 1L && isTRUE(abs(rt$c1 - 1) < 1e-12)
  if (!unit_slope) {
    stop(sprintf("jaba.cond: CML needs `%s` to enter as %s[person] with slope 1", latent, latent), call. = FALSE)
  }
  # 符號層已證明 pred = c0 + 1 * latent[idx] 且 cut 不讀 latent：直接在 cm$values 取每列對應的人編號（零 jitter_values）
  v0 <- cm$values
  v0[[latent]][] <- 0
  v1 <- v0
  v1[[latent]][] <- seq_along(v1[[latent]])
  person <- eval_decl(cm, k, pred, v1) - eval_decl(cm, k, pred, v0)
  ok <- all(is.finite(person)) && all(abs(person - round(person)) < 1e-8) && all(round(person) >= 1)
  if (!ok) stop(sprintf("jaba.cond: CML needs `%s` to enter as %s[person] with slope 1", latent, latent), call. = FALSE)
  person <- as.integer(round(person))

  # theta 與只服務它的超參數不估計
  excluded <- latent
  repeat {
    add <- Filter(\(v) {
      users <- which(vapply(reads, \(r) v %in% r, logical(1)))
      length(users) > 0 && all(vapply(decls[users], \(dd) dd$target %in% excluded, logical(1)))
    }, setdiff(cm$est_vars, excluded))
    if (length(add) == 0) break
    excluded <- c(excluded, add)
  }
  item_vars <- setdiff(intersect(unique(c(all.vars(pred), all.vars(cut))), cm$est_vars), excluded)
  if (length(item_vars) == 0) stop("jaba.cond: CML found no item parameters", call. = FALSE)
  for (v in item_vars) {
    if (v %in% names(cm$ordered)) stop(sprintf("jaba.cond: ordered() on `%s` is not supported with CML", v), call. = FALSE)
    kp <- which(vapply(decls, \(dd) dd$target == v && dd$type == "stoch", logical(1)))[1]
    if (!is.na(kp) && decls[[kp]]$dist %in% c("dcat", "dcatlogit", "dbern", "dbin", "dpois", "ddirch", mat_dists)) {
      stop(sprintf("jaba.cond: CML item parameter `%s` cannot have a %s prior", v, decls[[kp]]$dist), call. = FALSE)
    }
  }
  supports <- lapply(item_vars, \(v) var_support(cm, v))
  names(supports) <- item_vars

  out <- list(latent = latent, decl = k, dist = d$dist, pred = pred, cut = cut, excluded = excluded,
    item_vars = item_vars, support = supports)
  # 哪幾列是同一題：兩組一般位置的參數下 delta 都相同
  wiggle <- function(f) {
    vals <- cm$values
    for (v in item_vars) {
      n <- length(vals[[v]])
      vals[[v]][] <- from_free(to_free(vals[[v]], supports[[v]]) + 0.3 * f(seq_len(n)), supports[[v]])
    }
    vals
  }
  D1 <- cml_delta_rows(cm, out, wiggle(\(s) sin(1.7 * s)))
  D2 <- cml_delta_rows(cm, out, wiggle(\(s) cos(2.3 * s + 0.5)))
  item <- combine_codes(round(cbind(D1, D2), 8))
  # LLTM 等設計矩陣模型可能讓兩道不同的題目有完全相同的 delta：同一人內按出現次序拆開
  if (ncol(d$grid) >= 2 || sum(lengths(cm$values[item_vars])) < max(tabulate(person))) {
    occ <- stats::ave(person, person, item, FUN = seq_along)
    if (any(occ > 1)) item <- combine_codes(cbind(item, occ))
  }
  J <- max(item)
  L <- ncol(D1)
  rep_rows <- match(seq_len(J), item)
  cm_rep <- cm
  cm_rep$ir$decls[[k]]$grid <- d$grid[rep_rows, , drop = FALSE]
  cm_rep$ir$decls[[k]]$n_rows <- J
  cm_rep$grid_cols[[k]] <- as.list(as.data.frame(cm_rep$ir$decls[[k]]$grid))
  cm_rep$prog <- new.env(parent = emptyenv())
  out$cm_rep <- cm_rep

  # 作答資料：人 x 題的得分（0 到 L），沒作答是 NA
  x <- decl_target(cm, k, cm$values)
  score <- if (d$dist == "dpcm") x - 1 else x
  if (anyDuplicated((person * (J + 1) + item)[!is.na(score)])) {
    stop("jaba.cond: CML needs at most one response per person and item", call. = FALSE)
  }
  N <- length(cm$values[[latent]])
  X <- matrix(NA_real_, N, J)
  X[cbind(person, item)[!is.na(score), , drop = FALSE]] <- score[!is.na(score)]
  seen <- which(rowSums(!is.na(X)) > 0)
  X <- X[seen, , drop = FALSE]
  out$m <- vapply(seq_len(L), \(l) colSums(X >= l, na.rm = TRUE), numeric(J))
  out$m <- matrix(out$m, J, L)
  obs <- !is.na(X)
  groups <- split(seq_len(nrow(X)), combine_codes(obs))
  out$patterns <- lapply(groups, \(g) which(obs[g[1], ]) - 1L)
  out$counts <- lapply(groups, \(g) {
    r <- rowSums(X[g, , drop = FALSE], na.rm = TRUE)
    as.numeric(tabulate(r + 1, nbins = sum(obs[g[1], ]) * L + 1))
  })
  names(out$patterns) <- names(out$counts) <- NULL
  # 每個人的作答型態與總分（沒有作答的人是 NA）
  out$person_pattern <- out$person_score <- rep(NA_integer_, N)
  for (g in seq_along(groups)) out$person_pattern[seen[groups[[g]]]] <- g
  out$person_score[seen] <- as.integer(rowSums(X, na.rm = TRUE))
  out$X <- X
  out$J <- J
  out$L <- L
  out$item_of_row <- item
  # 目標裡的其他項：題目參數自己的先驗，以及其他讀到題目參數的宣告
  out$other_decls <- which(vapply(seq_along(decls), \(kk) kk != k && decls[[kk]]$type == "stoch" &&
    (decls[[kk]]$target %in% item_vars || any(item_vars %in% reads[[kk]])), logical(1)))
  out
}

# 每一列的步驟參數（列 x L）
cml_delta_rows <- function(cm, cml, values) {
  k <- cml$decl
  values[[cml$latent]][] <- 0
  e0 <- eval_decl(cm, k, cml$pred, values)
  if (is.null(cml$cut)) return(matrix(-e0, ncol = 1))
  eval_decl_mat(cm, k, cml$cut, values) - e0
}

# 每一題的步驟參數（J x L）
cml_delta <- function(cml, values) cml_delta_rows(cml$cm_rep, cml, values)

cml_loglik <- function(cml, values) {
  delta <- cml_delta(cml, values)
  if (any(!is.finite(delta))) return(-Inf)
  .cml_loglik(dbl(delta), dbl(cml$m), cml$patterns, cml$counts)
}

# CL 加上題目參數的先驗（prior = FALSE 時只有 CL）
cml_logpost <- function(cm, values, prior = TRUE) {
  cml <- cm$cml
  out <- cml_loglik(cml, values)
  if (prior) for (kk in cml$other_decls) out <- out + sum(decl_loglik(cm, kk, values))
  out
}

var_support <- function(cm, v) {
  k <- which(vapply(cm$ir$decls, \(d) d$target == v && d$type == "stoch", logical(1)))
  block_support(cm, k)
}

# Gibbs：題目參數逐元素的隨機漫步 MH，目標是 CL 乘上先驗
cml_step <- function(cm, b, state) {
  values <- state$values
  lp <- cml_logpost(cm, values)
  for (v in b$vars) {
    s <- b$support[[v]]
    for (e in which(b$free[[v]])) {
      u <- to_free(values[[v]][e], s)
      u_new <- u + state$step[[v]][e] * stats::rnorm(1)
      vn <- values
      vn[[v]][e] <- from_free(u_new, s)
      lp_new <- cml_logpost(cm, vn)
      r <- lp_new + log_jacobian(u_new, s) - lp - log_jacobian(u, s)
      acc <- in_open_support(vn[[v]][e], s) && is.finite(lp_new) && !is.na(r) && (r >= 0 || log(stats::runif(1)) < r)
      if (acc) {
        values <- vn
        lp <- lp_new
      }
      state$accepted[[v]][e] <- state$accepted[[v]][e] + acc
      state$tries[[v]][e] <- state$tries[[v]][e] + 1
      state$batch_accepted[[v]][e] <- state$batch_accepted[[v]][e] + acc
      state$batch_tries[[v]][e] <- state$batch_tries[[v]][e] + 1
    }
  }
  state$values <- values
  state
}

# CML（prior = "ml"）或 CL 乘上先驗的後驗眾數（"map"）
cml_mode <- function(cm, plan, prior, init, max_iter) {
  b <- plan$.cml
  hyper <- setdiff(cm$est_vars, c(cm$cml$excluded, cm$cml$item_vars))
  if (prior == "map" && length(hyper) > 0) {
    stop(sprintf("jaba.cond: cond_ecm() with cml cannot estimate the hyperparameter `%s`; use cond_gibbs()", hyper[1]), call. = FALSE)
  }
  init <- if (identical(init, cm$values)) enforce_fixed(cm, init) else grid_init(cm, init)
  pack <- function(values) unlist(lapply(b$vars, \(v) to_free(values[[v]][b$free[[v]]], b$support[[v]])))
  unpack <- function(u) {
    values <- init
    at <- 0
    for (v in b$vars) {
      idx <- which(b$free[[v]])
      values[[v]][idx] <- from_free(u[at + seq_along(idx)], b$support[[v]])
      at <- at + length(idx)
    }
    values
  }
  f <- function(u) {
    out <- cml_logpost(cm, unpack(u), prior = prior == "map")
    if (is.finite(out)) out else -1e300
  }
  fit <- cml_newton(cm, pack(init), unpack, f, prior, max_iter, b = b) %||% cml_bfgs(pack(init), f, max_iter)
  u <- fit$u
  H <- fit$H
  values <- unpack(u)
  V <- tryCatch(solve(-H), error = function(e) matrix(NA_real_, length(u), length(u)))
  sd_u <- sqrt(ifelse(diag(V) < 0, NA, diag(V)))  # 非正定時給 NA，不靜默變成 0
  se <- list()
  at <- 0
  for (v in b$vars) {
    idx <- which(b$free[[v]])
    s <- b$support[[v]]
    out <- array(0, dim(values[[v]]) %||% length(values[[v]]))
    out[idx] <- sd_u[at + seq_along(idx)] * exp(log_jacobian(u[at + seq_along(idx)], s))
    se[[v]] <- out
    at <- at + length(idx)
  }
  structure(list(values = values, objective = f(u), converged = fit$converged,
    iterations = fit$iterations, gradient = max(abs(fit$g)), method = fit$method, se = se,
    delta = cml_delta(cm$cml, values), prior = prior, cm = cm, plan = plan),
    class = "jaba_cond_cml")
}

# 牛頓法：條件概似的梯度與資訊矩陣由公式算（src/cml.cpp），再經過 delta 對參數的導數換到無界尺度。
# delta 對參數是一次式時（Rasch、PCM、RSM、LLTM 沒有轉換的參數）條件概似是凹函數，牛頓步加減半一定上升。
# 難度範圍大到要用對數尺度時回傳 NULL，呼叫端改用 cml_bfgs()
cml_newton <- function(cm, u, unpack, f, prior, max_iter, h = 1e-5, ridge0 = 0, b = NULL) {
  cml <- cm$cml
  p <- length(u)
  if (p == 0) return(list(u = u, g = numeric(0), H = matrix(0, 0, 0), converged = TRUE, iterations = 0, method = "newton"))
  delta <- function(u) as.vector(cml_delta(cml, unpack(u)))
  score <- function(u, hess) {
    d <- cml_delta(cml, unpack(u))
    if (any(!is.finite(d))) return(NULL)
    s <- .cml_score(dbl(d), dbl(cml$m), cml$patterns, cml$counts, hess)
    if (s$ok) s
  }
  jac <- function(u) {
    vapply(seq_len(p), \(k) {
      e <- replace(numeric(p), k, h)
      (delta(u + e) - delta(u - e)) / (2 * h)
    }, numeric(cml$J * cml$L))
  }
  # delta 是不是 u 的一次式：兩個方向各走一大步，和一階展開比
  J <- matrix(jac(u), ncol = p)
  linear <- all(vapply(c(0.7, -1.3), \(a) {
    e <- a * sin(seq_len(p) * 1.7 + 0.4)
    isTRUE(all.equal(delta(u + e), delta(u) + as.vector(J %*% e), tolerance = 1e-7))
  }, logical(1)))
  if (linear) J[abs(J) < 1e-9] <- 0
  prior_part <- if (prior == "map") cml_prior_derivs(cm, unpack, b = b) else \(u, hess) list(g = 0, H = 0)
  derivs <- function(u, hess = TRUE) {
    s <- score(u, hess)
    if (is.null(s)) return(NULL)
    if (!linear) J <<- matrix(jac(u), ncol = p)
    pr <- prior_part(u, hess)
    out <- list(g = as.vector(crossprod(J, as.vector(s$grad))) + pr$g)
    if (hess) out$H <- -crossprod(J, s$info %*% J) + pr$H
    out
  }
  now <- derivs(u)
  if (is.null(now) || !all(is.finite(now$g))) return(NULL)
  f0 <- f(u)
  done <- FALSE
  it <- 0
  while (it < min(max_iter, 200)) {
    if (max(abs(now$g)) < 1e-7) {
      done <- TRUE
      break
    }
    it <- it + 1
    # 有題目的某一步沒有人通過（或都通過）時 ML 在無窮遠，資訊矩陣會接近奇異：加一點對角線
    A <- -now$H
    if (!all(is.finite(A))) return(NULL)
    ridge <- ridge0 * max(abs(diag(A)))
    R <- NULL
    for (tr in 1:30) {
      R <- tryCatch(chol(A + diag(ridge, p)), error = function(e) NULL)
      if (!is.null(R)) break
      ridge <- max(10 * ridge, 1e-8 * max(abs(diag(A)), 1))
      if (!is.finite(ridge)) break
    }
    if (is.null(R)) return(NULL)
    step <- backsolve(R, forwardsolve(t(R), now$g))
    if (!all(is.finite(step))) return(NULL)
    gain <- sum(step * now$g)
    # 預期的增量已經在捨入誤差以下
    if (gain < 1e-13 * (1 + abs(f0))) {
      if (f(u + step) >= f0) {
        nxt <- derivs(u + step)
        if (!is.null(nxt)) {
          u <- u + step
          now <- nxt
        }
      }
      done <- max(abs(now$g)) < 1e-5 && (ridge0 > 0 || ridge == 0)
      break
    }
    a <- min(1, 5 / max(abs(step)))
    repeat {
      f1 <- f(u + a * step)
      if (f1 >= f0) break
      a <- a / 2
      if (a < 1e-10) break
    }
    if (a < 1e-10) break
    u <- u + a * step
    f0 <- f1
    now <- derivs(u)
    if (is.null(now) || !all(is.finite(now$g))) return(NULL)
  }
  if (!linear) {
    # 參數有非線性轉換時，標準誤要用真正的二階導數：對梯度做差分
    H <- matrix(0, p, p)
    for (k in seq_len(p)) {
      e <- replace(numeric(p), k, 1e-4)
      dp <- derivs(u + e, FALSE)
      dm <- derivs(u - e, FALSE)
      if (is.null(dp) || is.null(dm)) return(NULL)
      H[, k] <- (dp$g - dm$g) / 2e-4
    }
    now$H <- (H + t(H)) / 2
  }
  list(u = u, g = now$g, H = matrix(now$H, p), converged = done, iterations = it, method = "newton")
}

# 先驗部分在無界尺度上的梯度與 Hessian。每個元素各自獨立的先驗（最常見）同時移動所有元素，
# 只要求值三次。讀到別的題目參數的先驗（階層式）或向量先驗逐元素差分
cml_prior_derivs <- function(cm, unpack, h = 1e-4, b = NULL) {
  cml <- cm$cml
  own <- Filter(\(kk) {
    d <- cm$ir$decls[[kk]]
    d$target %in% cml$item_vars && !d$dist %in% vec_dists &&
      !any(unlist(lapply(jaba.ir::ir_dist_args(d), all.vars)) %in% cml$item_vars) &&
      length(cm$elem_of_row[[kk]]) == d$n_rows
  }, cml$other_decls)
  rest <- setdiff(cml$other_decls, own)
  # 每個 u 對應到哪個變數的哪個元素
  free <- (b %||% cond_plan(cm)$.cml)$free
  tab <- do.call(rbind, lapply(names(free), \(v) data.frame(var = v, elem = which(free[[v]]))))
  row_lp <- function(u) {
    values <- unpack(u)
    out <- numeric(length(u))
    for (kk in own) {
      ll <- decl_loglik(cm, kk, values)
      at <- match(paste(cm$ir$decls[[kk]]$target, cm$elem_of_row[[kk]]), paste(tab$var, tab$elem))
      ok <- !is.na(at)
      out[at[ok]] <- out[at[ok]] + ll[ok]
    }
    out
  }
  f <- function(u) sum(vapply(rest, \(kk) sum(decl_loglik(cm, kk, unpack(u))), numeric(1)))
  function(u, hess) {
    a <- row_lp(u + h)
    b <- row_lp(u - h)
    g <- (a - b) / (2 * h)
    H <- if (hess) diag((a - 2 * row_lp(u) + b) / h^2, length(u)) else 0
    if (length(rest) > 0) {
      g <- g + num_grad(f, u)
      if (hess) H <- H + stats::optimHess(u, f)
    }
    list(g = g, H = H)
  }
}

# 對數尺度的條件概似加數值差分：慢，只在 cml_newton() 不能用時用
cml_bfgs <- function(u0, f, max_iter) {
  opt <- stats::optim(u0, f, method = "BFGS", control = list(fnscale = -1, reltol = 1e-15, maxit = max_iter))
  H <- stats::optimHess(opt$par, f)
  u <- opt$par
  for (it in 1:5) {
    g <- num_grad(f, u)
    if (max(abs(g)) < 1e-7) break
    step <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(step)) break
    if (f(u - step) >= f(u)) u <- u - step else break
    H <- stats::optimHess(u, f)
  }
  list(u = u, g = num_grad(f, u), H = H, converged = opt$convergence == 0, iterations = opt$counts[[1]], method = "bfgs")
}

num_grad <- function(f, u, h = 1e-5) {
  vapply(seq_along(u), \(j) {
    e <- replace(numeric(length(u)), j, h)
    (f(u + e) - f(u - e)) / (2 * h)
  }, numeric(1))
}

#' @export
print.jaba_cond_cml <- function(x, ...) {
  what <- if (x$prior == "ml") "conditional ML" else "posterior mode (conditional likelihood x prior)"
  cat(sprintf("jaba.cond %s: converged = %s, objective = %.6f, max |gradient| = %.1e\n",
    what, x$converged, x$objective, x$gradient))
  cat(sprintf("%d items, %d steps per item, %d response patterns\n", x$cm$cml$J, x$cm$cml$L, length(x$cm$cml$patterns)))
  invisible(x)
}
