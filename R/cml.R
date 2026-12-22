# 條件最大概似（CML）與貝氏 CML ------------------------------------------------------
#
# Rasch 家族（Rasch、PCM、RSM、LLTM：能力只以 theta[person] 進入、斜率是 1）中，總分是能力的
# 充分統計量。以總分為條件時能力消去，題目參數的條件概似是
#   log CL(delta) = -sum_i sum_l delta_il m_il - sum_g sum_r n_gr log gamma_gr(delta)，
# m_il 是第 i 題得分 >= l 的人數，gamma_gr 是作答型態 g（一組題目）總分 r 的初等對稱函數，
# n_gr 是型態 g 總分 r 的人數。CL 只能決定 delta 的相對位置，要用 fix() 固定一個元素。
#
# - cond_ecm()：prior = "ml" 是 CML，"map" 是 CL 乘上先驗的後驗眾數（BFGS），附資訊矩陣的標準誤
# - cond_gibbs()：題目參數以 CL 乘上先驗為目標，逐元素隨機漫步 MH（Gibbs-within-MH）。
#   CL 不能拆成各題的乘積，所以逐元素依序接受。題目參數的超參數照原來的計畫更新
#
# 每一列的步驟參數 delta 由模型算出：部分給分是 cut - eta(theta = 0)，Bernoulli 是 -logit(theta = 0)，
# 所以 b[item] + c[step]（RSM）、設計矩陣乘權重（LLTM）都可以。哪幾列是同一題由 delta 的值分組。

cml_setup <- function(cm, latent) {
  if (!latent %in% cm$est_vars) stop(sprintf("jaba.cond: cml = `%s` is not an estimated variable", latent), call. = FALSE)
  decls <- cm$ir$decls
  reads <- lapply(decls, \(d) unique(unlist(lapply(jaba.ir::ir_dist_args(d), all.vars))))
  readers <- which(vapply(seq_along(decls), \(k) decls[[k]]$type == "stoch" && latent %in% reads[[k]], logical(1)))
  if (length(readers) != 1 || decls[[readers]]$target %in% cm$est_vars) {
    stop(sprintf("jaba.cond: CML needs `%s` to be read by exactly one observed declaration", latent), call. = FALSE)
  }
  k <- readers
  d <- decls[[k]]
  a <- jaba.ir::ir_dist_args(d)
  if (d$dist == "dpcm") {
    pred <- a$eta
    cut <- a$cut
    if (!is.null(a$disc) && !(is.numeric(a$disc) && all(a$disc == 1))) {
      stop("jaba.cond: CML needs the Rasch family; remove disc (the slope must be 1)", call. = FALSE)
    }
  } else if (d$dist == "dbern" && is.call(a$prob) && deparse1(a$prob[[1]]) %in% c("ilogit", "inv_logit", "plogis")) {
    pred <- a$prob[[2]]
    cut <- NULL
  } else {
    stop("jaba.cond: CML is available for partial_credit() without disc and bernoulli(logit = )", call. = FALSE)
  }
  # 能力只以 theta[person] 進入：theta 設成 0、1..N、2..2N，預測值的差要正好是那個人的編號
  v0 <- cm$values
  v0[[latent]][] <- 0
  v1 <- v0
  v1[[latent]][] <- seq_along(v1[[latent]])
  v2 <- v0
  v2[[latent]][] <- 2 * seq_along(v2[[latent]])
  e0 <- eval_decl(cm, k, pred, v0)
  person <- eval_decl(cm, k, pred, v1) - e0
  ok <- all(abs(person - round(person)) < 1e-8) && all(abs(eval_decl(cm, k, pred, v2) - e0 - 2 * person) < 1e-8) &&
    all(round(person) >= 1)
  if (!is.null(cut)) ok <- ok && isTRUE(all.equal(eval_decl_mat(cm, k, cut, v0), eval_decl_mat(cm, k, cut, v1)))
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
  item_vars <- setdiff(intersect(reads[[k]], cm$est_vars), excluded)
  if (length(item_vars) == 0) stop("jaba.cond: CML found no item parameters", call. = FALSE)
  for (v in item_vars) {
    if (v %in% names(cm$ordered)) stop(sprintf("jaba.cond: ordered() on `%s` is not supported with CML", v), call. = FALSE)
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
  key <- apply(round(cbind(D1, D2), 8), 1, paste, collapse = ",")
  item <- match(key, unique(key))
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
  if (anyDuplicated(cbind(person, item)[!is.na(score), , drop = FALSE])) {
    stop("jaba.cond: CML needs at most one response per person and item", call. = FALSE)
  }
  N <- length(cm$values[[latent]])
  X <- matrix(NA_real_, N, J)
  X[cbind(person, item)[!is.na(score), , drop = FALSE]] <- score[!is.na(score)]
  X <- X[rowSums(!is.na(X)) > 0, , drop = FALSE]
  out$m <- vapply(seq_len(L), \(l) colSums(X >= l, na.rm = TRUE), numeric(J))
  out$m <- matrix(out$m, J, L)
  obs <- !is.na(X)
  pattern <- apply(obs, 1, \(o) paste(which(o), collapse = ","))
  groups <- split(seq_len(nrow(X)), pattern)
  out$patterns <- lapply(groups, \(g) which(obs[g[1], ]) - 1L)
  out$counts <- lapply(groups, \(g) {
    r <- rowSums(X[g, , drop = FALSE], na.rm = TRUE)
    as.numeric(tabulate(r + 1, nbins = sum(obs[g[1], ]) * L + 1))
  })
  names(out$patterns) <- names(out$counts) <- NULL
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
      acc <- is.finite(r) && log(stats::runif(1)) < r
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
  u0 <- pack(init)
  opt <- stats::optim(u0, f, method = "BFGS", control = list(fnscale = -1, reltol = 1e-15, maxit = max_iter))
  # 再走幾步數值牛頓，讓梯度落到 1e-6 以下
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
  structure(list(values = values, objective = f(u), converged = opt$convergence == 0,
    iterations = opt$counts[[1]], gradient = max(abs(num_grad(f, u))), se = se,
    delta = cml_delta(cm$cml, values), prior = prior, cm = cm, plan = plan),
    class = "jaba_cond_cml")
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
