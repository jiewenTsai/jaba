# 多變量常態區塊與共變數矩陣的共軛區塊（CFA、SEM、多維 theta）-------------------------
#
# - mvnormal：先驗是 dmnorm 的變數（每一列定義一個 D 維向量，叫一個單位）。每個讀到它的
#   宣告是 logit、probit 或常態，而且每一列只讀同一個單位的元素，線性預測式在這個單位上是
#   仿射：eta = c0 + c' x_i（c 可以有好幾個非零，交叉負荷、多維 IRT 都可以）。條件分配是
#   每個單位各自的多變量常態：Q_i = P0 + Σ h c c'，b_i = P0 m_i + Σ c t。
# - invwishart：先驗是 dinvwish(df, scale = Ψ)，每個讀到它的宣告都是 dmnorm(cov = Φ)，平均不含 Φ。
#   條件分配 IW(df + n, Ψ + Σ (x - m)(x - m)')。
# - wishart：先驗是 dwish(df, scale = S)，每個讀到它的宣告都是 dmnorm(prec = P)。
#   條件分配 W(df + n, (S^-1 + Σ (x - m)(x - m)')^-1)。

vec_dists <- c("ddirch", "dmnorm", "dinvwish", "dwish")
mat_dists <- c("dinvwish", "dwish")

# ---- 求值 -----------------------------------------------------------------------

# 宣告 k 第 i 列（或不含索引變數時所有列共用）的矩陣式子
eval_mat <- function(cm, k, expr, values, i = 1) {
  d <- cm$ir$decls[[k]]
  env <- eval_env(cm, values)
  index <- if (any(all.vars(expr) %in% d$index_names)) grid_row(cm, k, i) else list()
  m <- eval(expr, index, env)
  m <- as.matrix(m)
  if (nrow(m) != ncol(m)) m <- matrix(m, sqrt(length(m)))
  m
}

mat_depends_on_row <- function(cm, k, expr) any(all.vars(expr) %in% cm$ir$decls[[k]]$index_names)

# dmnorm 宣告的平均（n_rows × D）與每列的精確度矩陣（共用時只算一次）
mvn_prior <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  args <- jaba.ir::ir_dist_args(d)
  mean <- eval_decl_mat(cm, k, args$mean, values)
  expr <- if (!is.null(args$cov)) args$cov else args$prec
  is_cov <- !is.null(args$cov)
  one <- function(i) {
    m <- eval_mat(cm, k, expr, values, i)
    if (is_cov) solve(m) else m
  }
  shared <- !mat_depends_on_row(cm, k, expr)
  prec <- if (shared) list(one(1)) else lapply(seq_len(d$n_rows), one)
  list(mean = mean, prec = prec, shared = shared)
}

mvn_prec_of <- function(pr, i) if (pr$shared) pr$prec[[1]] else pr$prec[[i]]

# 向量值宣告每一列的值（n_rows × D）
row_values <- function(cm, k, values) {
  e <- cm$row_elems[[k]]
  matrix(values[[cm$ir$decls[[k]]$target]][unlist(e)], nrow = length(e), byrow = TRUE)
}

mvn_loglik <- function(cm, k, values) {
  pr <- tryCatch(mvn_prior(cm, k, values), error = function(e) NULL)
  if (is.null(pr)) return(rep(-Inf, cm$ir$decls[[k]]$n_rows))
  x <- row_values(cm, k, values)
  r <- x - pr$mean
  D <- ncol(x)
  log_det_pd <- function(P) {
    if (!all(is.finite(P)) || max(abs(P - t(P))) > 1e-8 * (1 + max(abs(P)))) return(NA_real_)
    R <- tryCatch(chol((P + t(P)) / 2), error = function(e) NULL)
    if (is.null(R)) NA_real_ else 2 * sum(log(diag(R)))
  }
  if (pr$shared) {
    P <- pr$prec[[1]]
    ld <- log_det_pd(P)
    if (is.na(ld)) return(rep(-Inf, nrow(x)))
    return(0.5 * ld - D / 2 * log(2 * pi) - 0.5 * rowSums((r %*% P) * r))
  }
  vapply(seq_len(nrow(x)), \(i) {
    P <- mvn_prec_of(pr, i)
    ld <- log_det_pd(P)
    if (is.na(ld)) -Inf else as.numeric(0.5 * ld - D / 2 * log(2 * pi) - 0.5 * crossprod(r[i, ], P %*% r[i, ]))
  }, numeric(1))
}

# 矩陣先驗的參數（df、scale）與左邊的矩陣
mat_prior <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  args <- jaba.ir::ir_dist_args(d)
  list(df = as.numeric(eval_mat(cm, k, args$df, values))[1], scale = eval_mat(cm, k, args$scale, values))
}

mat_value <- function(cm, v, values) {
  x <- values[[v]]
  matrix(x, sqrt(length(x)))
}

lmgamma <- function(p, a) p * (p - 1) / 4 * log(pi) + sum(lgamma(a + (1 - seq_len(p)) / 2))

dinvwish_log <- function(x, df, psi) {
  p <- nrow(x)
  if (any(!is.finite(x)) || any(eigen(x, symmetric = TRUE, only.values = TRUE)$values <= 0)) return(-Inf)
  df / 2 * determinant(psi)$modulus - (df + p + 1) / 2 * determinant(x)$modulus -
    sum(diag(psi %*% solve(x))) / 2 - df * p / 2 * log(2) - lmgamma(p, df / 2)
}

dwish_log <- function(x, df, scale) {
  p <- nrow(x)
  if (any(!is.finite(x)) || any(eigen(x, symmetric = TRUE, only.values = TRUE)$values <= 0)) return(-Inf)
  (df - p - 1) / 2 * determinant(x)$modulus - sum(diag(solve(scale, x))) / 2 - df * p / 2 * log(2) -
    df / 2 * determinant(scale)$modulus - lmgamma(p, df / 2)
}

rinvwish <- function(df, psi) solve(stats::rWishart(1, df, solve(psi))[, , 1])

# 向量值宣告的對數密度與抽樣（vec_decl_loglik()、vec_decl_simulate() 會呼叫）
mvn_decl_loglik <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "dmnorm") return(mvn_loglik(cm, k, values))
  a <- mat_prior(cm, k, values)
  x <- mat_value(cm, d$target, values)
  if (d$dist == "dinvwish") return(as.numeric(dinvwish_log(x, a$df, a$scale)))
  as.numeric(dwish_log(x, a$df, a$scale))
}

mvn_decl_simulate <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "dmnorm") {
    pr <- mvn_prior(cm, k, values)
    out <- t(vapply(seq_len(d$n_rows), \(i) {
      L <- chol(mvn_prec_of(pr, i))
      pr$mean[i, ] + backsolve(L, stats::rnorm(ncol(pr$mean)))
    }, numeric(ncol(pr$mean))))
    return(as.numeric(t(matrix(out, nrow = d$n_rows))))
  }
  a <- mat_prior(cm, k, values)
  x <- if (d$dist == "dinvwish") rinvwish(a$df, a$scale) else stats::rWishart(1, a$df, a$scale)[, , 1]
  as.numeric(x)
}

mvn_initial <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  if (d$dist == "dmnorm") return(as.numeric(t(mvn_prior(cm, k, values)$mean)))
  a <- mat_prior(cm, k, values)
  p <- nrow(a$scale)
  x <- if (d$dist == "dinvwish") a$scale / max(a$df - p - 1, 1) else a$df * a$scale
  as.numeric(x)
}

# ---- 規劃 ------------------------------------------------------------------------

# 單位（dmnorm 的列）× 維度的元素索引
unit_elems <- function(cm, k) do.call(rbind, cm$row_elems[[k]])

# 讀到 v 的子宣告，每一列讀的是哪個單位
mvn_children <- function(cm, v, prior_decl) {
  ir <- cm$ir
  U <- unit_elems(cm, prior_decl)
  unit_of <- integer(length(cm$values[[v]]))
  unit_of[as.vector(U)] <- as.vector(row(U))
  reads <- var_reads(cm, v)
  decl <- ir$row_decl[reads$row]
  lapply(sort(unique(decl)), \(k) {
    d <- ir$decls[[k]]
    if (d$type != "stoch") {
      stop(sprintf("jaba.cond: `%s` is read by a deterministic declaration; v0.1 needs it read by stochastic ones", v),
        call. = FALSE)
    }
    sub <- reads[decl == k, ]
    units <- tapply(unit_of[sub$elem], sub$row, unique, simplify = FALSE)
    if (any(lengths(units) != 1)) {
      stop(sprintf("jaba.cond: a row of `%s` reads two units of `%s`", d$target, v), call. = FALSE)
    }
    unit <- rep(NA_integer_, d$n_rows)
    unit[as.integer(names(units)) - ir$gid0[k]] <- unlist(units)
    list(decl = k, target = d$target, var = v, elem = unit, unit = unit, type = cm$families[[k]]$type)
  })
}

# 每一列的 c0 與 c（列 × D）：v 設成 0，再逐維設成 1
mvn_coef <- function(cm, b, child, values) {
  fam <- cm$families[[child$decl]]
  U <- b$unit_elems
  values[[b$var]][] <- 0
  c0 <- eval_decl(cm, child$decl, fam$eta, values)
  C <- sapply(seq_len(ncol(U)), \(j) {
    vj <- values
    vj[[b$var]][U[, j]] <- 1
    eval_decl(cm, child$decl, fam$eta, vj) - c0
  })
  list(c0 = c0, C = matrix(C, nrow = length(c0)))
}

is_mvn_affine <- function(cm, b, child) {
  fam <- cm$families[[child$decl]]
  if (!fam$type %in% c("logit", "probit", "gauss")) return(FALSE)
  scale_expr <- if (fam$type == "gauss") fam$scale else fam$size
  scales_free <- is.null(scale_expr) || !(b$var %in% all.vars(scale_expr))
  if (all(expr_call_heads(fam$eta) %in% std_ast_funs) &&
      (is.null(scale_expr) || all(expr_call_heads(scale_expr) %in% std_ast_funs))) {
    lf <- jaba.ir::ir_linear_form(fam$eta, b$var, env = cm$input_env)
    if (!scales_free || !lf$ok) return(FALSE)
    co0 <- suppressWarnings(tryCatch(mvn_coef(cm, b, child, cm$values), error = function(e) NULL))
    if (!is.null(co0) && all(is.finite(co0$c0)) && all(is.finite(co0$C))) return(TRUE)
  }
  rows <- !is.na(child$unit)
  for (state in 1:2) {
    values <- jitter_values(cm, cm$values)
    co <- mvn_coef(cm, b, child, values)
    u <- matrix(stats::rnorm(length(b$unit_elems)), nrow(b$unit_elems))
    values_u <- values
    values_u[[b$var]][as.vector(b$unit_elems)] <- as.vector(u)
    eta_u <- eval_decl(cm, child$decl, fam$eta, values_u)[rows]
    pred <- co$c0[rows] + rowSums(co$C[rows, , drop = FALSE] * u[child$unit[rows], , drop = FALSE])
    if (!all(is.finite(eta_u)) || max(abs(eta_u - pred)) > 1e-8 * (1 + max(abs(eta_u)))) return(FALSE)
    scale_expr <- if (fam$type == "gauss") fam$scale else fam$size
    if (!is.null(scale_expr) && !is.numeric(scale_expr)) {
      if (max(abs(eval_decl(cm, child$decl, scale_expr, values) - eval_decl(cm, child$decl, scale_expr, values_u))) > 0) {
        return(FALSE)
      }
    }
  }
  TRUE
}

plan_mvn_block <- function(cm, v, prior_decl) {
  children <- mvn_children(cm, v, prior_decl)
  U <- unit_elems(cm, prior_decl)
  b <- list(var = v, prior_decl = prior_decl, n_elem = length(cm$values[[v]]), unit_elems = U,
    n_units = nrow(U), dim = ncol(U), children = children, update = "mvnormal", support = c(-Inf, Inf))
  ok <- all(vapply(children, \(ch) is_mvn_affine(cm, b, ch), logical(1)))
  if (!ok) {
    # 子宣告不是共軛的形式（次序反應、部分給分等）：Gibbs 對每個單位的向量逐維做 MH
    # （同 plan_unit_block() 的單位區塊），ECM 照樣用乘積格點積分（R/affine.R 的快速路徑自己檢查仿射）
    unit <- integer(b$n_elem)
    unit[as.vector(U)] <- as.vector(row(U))
    pos <- integer(b$n_elem)
    pos[as.vector(U)] <- as.vector(col(U))
    b$conjugate <- FALSE
    b$unit <- unit
    b$n_unit <- nrow(U)
    b$pos <- pos
    b$children <- lapply(children, \(ch) {
      ch$unit_row <- ch$unit
      ch
    })
  }
  b
}

# 共變數（精確度）矩陣：每個讀到它的宣告都是 dmnorm(cov = v)（或 prec = v），平均不含 v
plan_mat_block <- function(cm, v, prior_decl) {
  ir <- cm$ir
  dist <- ir$decls[[prior_decl]]$dist
  arg <- if (dist == "dinvwish") "cov" else "prec"
  decls <- sort(unique(ir$row_decl[var_reads(cm, v)$row]))
  decls <- setdiff(decls, prior_decl)
  fail <- function() {
    stop(sprintf("jaba.cond: `%s` has a %s prior; every declaration that reads it must be multi_normal(%s = %s)",
      v, if (dist == "dinvwish") "inverse Wishart" else "Wishart", arg, v), call. = FALSE)
  }
  children <- lapply(decls, \(k) {
    d <- ir$decls[[k]]
    if (d$type != "stoch" || d$dist != "dmnorm") fail()
    args <- jaba.ir::ir_dist_args(d)
    if (any(all.vars(args$mean) == v)) fail()
    # jaba.ir 把 multi_normal(prec = P) 寫成 dmnorm(cov = inverse(P))：比對子宣告的精確度矩陣
    expr <- if (!is.null(args$cov)) args$cov else args$prec
    if (mat_depends_on_row(cm, k, expr)) fail()
    is_cov <- !is.null(args$cov)
    p <- nrow(eval_mat(cm, k, expr, cm$values))
    values <- cm$values
    x <- stats::rWishart(1, p + 2, diag(p))[, , 1]
    values[[v]][] <- x
    m <- eval_mat(cm, k, expr, values)
    implied <- if ((dist == "dinvwish") == is_cov) m else solve(m)
    if (max(abs(implied - x)) > 1e-10 * (1 + max(abs(x)))) fail()
    list(decl = k, target = d$target, var = v, elem = rep(NA_integer_, d$n_rows), type = "mvn")
  })
  list(var = v, prior_decl = prior_decl, n_elem = length(cm$values[[v]]), dim = sqrt(length(cm$values[[v]])),
    children = children, update = if (dist == "dinvwish") "invwishart" else "wishart", support = c(-Inf, Inf))
}

# ---- Gibbs ---------------------------------------------------------------------

# 子宣告對各單位精確度（D × D × 單位）與線性項（單位 × D）的貢獻。
# h、t：logit 是 ω、κ - ω c0；probit 是 1、z - c0；常態是 1 / s²、(y - c0) / s²
child_mvn_part <- function(cm, b, child, values, aug_k, weight = 1) {
  fam <- cm$families[[child$decl]]
  rows <- !is.na(child$unit)
  co <- mvn_coef(cm, b, child, values)
  C <- co$C[rows, , drop = FALSE]
  c0 <- co$c0[rows]
  w <- rep_len(weight, length(rows))[rows]
  if (fam$type == "logit") {
    y <- decl_target(cm, child$decl, values)[rows]
    size <- rep_len(eval_decl(cm, child$decl, fam$size, values), length(rows))[rows]
    omega <- aug_k[rows]
    h <- w * omega
    t <- w * (y - size / 2 - omega * c0)
  } else if (fam$type == "probit") {
    h <- w
    t <- w * (aug_k[rows] - c0)
  } else {
    resp <- decl_target(cm, child$decl, values)[rows]
    if (fam$log_response) resp <- log(resp)
    s2 <- eval_decl(cm, child$decl, fam$scale, values)[rows]^2
    h <- w / s2
    t <- w * (resp - c0) / s2
  }
  unit <- child$unit[rows]
  D <- b$dim
  Q <- array(0, c(D, D, b$n_units))
  for (i in seq_len(D)) for (j in i:D) {
    s <- sum_by(h * C[, i] * C[, j], unit, b$n_units)
    Q[i, j, ] <- s
    Q[j, i, ] <- s
  }
  num <- sapply(seq_len(D), \(j) sum_by(t * C[, j], unit, b$n_units))
  list(Q = Q, num = matrix(num, b$n_units))
}

mvn_conditional <- function(cm, b, values, aug, with_prior = TRUE, part_fun = NULL) {
  D <- b$dim
  Q <- array(0, c(D, D, b$n_units))
  num <- matrix(0, b$n_units, D)
  if (with_prior) {
    pr <- mvn_prior(cm, b$prior_decl, values)
    if (length(pr$prec) == 1 && nrow(pr$mean) == b$n_units) {
      Q[] <- pr$prec[[1]]
      num[] <- pr$mean %*% t(pr$prec[[1]])
    } else {
      for (i in seq_len(b$n_units)) {
        P <- mvn_prec_of(pr, i)
        Q[, , i] <- P
        num[i, ] <- P %*% pr$mean[i, ]
      }
    }
  }
  for (child in b$children) {
    p <- if (is.null(part_fun)) child_mvn_part(cm, b, child, values, aug[[as.character(child$decl)]]) else part_fun(child)
    Q <- Q + p$Q
    num <- num + p$num
  }
  list(Q = Q, num = num)
}

mvn_draw <- function(cm, b, values, aug) {
  part <- mvn_conditional(cm, b, values, aug)
  x <- mvn_draw_units(part$Q, part$num)
  values[[b$var]][as.vector(b$unit_elems)] <- as.vector(matrix(x, b$n_units))
  values
}

# 每個單位抽 N(Q_i^-1 num_i, Q_i^-1)，回傳單位 × D。
# 一般情形一次交給 C++（libjaba 的 rmvn_prec，R 的亂數），形狀不對時退回 R 版
mvn_draw_units <- function(Q, num) {
  dq <- dim(Q)
  ok <- length(dq) == 3 && dq[1] == dq[2] && dq[1] >= 1 && dq[3] >= 1 && is.matrix(num) &&
    all(dim(num) == dq[c(3, 1)]) && all(is.finite(Q)) && all(is.finite(num))
  if (!ok) return(mvn_draw_units_r(Q, num))
  .mvn_draw_prec(dbl(Q), dbl(num))
}

# R 版：同一個演算法、同樣的亂數順序（每個單位 D 個 rnorm()）
mvn_draw_units_r <- function(Q, num) {
  D <- ncol(num)
  t(vapply(seq_len(nrow(num)), \(i) {
    L <- chol(Q[, , i])
    mu <- backsolve(L, forwardsolve(t(L), num[i, ]))
    mu + backsolve(L, stats::rnorm(D))
  }, numeric(D)))
}

# 共變數矩陣：Σ (x - m)(x - m)' 與個數
child_mat_part <- function(cm, b, child, values, weight = 1) {
  d <- cm$ir$decls[[child$decl]]
  args <- jaba.ir::ir_dist_args(d)
  x <- row_values(cm, child$decl, values)
  m <- eval_rows_vec(cm, child$decl, args$mean, values)
  r <- x - m
  w <- rep_len(weight, nrow(r))
  list(S = crossprod(r * sqrt(w)), n = sum(w))
}

mat_conditional <- function(cm, b, values, with_prior = TRUE) {
  a <- mat_prior(cm, b$prior_decl, values)
  S <- matrix(0, b$dim, b$dim)
  n <- 0
  for (child in b$children) {
    p <- child_mat_part(cm, b, child, values)
    S <- S + p$S
    n <- n + p$n
  }
  if (b$update == "invwishart") {
    if (!with_prior) return(list(df = n, scale = S))
    return(list(df = a$df + n, scale = a$scale + S))
  }
  if (!with_prior) return(list(df = n, scale = solve(S)))
  list(df = a$df + n, scale = solve(solve(a$scale) + S))
}

mat_draw <- function(cm, b, values) {
  part <- mat_conditional(cm, b, values)
  x <- if (b$update == "invwishart") rinvwish(part$df, part$scale) else stats::rWishart(1, part$df, part$scale)[, , 1]
  values[[b$var]][] <- x
  values
}

mat_logq <- function(b, part, x) {
  if (b$update == "invwishart") dinvwish_log(x, part$df, part$scale) else dwish_log(x, part$df, part$scale)
}

# ---- 無界尺度：對稱正定矩陣用 Cholesky 的對數對角（SQUAREM、cond_check_ecm()） ----------

chol_to_free <- function(x) {
  L <- t(chol(x))
  diag(L) <- log(diag(L))
  L[lower.tri(L, diag = TRUE)]
}

chol_from_free <- function(u, p) {
  L <- matrix(0, p, p)
  L[lower.tri(L, diag = TRUE)] <- u
  diag(L) <- exp(diag(L))
  L %*% t(L)
}


# ---- 平均讀到參數的 multi_normal 子宣告（常態區塊的聯合抽樣） ------------------------

# 讀到 v 的 dmnorm 宣告（v 只出現在平均裡）
mvn_mean_children <- function(cm, v) {
  ir <- cm$ir
  decls <- unique(ir$row_decl[var_reads(cm, v)$row])
  out <- list()
  for (k in decls) {
    d <- ir$decls[[k]]
    if (d$type != "stoch" || d$dist != "dmnorm" || d$target == v) next
    args <- jaba.ir::ir_dist_args(d)
    cov_expr <- if (!is.null(args$cov)) args$cov else args$prec
    if (v %in% all.vars(cov_expr)) {
      stop(sprintf("jaba.cond: `%s` enters the covariance of a multi_normal(); v0.1 handles it only in the mean", v),
        call. = FALSE)
    }
    out[[length(out) + 1]] <- list(decl = k, target = d$target, var = v, type = "mvn")
  }
  out
}

# 平均 = c0 + C x：c0 是 列 × D，C 是 列 × D × 元素（v 設成 0 與單位向量）
mvn_mean_coef <- function(cm, v, child, values) {
  values[[v]][] <- 0
  c0 <- mvn_prior(cm, child$decl, values)$mean
  n <- length(values[[v]])
  C <- array(0, c(nrow(c0), ncol(c0), n))
  for (j in seq_len(n)) {
    vj <- values
    vj[[v]][j] <- 1
    C[, , j] <- mvn_prior(cm, child$decl, vj)$mean - c0
  }
  list(c0 = c0, C = C)
}

is_vec_expr_linear <- function(e, v, env) {
  if (!v %in% all.vars(e)) return(TRUE)
  if (is.name(e)) return(TRUE)
  if (!is.call(e)) return(FALSE)
  if (identical(e[[1L]], as.name("["))) {
    idx_args <- as.list(e)[-(1:2)]
    has_v_idx <- any(vapply(idx_args, \(a) !identical(a, quote(expr = )) && (v %in% all.vars(a)), logical(1)))
    if (has_v_idx) return(FALSE)
    base_v <- if (is.name(e[[2L]])) as.character(e[[2L]]) else ""
    return(base_v == v || !(v %in% all.vars(e[[2L]])))
  }
  fn <- if (is.name(e[[1L]])) as.character(e[[1L]]) else ""
  if (fn %in% c("(", "c", "+", "-")) {
    return(all(vapply(as.list(e)[-1L], is_vec_expr_linear, logical(1), v = v, env = env)))
  }
  if (fn == "*" && length(e) == 3L) {
    if (!(v %in% all.vars(e[[2L]]))) return(is_vec_expr_linear(e[[3L]], v, env))
    if (!(v %in% all.vars(e[[3L]]))) return(is_vec_expr_linear(e[[2L]], v, env))
    return(FALSE)
  }
  if (fn == "/" && length(e) == 3L) {
    return(!(v %in% all.vars(e[[3L]])) && is_vec_expr_linear(e[[2L]], v, env))
  }
  jaba.ir::ir_linear_form(e, v, env = env)$ok
}

is_mvn_mean_affine <- function(cm, v, child) {
  d_ch <- cm$ir$decls[[child$decl]]
  da <- jaba.ir::ir_dist_args(d_ch)
  cov_expr <- da$cov %||% da$prec
  if (!(v %in% all.vars(cov_expr)) && all(expr_call_heads(da$mean) %in% std_ast_funs)) {
    if (!is_vec_expr_linear(da$mean, v, cm$input_env)) return(FALSE)
    co0 <- suppressWarnings(tryCatch(mvn_mean_coef(cm, v, child, cm$values), error = function(e) NULL))
    if (!is.null(co0) && all(is.finite(co0$c0)) && all(is.finite(co0$C))) return(TRUE)
  }
  for (state in 1:2) {
    values <- jitter_values(cm, cm$values)
    co <- mvn_mean_coef(cm, v, child, values)
    u <- stats::rnorm(length(values[[v]]))
    values[[v]][] <- u
    m <- mvn_prior(cm, child$decl, values)$mean
    pred <- co$c0
    for (j in seq_along(u)) pred <- pred + co$C[, , j] * u[j]
    if (!all(is.finite(m)) || max(abs(m - pred)) > 1e-8 * (1 + max(abs(m)))) return(FALSE)
  }
  TRUE
}

# 一個 multi_normal 子宣告對常態區塊的貢獻：Q += sum C_i' P_i C_i，num += sum C_i' P_i (z_i - c0_i)。
# z：子宣告每一列的值（列 × D）；weight：每列的權重（ECM 的節點權重）
mvn_mean_part <- function(cm, b, child, values, z = row_values(cm, child$decl, values), weight = 1) {
  co <- mvn_mean_coef(cm, b$var, child, values)
  pr <- mvn_prior(cm, child$decl, values)
  n <- b$n_elem
  Q <- matrix(0, n, n)
  num <- numeric(n)
  w <- rep_len(weight, nrow(z))
  for (i in seq_len(nrow(z))) {
    if (w[i] == 0) next
    Ci <- matrix(co$C[i, , ], ncol = n)
    P <- mvn_prec_of(pr, i)
    PC <- P %*% Ci
    Q <- Q + w[i] * crossprod(Ci, PC)
    num <- num + w[i] * as.vector(crossprod(PC, z[i, ] - co$c0[i, ]))
  }
  list(Q = Q, num = num)
}
