# ---- bifactor 的維度縮減（Gibbons 與 Hedeker 1992；Cai、Yang 與 Hansen 2011）-------------------
#
# 兩個 quadrature() 變數：一般因素 g（每人一個）與特定因素 s（每人每組一個，N × S），先驗都是常數的常態。
# 每一列讀 g[人] 與 s[人, 組]。單位是 s 的元素（人, 組），節點是 (g, s) 的二維格點 (q, r)，所以既有的
# 二維積分核心（仿射快速路徑、set_node()）照用。人 p 的邊際概似
#   L_p = sum_q W_q prod_s L_ps(q)，L_ps(q) = sum_r W_r exp(l_ps(q, r))，
# l_ps(q, r) 是單位 (p, s) 的列在節點 (q, r) 的對數概似總和。成本是 N S Q^2，不是 N Q^(1+S)。
# 單位 (p, s) 在節點 (q, r) 的事後權重是 (g_p, s_ps) 的聯合事後機率：
#   w = exp(W_q + W_r + l_ps(q, r) + sum_{s' != s} log L_ps'(q) - log L_p)
#     = exp(W_q + A_p(q) - log L_p) * exp(W_r + l_ps(q, r) - log L_ps(q))，A_p(q) = sum_s log L_ps(q)。
# 每個單位的權重總和是 1，對 r 加總後和 s 無關（g 的事後分配對每組都一樣），CM 步照常用 weights[單位, 節點]

# 認出 bifactor 的形狀；不是的話回傳 NULL，交給一般的聯合積分
bifactor_shape <- function(cm, plan, latent) {
  n <- vapply(latent, \(v) plan[[v]]$n_elem, numeric(1))
  if (any(vapply(latent, \(v) !plan[[v]]$update %in% c("normal", "mh") || !is.null(plan[[v]]$unit) ||
    length(plan[[v]]$mvn_children) > 0, logical(1))) || n[1] == n[2]) {
    return(NULL)
  }
  gen <- latent[which.min(n)]
  spec <- latent[which.max(n)]
  for (v in latent) {
    k <- plan[[v]]$prior_decl
    d <- cm$ir$decls[[k]]
    a <- decl_args(cm, k, cm$values)
    a_jit <- decl_args(cm, k, jitter_values(cm, cm$values))
    if (d$dist != "dnorm" || d$truncated || length(unique(a$mean)) != 1 || length(unique(a$sd)) != 1 ||
      !identical(a$mean, a_jit$mean) || !identical(a$sd, a_jit$sd)) {
      return(NULL)
    }
  }
  # 每個讀到 s 的宣告也讀 g，同一列的 g 元素就是那個 s 元素的人
  person <- rep(NA_integer_, plan[[spec]]$n_elem)
  kids_s <- plan[[spec]]$children
  kids_g <- plan[[gen]]$children
  decls <- vapply(kids_s, `[[`, integer(1), "decl")
  if (!setequal(decls, vapply(kids_g, `[[`, integer(1), "decl"))) return(NULL)
  for (ch in kids_s) {
    cg <- Filter(\(c) c$decl == ch$decl, kids_g)[[1]]
    if (isTRUE(ch$dynamic) || isTRUE(cg$dynamic)) return(NULL)
    if (anyNA(ch$elem) || anyNA(cg$elem)) return(NULL)
    pairs <- unique(cbind(ch$elem, cg$elem))
    if (anyDuplicated(pairs[, 1])) return(NULL)
    old <- person[pairs[, 1]]
    if (any(!is.na(old) & old != pairs[, 2])) return(NULL)
    person[pairs[, 1]] <- pairs[, 2]
  }
  if (anyNA(person)) return(NULL)
  list(gen = gen, spec = spec, person = person, n_person = plan[[gen]]$n_elem,
    priors = c(plan[[gen]]$prior_decl, plan[[spec]]$prior_decl), decls = decls)
}

bifactor_setup <- function(cm, plan, bf, setup, n_nodes) {
  if (identical(n_nodes, "stroud7")) stop("jaba.cond: n_nodes = \"stroud7\" is not available for bifactor models", call. = FALSE)
  gh <- gauss_hermite(n_nodes %||% 21)
  Q <- length(gh$nodes)
  n_units <- length(bf$person)
  # 權重與節點陣列是 單位 × Q^2
  ecm_memory_check(cm, n_units, Q^2, 2, bf$decls)
  ag <- decl_args(cm, plan[[bf$gen]]$prior_decl, cm$values)
  as <- decl_args(cm, plan[[bf$spec]]$prior_decl, cm$values)
  # 節點順序同 expand.grid(g, s)：節點 k = q + (r - 1) Q
  grid_z <- as.matrix(expand.grid(gh$nodes, gh$nodes))
  nodes <- cbind(ag$mean[1] + ag$sd[1] * grid_z[, 1], as$mean[1] + as$sd[1] * grid_z[, 2])
  setup$joint <- TRUE
  setup$latent <- c(bf$gen, bf$spec)
  setup$parts <- list(
    list(var = bf$gen, cols = 1L, unit_elems = matrix(bf$person), discrete = FALSE, block = plan[[bf$gen]]),
    list(var = bf$spec, cols = 2L, unit_elems = matrix(seq_len(n_units)), discrete = FALSE, block = plan[[bf$spec]]))
  names(setup$parts) <- setup$latent
  setup$n_units <- n_units
  row_unit <- list()
  for (ch in plan[[bf$spec]]$children) row_unit[[as.character(ch$decl)]] <- ch$elem
  setup$row_unit <- row_unit
  setup$prior_list <- list()
  setup$latent_children <- lapply(bf$decls, \(k) list(decl = k, elem = row_unit[[as.character(k)]]))
  setup$latent_decls <- bf$decls
  setup$weighted_decls <- bf$decls
  setup$grid_z <- grid_z
  setup$nodes <- nodes
  setup$disc_cols <- integer()
  setup$cont_cols <- 1:2
  setup$prior_varies <- FALSE
  setup$node_array <- array(rep(nodes, each = n_units), c(n_units, nrow(nodes), 2))
  setup$shared_grid <- TRUE  # C++ 核心只讀 Q^2 × 2 的格點
  setup$log_prior_nodes <- NULL
  setup$bifactor <- list(Q = Q, logw = log(gh$weights), person = bf$person, n_person = bf$n_person)
  setup$params <- setdiff(cm$est_vars, setup$latent)
  setup
}

# l：單位 × Q^2 的對數概似。回傳邊際目標與單位 × 節點的權重
bifactor_reduce <- function(setup, l, other, person_only = FALSE) {
  bf <- setup$bifactor
  Q <- bf$Q
  n <- nrow(l)
  lse_cols <- row_logsumexp
  # log L_ps(q)：對 r 做 logsumexp。l[, q + (r - 1) Q]
  L <- array(l, c(n, Q, Q))
  Lps <- matrix(0, n, Q)
  for (q in seq_len(Q)) Lps[, q] <- lse_cols(sweep(matrix(L[, q, ], n), 2, bf$logw, "+"))
  A <- rowsum(Lps, bf$person, reorder = TRUE)
  A <- A[match(seq_len(bf$n_person), as.integer(rownames(A))), , drop = FALSE]
  A[is.na(A)] <- 0
  Lp <- lse_cols(sweep(A, 2, bf$logw, "+"))
  if (person_only) return(Lp)
  p <- bf$person
  # 權重：exp(W_q + A_p(q) - log L_p) * exp(W_r + l(q, r) - log L_ps(q))
  outer_q <- exp(sweep(A[p, , drop = FALSE], 2, bf$logw, "+") - Lp[p])
  w <- array(0, c(n, Q, Q))
  for (r in seq_len(Q)) w[, , r] <- outer_q * exp(L[, , r] + bf$logw[r] - Lps)
  # 某個單位在所有節點都不可能（Lps = -Inf）：權重是 NaN，改成 0
  w[is.nan(w)] <- 0
  list(value = sum(Lp) + other, weights = matrix(w, n, Q * Q))
}
