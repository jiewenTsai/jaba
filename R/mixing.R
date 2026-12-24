# 改善 Gibbs 混合的兩種步驟：Newton 提議的 MH，以及沿著概似不變方向的群移動 ---------------

# ---- 共用單位的 MH 區塊 -----------------------------------------------------------
# 幾個 MH 區塊的單位如果一對一（GRM 的 a[j] 與 cc[j, ]），合成一組一起提議。
# 條件：讀到它們的宣告相同，而且每個宣告的每一列落在同一個單位

mh_groups <- function(cm, plan) {
  ok <- Filter(\(b) (b$update == "mh" || (b$update == "mvnormal" && isFALSE(b$conjugate))) &&
    length(b$children) > 0 && !any(vapply(b$children, \(ch) isTRUE(ch$dynamic), logical(1))), plan)
  parts <- lapply(ok, \(b) {
    unit <- b$unit %||% seq_len(b$n_elem)
    list(vars = b$var, blocks = list(b), unit = list(unit), n_unit = max(unit),
      rows = lapply(b$children, \(ch) ch$unit_row %||% ch$elem),
      decls = vapply(b$children, `[[`, integer(1), "decl"))
  })
  groups <- list()
  for (p in parts) {
    hit <- FALSE
    for (g in seq_along(groups)) {
      map <- match_units(groups[[g]], p)
      if (is.null(map)) next
      groups[[g]]$vars <- c(groups[[g]]$vars, p$vars)
      groups[[g]]$blocks <- c(groups[[g]]$blocks, p$blocks)
      groups[[g]]$unit <- c(groups[[g]]$unit, list(map[p$unit[[1]]]))
      hit <- TRUE
      break
    }
    if (!hit) groups <- c(groups, list(p))
  }
  groups <- lapply(groups, \(g) {
    tab <- do.call(rbind, lapply(seq_along(g$vars), \(i) {
      b <- g$blocks[[i]]
      e <- which(rep_len(b$free %||% TRUE, b$n_elem))
      data.frame(var = i, elem = e, unit = g$unit[[i]][e])
    }))
    if (nrow(tab) == 0) return(NULL)
    tab$pos <- stats::ave(tab$unit, tab$unit, FUN = seq_along)
    g$tab <- tab
    g$D <- max(tab$pos)
    g
  })
  groups <- Filter(Negate(is.null), groups)
  names(groups) <- vapply(groups, \(g) paste(g$vars, collapse = "+"), character(1))
  # Hessian 要 D^2 / 2 次求值，單位太大時留給隨機漫步
  Filter(\(g) g$D <= 12, groups)
}

# 燒入期四分之一以後，每 n_burn / 20 次掃描在目前的狀態算一次負的 Hessian，用最近 8 次的平均。
# 燒入期後不再更新。燒入期後半的接受率中位數低於 0.3 的組改回隨機漫步
newton_learn <- function(cm, state, it, n_burn) {
  every <- max(n_burn %/% 20, 10)
  start <- n_burn %/% 4
  for (i in seq_along(state$groups)) {
    g <- state$groups[[i]]
    if (it == n_burn) {
      active <- tabulate(g$tab$unit, g$n_unit) > 0
      if (!is.null(g$L) && isTRUE(g$tries > 0) && stats::median(g$acc[active] / g$tries) < 0.3) g$L <- NULL
    } else if (it >= start && (it - start) %% every == 0) {
      u <- group_free(g, state$values)
      g$P <- utils::tail(c(g$P, list(group_curvature(cm, g, state$values, u))), 8)
      g$L <- curvature_chol(g, Reduce(`+`, g$P) / length(g$P))
      if (is.null(g$acc) || it <= n_burn %/% 2) {
        g$acc <- numeric(g$n_unit)
        g$tries <- 0
      }
    }
    state$groups[[i]] <- g
  }
  state
}

# p 的單位編號換成 g 的單位編號；不是一對一就給 NULL
match_units <- function(g, p) {
  if (g$n_unit != p$n_unit || !setequal(g$decls, p$decls)) return(NULL)
  map <- rep(NA_integer_, p$n_unit)
  for (i in seq_along(p$decls)) {
    a <- g$rows[[match(p$decls[i], g$decls)]]
    b <- p$rows[[i]]
    if (!identical(is.na(a), is.na(b))) return(NULL)
    pairs <- unique(cbind(a, b)[!is.na(a), , drop = FALSE])
    if (anyDuplicated(pairs[, 1]) || anyDuplicated(pairs[, 2])) return(NULL)
    old <- map[pairs[, 2]]
    if (any(!is.na(old) & old != pairs[, 1])) return(NULL)
    map[pairs[, 2]] <- pairs[, 1]
  }
  if (anyNA(map) || anyDuplicated(map)) return(NULL)
  as.integer(map)
}

# 一組在無界尺度上的值（依 g$tab 的列排），以及放回去
group_free <- function(g, values) {
  u <- numeric(nrow(g$tab))
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i
    u[r] <- to_free(values[[g$vars[i]]][g$tab$elem[r]], g$blocks[[i]]$support)
  }
  u
}

group_set <- function(g, values, u) {
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i
    values[[g$vars[i]]][g$tab$elem[r]] <- from_free(u[r], g$blocks[[i]]$support)
  }
  values
}

# 每個單位的次序限制（違反時 -Inf）
group_order <- function(cm, g, values) {
  out <- numeric(g$n_unit)
  for (i in seq_along(g$vars)) {
    b <- g$blocks[[i]]
    if (is.null(cm$ordered[[b$var]])) next
    own <- b$unit %||% seq_len(b$n_elem)
    pen <- order_penalty(cm, b, values[[b$var]])
    to <- g$unit[[i]][match(seq_along(pen), own)]
    out[to] <- out[to] + pen
  }
  out
}

# 每個單位的先驗（含次序限制）
group_prior <- function(cm, g, values) {
  out <- group_order(cm, g, values)
  for (i in seq_along(g$vars)) {
    k <- g$blocks[[i]]$prior_decl
    out <- out + sum_by(decl_loglik(cm, k, values), g$unit[[i]][cm$elem_of_row[[k]]], g$n_unit)
  }
  out
}

# 每個單位在無界尺度上的對數條件密度：各區塊的先驗、Jacobian，加上子宣告（只算一次）
group_logtarget <- function(cm, g, values, u) {
  values <- group_set(g, values, u)
  out <- group_prior(cm, g, values)
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i
    out <- out + sum_by(log_jacobian(u[r], g$blocks[[i]]$support), g$tab$unit[r], g$n_unit)
  }
  for (i in seq_along(g$decls)) {
    out <- out + loglik_by(cm, g$decls[i], values, g$rows[[i]], g$n_unit)
  }
  out
}

# 前向差分的梯度（單位 × 位置）。同一個位置在所有單位一起動，所以是 D + 1 次求值。
# 差分只用來決定提議的中心，它是目前狀態的確定函數，所以不影響 MH 的正確性
group_gradient <- function(cm, g, values, u, h = 1e-4) {
  fused <- group_score(cm, g, values, u)
  if (!is.null(fused)) return(fused)
  f0 <- group_logtarget(cm, g, values, u)
  G <- matrix(0, g$n_unit, g$D)
  for (k in seq_len(g$D)) {
    v <- u + h * (g$tab$pos == k)
    d <- (group_logtarget(cm, g, values, v) - f0) / h
    d[!is.finite(d)] <- 0
    G[, k] <- d
  }
  list(f = f0, G = G)
}

# 類別概似（部分給分、名目 logit、GRM）：值與梯度走過資料一次就算完（src/expr.cpp 的 .score_by）。
# 先驗、次序限制與 Jacobian 只有參數那麼多個元素，照舊用差分。有任何子宣告不適用就回傳 NULL
group_score <- function(cm, g, values, u, h = 1e-6) {
  if (!all(vapply(g$decls, \(k) has_score(cm, k), logical(1)))) return(NULL)
  own <- function(u, values) {
    out <- group_prior(cm, g, values)
    for (i in seq_along(g$vars)) {
      r <- g$tab$var == i
      out <- out + sum_by(log_jacobian(u[r], g$blocks[[i]]$support), g$tab$unit[r], g$n_unit)
    }
    out
  }
  at <- lapply(seq_len(g$D), \(k) u + h * (g$tab$pos == k))
  base <- group_set(g, values, u)
  moved <- lapply(at, \(v) group_set(g, values, v))
  f <- own(u, base)
  G <- matrix(0, g$n_unit, g$D)
  for (k in seq_len(g$D)) G[, k] <- (own(at[[k]], moved[[k]]) - f) / h
  for (i in seq_along(g$decls)) {
    s <- score_by(cm, g$decls[i], base, moved, h, g$rows[[i]], g$n_unit)
    if (is.null(s)) return(NULL)
    f <- f + s[, 1]
    G <- G + s[, -1, drop = FALSE]
  }
  G[!is.finite(G)] <- 0
  list(f = f, G = G)
}

# 負的 Hessian（單位 × D × D），沒有的位置給單位矩陣
group_curvature <- function(cm, g, values, u, h = 1e-3) {
  f0 <- group_logtarget(cm, g, values, u)
  bump <- lapply(seq_len(g$D), \(k) h * (g$tab$pos == k))
  fi <- lapply(bump, \(b) group_logtarget(cm, g, values, u + b))
  P <- array(0, c(g$n_unit, g$D, g$D))
  for (i in seq_len(g$D)) for (j in seq_len(i)) {
    fij <- if (i == j) {
      group_logtarget(cm, g, values, u - bump[[i]]) + fi[[i]] - 2 * f0
    } else group_logtarget(cm, g, values, u + bump[[i]] + bump[[j]]) - fi[[i]] - fi[[j]] + f0
    P[, i, j] <- P[, j, i] <- -fij / h^2
  }
  P
}

# 每個單位的精確度取平均、修成正定，再給 Cholesky 因子 L（P = L L'）
curvature_chol <- function(g, P) {
  size <- tabulate(g$tab$unit, g$n_unit)
  if (g$D == 1) {
    p <- P[, 1, 1]
    p[size < 1 | !is.finite(p) | p < 1e-6] <- 1
    return(array(sqrt(p), dim(P)))
  }
  L <- array(0, dim(P))
  for (j in seq_len(g$n_unit)) {
    d <- size[j]
    A <- diag(1, g$D)
    if (d > 0) {
      M <- matrix(P[j, seq_len(d), seq_len(d)], d)
      if (all(is.finite(M))) {
        e <- eigen(M, symmetric = TRUE)
        lam <- pmax(e$values, max(e$values, 1e-6) * 1e-6)
        A[seq_len(d), seq_len(d)] <- e$vectors %*% (lam * t(e$vectors))
      }
    }
    L[j, , ] <- t(chol(A))
  }
  L
}

# 對所有單位同時解 L x = b、L' x = b（b 是單位 × D）
solve_lower <- function(L, b) {
  for (i in seq_len(ncol(b))) {
    for (k in seq_len(i - 1)) b[, i] <- b[, i] - L[, i, k] * b[, k]
    b[, i] <- b[, i] / L[, i, i]
  }
  b
}

solve_upper <- function(L, b) {
  for (i in rev(seq_len(ncol(b)))) {
    for (k in seq_len(ncol(b))[seq_len(ncol(b)) > i]) b[, i] <- b[, i] - L[, k, i] * b[, k]
    b[, i] <- b[, i] / L[, i, i]
  }
  b
}

# 提議 u' = u + P^-1 g(u) + L'^-1 e。目標剛好是精確度 P 的常態時，這就是從條件分配直接抽
newton_step <- function(cm, g, state) {
  L <- g$L
  at <- cbind(g$tab$unit, g$tab$pos)
  u <- group_free(g, state$values)
  cur <- group_gradient(cm, g, state$values, u)
  shift <- solve_upper(L, solve_lower(L, cur$G))
  e <- matrix(0, g$n_unit, g$D)
  e[at] <- stats::rnorm(nrow(at))
  move <- shift + solve_upper(L, e)
  u_new <- u + move[at]
  new <- group_gradient(cm, g, state$values, u_new)
  # 反向的標準化殘差：L' (u - u' - P^-1 g(u'))
  back <- -move - solve_upper(L, solve_lower(L, new$G))
  r <- matrix(0, g$n_unit, g$D)
  for (i in seq_len(g$D)) for (k in i:g$D) r[, i] <- r[, i] + L[, k, i] * back[, k]
  have <- matrix(0, g$n_unit, g$D)
  have[at] <- 1
  active <- rowSums(have) > 0
  vals_new <- group_set(g, state$values, u_new)
  bad_open <- logical(g$n_unit)
  for (ii in seq_along(g$vars)) {
    rr <- g$tab$var == ii
    bad_ii <- !in_open_support(vals_new[[g$vars[ii]]][g$tab$elem[rr]], g$blocks[[ii]]$support)
    if (any(bad_ii)) bad_open[g$tab$unit[rr][bad_ii]] <- TRUE
  }
  log_ratio <- new$f - cur$f - rowSums(r^2 * have) / 2 + rowSums(e^2) / 2
  accept <- active & !bad_open & is.finite(new$f) & (log(stats::runif(g$n_unit)) < log_ratio)
  accept[is.na(accept)] <- FALSE
  take <- accept[g$tab$unit]
  u[take] <- u_new[take]
  state$values <- group_set_some(g, state$values, u, take)
  i <- match(paste(g$vars, collapse = "+"), names(state$groups))
  state$groups[[i]]$acc <- g$acc + accept
  state$groups[[i]]$tries <- g$tries + 1
  for (i in seq_along(g$vars)) {
    v <- g$vars[i]
    r <- g$tab$var == i
    state$accepted[[v]][g$tab$elem[r]] <- state$accepted[[v]][g$tab$elem[r]] + take[r]
    state$tries[[v]][g$tab$elem[r]] <- state$tries[[v]][g$tab$elem[r]] + 1
  }
  state
}

group_set_some <- function(g, values, u, take) {
  for (i in seq_along(g$vars)) {
    r <- g$tab$var == i & take
    values[[g$vars[i]]][g$tab$elem[r]] <- from_free(u[r], g$blocks[[i]]$support)
  }
  values
}

# ---- 概似不變的群移動（Liu & Sabatti, 2000）------------------------------------------
# 平移：t + delta。剪切：t + delta * w，w 是另一個長度相同的變數。兩者的伴隨變數 v 都加上
# k * delta，k 是 1、-1 或另一個不動的變數。縮放：t * exp(kappa)，伴隨變數乘上 exp(s * kappa)，
# s 是 -1 或 1。
# 哪些組合讓概似不變，用數值檢查：讀到這些變數的每個宣告，每一列的對數密度都不變。
# 移動時概似不變，所以沿著軌道的目標只剩先驗。目標是二次式時直接抽常態，
# 其他用切片抽樣（Neal, 2003）抽 delta 或 kappa

group_moves <- function(cm, plan) {
  # lasso 區塊不動：它的擴充變數 tau2 跨掃描保留，移動會打破兩者的關係
  cont <- Filter(\(b) b$update %in% c("mh", "normal", "gamma", "invgamma") &&
    length(b$mvn_children) == 0 && !any(vapply(b$children, \(ch) isTRUE(ch$dynamic), logical(1))), plan)
  readers <- lapply(plan, \(b) vapply(c(b$children, b$mvn_children), `[[`, integer(1), "decl"))
  out <- list()
  seen <- character()
  # 元素多的先當 t。b 平移配 theta 平移和反過來是同一條軌道，只留一個
  for (t in cont[order(-vapply(cont, `[[`, numeric(1), "n_elem"))]) {
    if (!all(is.infinite(t$support)) || t$n_elem < 10 || length(t$children) == 0 || !all(t$free %||% TRUE)) next
    if (length(dim(cm$values[[t$var]])) > 1) next
    others <- setdiff(names(readers)[vapply(readers, \(r) any(r %in% readers[[t$var]]), logical(1))], t$var)
    near <- cont[intersect(names(cont), others)]
    along <- Filter(\(w) length(cm$values[[w]]) == t$n_elem && length(dim(cm$values[[w]])) < 2, names(near))
    kinds <- c(list(list(type = "shift"), list(type = "scale")), lapply(along, \(w) list(type = "shear", by = w)))
    for (kind in kinds) {
      move <- find_move(cm, t, near[setdiff(names(near), kind$by)], others, readers, kind)
      if (is.null(move)) next
      moved <- c(t$var, names(move$coef))
      orbit <- paste(c(move$type, sort(moved), move$by), collapse = " ")
      if (orbit %in% seen) next
      seen <- c(seen, orbit)
      move$priors <- vapply(plan[moved], `[[`, integer(1), "prior_decl")
      move$n_scaled <- t$n_elem + sum(vapply(names(move$coef), \(v)
        if (move$type == "scale") move$coef[[v]] * sum(rep_len(plan[[v]]$free %||% TRUE, plan[[v]]$n_elem)) else 0, numeric(1)))
      move$quadratic <- is_quadratic(cm, plan, move)
      out <- c(out, list(move), carry_means(cm, plan, move))
    }
  }
  out
}

# 一種移動的伴隨變數：先對讀到 t 的每個宣告各自列出讓它不變的組合，再把共用的變數接起來，
# 最後檢查所有相關宣告。動到的變數少的先試
find_move <- function(cm, t, near, others, readers, kind, max_try = 1000) {
  opts <- lapply(near, \(b) move_options(cm, b, others, t$var, kind$type))
  base <- list(type = kind$type, t = t$var, by = kind$by)
  as_move <- function(idx) {
    coef <- lapply(names(idx), \(v) opts[[v]][[idx[[v]]]])
    names(coef) <- names(idx)
    move <- base
    move$coef <- coef[unlist(idx) > 1]
    move$decls <- sort(unique(unlist(readers[c(t$var, names(move$coef))])))
    move
  }
  found <- NULL
  for (k in readers[[t$var]]) {
    vs <- names(near)[vapply(names(near), \(v) k %in% readers[[v]], logical(1))]
    if (length(vs) == 0 || prod(lengths(opts[vs])) > max_try) return(NULL)
    grid <- expand.grid(lapply(opts[vs], seq_along))
    ok <- vapply(seq_len(nrow(grid)), \(i) {
      move <- as_move(as.list(grid[i, , drop = FALSE]))
      if (length(move$coef) == 0 || moves_multiplier(move)) return(FALSE)
      move$decls <- k
      is_invariant(cm, move)
    }, logical(1))
    if (!any(ok)) return(NULL)
    found <- if (is.null(found)) grid[ok, , drop = FALSE] else merge(found, grid[ok, , drop = FALSE])
    if (nrow(found) == 0) return(NULL)
  }
  found <- found[order(rowSums(found > 1)), , drop = FALSE]
  for (i in seq_len(min(nrow(found), 50))) {
    move <- as_move(as.list(found[i, , drop = FALSE]))
    if (!moves_multiplier(move) && is_invariant(cm, move)) return(move)
  }
  NULL
}

# 係數用到的變數自己也在動：就不是單純的平移，不收
moves_multiplier <- function(move) {
  moved <- c(move$t, names(move$coef))
  any(vapply(move$coef, \(k) is.list(k) && k$var %in% moved, logical(1))) || isTRUE(move$by %in% moved)
}

# 一個伴隨變數可能的係數。第一個一定是 0（不動）
move_options <- function(cm, b, others, t, type) {
  if (type == "scale") {
    if (all(is.infinite(b$support)) || (b$support[1] == 0 && is.infinite(b$support[2]))) return(list(0, -1, 1))
    return(list(0))
  }
  if (!all(is.infinite(b$support))) return(list(0))
  opts <- list(0, 1, -1)
  x <- cm$values[[b$var]]
  for (w in setdiff(others, c(b$var, t))) {
    m <- length(cm$values[[w]])
    if (m %in% c(1, length(x)) || identical(m, dim(x)[1])) {
      opts <- c(opts, list(list(var = w, sign = 1)), list(list(var = w, sign = -1)))
    }
  }
  opts
}

# 係數是 w 時，依序對到 v 的元素（w 的長度是 1、v 的長度或 v 的第一維，都是 R 的循環規則）
apply_move <- function(move, values, delta) {
  new <- values
  if (move$type != "scale") {
    new[[move$t]][] <- values[[move$t]] + delta * (if (is.null(move$by)) 1 else as.vector(values[[move$by]]))
    for (v in names(move$coef)) {
      k <- move$coef[[v]]
      k <- if (is.list(k)) k$sign * rep_len(as.vector(values[[k$var]]), length(values[[v]])) else k
      new[[v]][] <- as.vector(values[[v]]) + k * delta * (move$mask[[v]] %||% 1)
    }
  } else {
    new[[move$t]][] <- values[[move$t]] * exp(delta)
    for (v in names(move$coef)) new[[v]][] <- values[[v]] * exp(move$coef[[v]] * delta)
  }
  new
}

is_invariant <- function(cm, move, n_state = 3) {
  for (s in seq_len(n_state)) {
    values <- sorted_jitter(cm)
    new <- apply_move(move, values, c(0.37, -0.23, 0.11)[(s - 1) %% 3 + 1])
    fixed <- enforce_fixed(cm, new)
    for (v in names(cm$fixed)) if (!isTRUE(all.equal(fixed[[v]], new[[v]], tolerance = 1e-12))) return(FALSE)
    for (k in move$decls) {
      a <- decl_loglik(cm, k, values)
      b <- decl_loglik(cm, k, new)
      if (!all(is.finite(a)) || !all(is.finite(b)) || max(abs(a - b)) > 1e-8 * (1 + max(abs(a)))) return(FALSE)
    }
  }
  TRUE
}

# 沿著軌道的對數密度（到常數）：動到的變數的先驗，縮放再加 Jacobian。回傳 delta 的函數：
# 一次移動要求好幾個 delta，沒讀到動的變數的先驗引數與截斷只算一次
move_target <- function(cm, plan, move, values) {
  moved <- c(move$t, names(move$coef))
  priors <- lapply(move$priors, \(k) {
    d <- cm$ir$decls[[k]]
    slow <- \(new) sum(decl_loglik(cm, k, new))
    if (is.null(dist_table[[d$dist]]) || cm$families[[k]]$type %in% c("logit", "probit") || any(all.vars(d$rhs) %in% moved)) return(slow)
    entry <- dist_entry(d$dist)
    args <- decl_args(cm, k, values)
    if (!d$truncated) return(\(new) sum(entry$logd(decl_target(cm, k, new), args)))
    b <- decl_bounds(cm, k, values)
    mass <- log_trunc_mass(entry, b, args)
    \(new) {
      x <- decl_target(cm, k, new)
      out <- entry$logd(x, args) - mass
      out[!(x >= b$lower & x <= b$upper)] <- -Inf
      sum(out)
    }
  })
  ordered <- intersect(moved, names(cm$ordered))
  function(delta) {
    new <- apply_move(move, values, delta)
    out <- if (move$type == "scale") move$n_scaled * delta else 0
    for (f in priors) out <- out + f(new)
    for (v in ordered) out <- out + sum(order_penalty(cm, plan[[v]], new[[v]]))
    out
  }
}

move_logtarget <- function(cm, plan, move, values, delta) move_target(cm, plan, move, values)(delta)

# 平移與剪切時，動到的變數的先驗都是沒有截斷的常態，沿軌道的目標就是二次式。
# 有次序限制的變數要整段一起平移（大幅移動也不違反次序）才算，並數值檢查三點真在二次曲線上
is_quadratic <- function(cm, plan, move) {
  if (move$type == "scale") return(FALSE)
  normal <- vapply(move$priors, \(k) cm$ir$decls[[k]]$dist == "dnorm" && !cm$ir$decls[[k]]$truncated, logical(1))
  if (!all(normal)) return(FALSE)
  for (s in 1:2) {
    values <- sorted_jitter(cm)
    ord_vars <- intersect(c(move$t, names(move$coef)), names(cm$ordered))
    if (!all(vapply(ord_vars, \(v) all(vapply(c(-50, 50), \(d)
      all(order_penalty(cm, plan[[v]], apply_move(move, values, d)[[v]]) == 0), logical(1))), logical(1)))) {
      return(FALSE)
    }
    f <- vapply(c(-1, 0, 1), \(d) move_logtarget(cm, plan, move, values, d), numeric(1))
    if (!all(is.finite(f))) return(FALSE)
    a0 <- f[2]
    a1 <- (f[3] - f[1]) / 2
    a2 <- (f[3] - 2 * f[2] + f[1]) / 2
    for (d in c(-2.3, 1.7, 13.5)) {
      fd <- move_logtarget(cm, plan, move, values, d)
      pred <- a0 + a1 * d + a2 * d^2
      if (!is.finite(fd) || abs(fd - pred) > 1e-7 * (1 + abs(a0) + abs(pred))) return(FALSE)
    }
  }
  TRUE
}

# 平移 theta 時，把它的先驗平均讀到的參數（各群的平均）一起帶走。用 fix() 固定的元素不動。
# 只平移 theta 時，每一群的先驗都把它拉住，一次只能走一點點。帶著平均走，只剩固定的那一群在拉。
# 任何方向的平移都是合法的移動，目標包含所有動到的先驗，所以不需要概似以外的不變性
carry_means <- function(cm, plan, move) {
  if (move$type != "shift") return(NULL)
  k0 <- plan[[move$t]]$prior_decl
  d <- cm$ir$decls[[k0]]
  if (d$dist != "dnorm" || d$truncated) return(NULL)
  vars <- Filter(\(v) {
    b <- plan[[v]]
    b$update %in% c("normal", "mh") && all(is.infinite(b$support)) && !v %in% c(names(cm$ordered), names(move$coef)) &&
      length(b$mvn_children) == 0 && length(b$children) == 1 && b$children[[1]]$decl == k0
  }, intersect(all.vars(jaba.ir::ir_dist_args(d)$mean), names(plan)))
  # 平均要正好跟著平移（迴歸係數不會）
  vars <- Filter(\(v) {
    values <- jitter_values(cm, cm$values)
    new <- values
    new[[v]][] <- values[[v]] + 0.37
    isTRUE(all.equal(decl_args(cm, k0, new)$mean, decl_args(cm, k0, values)$mean + 0.37))
  }, vars)
  if (length(vars) != 1) return(NULL)
  move$coef[[vars]] <- 1
  move$mask <- stats::setNames(list(as.numeric(free_mask(cm, vars, length(cm$values[[vars]])))), vars)
  move$priors <- c(move$priors, stats::setNames(plan[[vars]]$prior_decl, vars))
  move$quadratic <- is_quadratic(cm, plan, move)
  list(move)
}

move_draw <- function(cm, plan, move, values) {
  target <- move_target(cm, plan, move, values)
  if (isTRUE(move$quadratic)) {
    # f(-1)、f(0)、f(1) 決定二次式，直接抽常態
    f <- vapply(c(-1, 0, 1), target, numeric(1))
    prec <- 2 * f[2] - f[1] - f[3]
    if (is.finite(prec) && prec > 0) {
      delta <- (f[3] - f[1]) / 2 / prec + stats::rnorm(1) / sqrt(prec)
      return(enforce_fixed(cm, apply_move(move, values, delta)))
    }
  }
  width <- 3 / sqrt(length(values[[move$t]]))
  if (!is.null(move$by)) width <- width / max(sqrt(mean(values[[move$by]]^2)), 1e-3)
  delta <- slice_draw(target, width)
  enforce_fixed(cm, apply_move(move, values, delta))
}

# 從 0 開始的一維切片抽樣（stepping out 加 shrinkage）
slice_draw <- function(f, width, max_out = 20) {
  f_na <- \(x) { y <- f(x); if (is.na(y)) -Inf else y }
  level <- f_na(0) - stats::rexp(1)
  # 目前的狀態密度是 0（例如使用者的步驟把參數推到很遠）：沒有切片可抽，不移動
  if (!is.finite(level)) return(0)
  lo <- -width * stats::runif(1)
  hi <- lo + width
  left <- floor(max_out * stats::runif(1))
  right <- max_out - 1 - left
  while (left > 0 && f_na(lo) > level) { lo <- lo - width; left <- left - 1 }
  while (right > 0 && f_na(hi) > level) { hi <- hi + width; right <- right - 1 }
  repeat {
    x <- stats::runif(1, lo, hi)
    if (f_na(x) > level) return(x)
    if (x < 0) lo <- x else hi <- x
    if (hi - lo < 1e-14 * width) return(0)
  }
}

# ---- 引擎 B：和完整的對數聯合密度比 ----------------------------------------------------

# 一組的目標：只動一部分單位時，總和的變化等於完整對數聯合密度的變化，沒動的單位不變
group_spread <- function(cm, g, values, n_points = 4) {
  u <- group_free(g, values)
  f0 <- group_logtarget(cm, g, values, u)
  jac <- \(u) sum(vapply(seq_along(g$vars), \(i) sum(log_jacobian(u[g$tab$var == i], g$blocks[[i]]$support)), numeric(1)))
  l0 <- full_logjoint(cm, values)
  max(vapply(seq_len(n_points), \(i) {
    on <- stats::runif(g$n_unit) < 0.5
    v <- u + on[g$tab$unit] * stats::rnorm(length(u), 0, 0.01)
    f1 <- group_logtarget(cm, g, values, v)
    l1 <- full_logjoint(cm, group_set(g, values, v))
    max(abs(sum(f1 - f0) - (l1 - l0 + jac(v) - jac(u))), abs((f1 - f0)[!on]), 0)
  }, numeric(1)))
}

# 群移動：沿軌道的目標減掉完整對數聯合密度（縮放先扣 Jacobian）是常數；並檢查二次式與縮放 Jacobian
move_spread <- function(cm, plan, move, values, n_points = 6) {
  d <- c(0, stats::rnorm(n_points, 0, 0.1))
  diffs <- vapply(d, \(x) move_logtarget(cm, plan, move, values, x) -
    (if (move$type == "scale") move$n_scaled * x else 0) - full_logjoint(cm, apply_move(move, values, x)), numeric(1))
  err <- diff(range(diffs))
  if (move$type == "scale") {
    # 檢查 n_scaled 等於自由元素對數體積的變化率
    moved <- c(move$t, names(move$coef))
    vol <- function(vals) {
      sum(vapply(moved, \(v) {
        fr <- rep_len(plan[[v]]$free %||% TRUE, plan[[v]]$n_elem)
        sum(log(abs(vals[[v]][fr])))
      }, numeric(1)))
    }
    err <- max(err, abs((vol(apply_move(move, values, 0.1)) - vol(values)) / 0.1 - move$n_scaled))
  }
  if (isTRUE(move$quadratic)) {
    f <- vapply(c(-1, 0, 1), \(x) move_logtarget(cm, plan, move, values, x), numeric(1))
    quad_err <- max(vapply(d, \(x) abs(move_logtarget(cm, plan, move, values, x) -
      (f[2] + (f[3] - f[1]) / 2 * x + (f[3] - 2 * f[2] + f[1]) / 2 * x^2)), numeric(1)))
    err <- max(err, quad_err)
  }
  err
}

#' Checks of the MH groups and group moves against the full joint density
#'
#' Engine B for the steps of [cond_gibbs()] that have no closed form. For each
#' group of MH blocks, the change of the group target must equal the
#' change of the full log joint density, and units that did not move must not
#' change. For each group move (`shift`, `scale`, `shear`), the target along the move must equal the full
#' log joint density up to a constant.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param values Values to check at (default: perturbed starting values).
#' @return A named vector of absolute errors (rounding error when correct).
#' @export
cond_check_mixing <- function(cm, plan = cond_plan(cm), values = NULL) {
  if (is.null(values)) values <- sorted_jitter(cm)
  groups <- mh_groups(cm, plan)
  moves <- group_moves(cm, plan)
  out <- c(vapply(groups, \(g) group_spread(cm, g, values), numeric(1)),
    vapply(moves, \(m) move_spread(cm, plan, m, values), numeric(1)))
  names(out) <- c(names(groups), vapply(moves, \(m) sprintf("%s(%s)", m$type, paste(c(m$t, m$by, names(m$mask)), collapse = ", ")), character(1)))
  out
}

# 起始值加擾動，再把有次序限制的變數排回來
sorted_jitter <- function(cm) {
  values <- enforce_fixed(cm, jitter_values(cm, cm$values))
  for (v in names(cm$ordered)) values[[v]][] <- sort_along(values[[v]], cm$ordered[[v]]$axis)
  values
}

# ---- 連結弱的群一起移動 ------------------------------------------------------------------
# 多群組模型的各群靠共同題目連起來。連結弱的時候，某幾群的能力、平均，連同主要由它們作答的題目
# 可以一起漂移，概似幾乎不變，逐區塊的 Gibbs 走這個方向非常慢。
#
# 給定各群的位移 x（長度是群數），題目 u 跟著移動資訊加權的平均 w_u = sum_g I_gu x_g / I_.u，
# 概似的二次近似變化是 Q(x) = sum_gu I_gu (x_g - w_u)^2，I_gu 是第 g 群在題目 u 上對能力的資訊。
# 給定能力時平均的精確度是 M = diag(人數 / 變異數)。Q x = lambda M x 的小特徵值就是慢的方向。
# 燒入期用當時的資訊算出方向並調步長，之後固定，所以是合法的（一維隨機漫步）MH。

link_setup <- function(cm, plan, moves, max_dirs = 3) {
  for (m in moves) {
    if (is.null(m$mask) || length(m$mask) != 1 || !is.null(cm$ordered[[m$t]])) next
    v <- names(m$mask)
    t <- plan[[m$t]]
    G <- length(cm$values[[v]])
    child <- plan[[v]]$children[[1]]
    if (G < 3 || length(t$children) != 1 || length(child$elem) != t$n_elem || anyNA(child$elem)) next
    items <- setdiff(names(m$coef), v)
    if (length(items) != 1) next
    b <- plan[[items]]
    k <- t$children[[1]]$decl
    ch <- Filter(\(ch) ch$decl == k, b$children)
    if (length(ch) != 1 || length(b$children) != 1) next
    row_unit <- ch[[1]]$unit_row %||% ch[[1]]$elem
    group <- integer(t$n_elem)
    group[cm$elem_of_row[[t$prior_decl]]] <- child$elem
    row_group <- group[t$children[[1]]$elem]
    if (is.null(row_unit) || anyNA(row_unit) || anyNA(row_group)) next
    return(list(move = m, mean = v, items = items, G = G, group = group, decl = k, row_unit = as.integer(row_unit),
      row_group = as.integer(row_group), unit = b$unit %||% seq_len(b$n_elem), max_dirs = max_dirs, dirs = list(),
      one = rep(1L, length(row_unit))))
  }
  NULL
}

# 目前狀態下的慢方向
link_directions <- function(cm, l, values, h = 1e-2) {
  at <- function(d) {
    new <- values
    new[[l$move$t]][] <- values[[l$move$t]] + d
    decl_loglik(cm, l$decl, new)
  }
  info <- pmax(-(at(h) - 2 * at(0) + at(-h)) / h^2, 0)
  U <- max(l$unit)
  I <- matrix(sum_by(as.vector(info), l$row_group + (l$row_unit - 1L) * l$G, l$G * U), l$G, U)
  W <- sweep(I, 2, pmax(colSums(I), 1e-10), "/")
  Q <- diag(rowSums(I), l$G) - I %*% t(W)
  Q <- (Q + t(Q)) / 2
  kp <- cm_prior_decl(cm, l$move$t)
  sd_elem <- rep(NA_real_, length(l$group))
  sd_elem[cm$elem_of_row[[kp]]] <- decl_args(cm, kp, values)$sd
  M <- pmax(sum_by(1 / sd_elem^2, l$group, l$G), 1e-8)
  e <- eigen(Q / sqrt(outer(M, M)), symmetric = TRUE)
  # 最小的那個是整體平移，已經有自己的移動。比值大於 1 的方向 Gibbs 自己就走得動
  use <- utils::head(rev(seq_len(l$G))[-1], l$max_dirs)
  use <- use[e$values[use] < 1]
  fixed <- which(l$move$mask[[l$mean]] == 0)
  Filter(Negate(is.null), lapply(use, \(j) {
    x <- e$vectors[, j] / sqrt(M)
    if (length(fixed) == 1) x <- x - x[fixed]
    mx <- max(abs(x))
    if (!is.finite(mx) || mx < 1e-12) return(NULL)
    x <- x / mx
    w <- as.vector(crossprod(W, x))
    # 題目元素的方向：整體平移的係數乘上該題的加權位移
    k <- l$move$coef[[l$items]]
    list(x = x, w = w[l$unit], coef = k, step = 1 / sqrt(max(sum((x * (Q %*% x))), 1)), acc = 0, tries = 0, n = 0)
  }))
}

cm_prior_decl <- function(cm, v) which(vapply(cm$ir$decls, \(d) d$type == "stoch" && d$target == v, logical(1)))[1]

link_step <- function(cm, plan, l, values) {
  target <- function(values) {
    out <- loglik_by(cm, l$decl, values, l$one, 1L)
    for (k in l$move$priors) out <- out + sum(decl_loglik(cm, k, values))
    o <- cm$ordered[[l$items]]
    if (!is.null(o)) out <- out + sum(order_penalty(cm, plan[[l$items]], values[[l$items]]))
    out
  }
  now <- NULL
  for (j in seq_along(l$dirs)) {
    d <- l$dirs[[j]]
    delta <- d$step * stats::rnorm(1)
    new <- values
    new[[l$move$t]][] <- values[[l$move$t]] + delta * d$x[l$group]
    new[[l$mean]][] <- values[[l$mean]] + delta * d$x * l$move$mask[[l$mean]]
    k <- if (is.list(d$coef)) d$coef$sign * rep_len(as.vector(values[[d$coef$var]]), length(d$w)) else d$coef
    new[[l$items]][] <- as.vector(values[[l$items]]) + k * d$w * delta
    now <- now %||% target(values)
    after <- target(new)
    ok <- is.finite(after) && log(stats::runif(1)) < after - now
    if (ok) {
      values <- new
      now <- after
    }
    d$acc <- d$acc + ok
    d$tries <- d$tries + 1
    l$dirs[[j]] <- d
  }
  list(link = l, values = values)
}

# 燒入期：四分之一與二分之一處重算方向，每 25 次調一次步長（目標接受率 0.44）
link_learn <- function(cm, state, it, n_burn) {
  l <- state$link
  if (is.null(l) || n_burn < 200) return(state)
  if (it %in% c(n_burn %/% 4, n_burn %/% 2)) {
    l$dirs <- link_directions(cm, l, state$values)
  } else if (it %% 25 == 0) {
    l$dirs <- lapply(l$dirs, \(d) {
      if (d$tries >= 20) {
        d$step <- d$step * exp(2 * (d$acc / d$tries - 0.44))
        d$acc <- d$tries <- 0
      }
      d
    })
  }
  state$link <- l
  state
}

# 掃描結尾的移動：概似不變的群移動，以及連結弱的群一起移動
add_moves <- function(cm, plan, state) {
  state$moves <- keep_seed(group_moves(cm, plan))
  state$link <- link_setup(cm, plan, state$moves)
  state
}
