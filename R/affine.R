# 仿射積分變數的快速路徑 -------------------------------------------------------------
#
# ECM 的 E 步與 CM 步要在每個積分節點算子宣告的概似。R/nodes.R 的作法是把式子在
# 「列 × 節點」上整個求值，N = 1000、J = 20、21 個節點時每個式子要配置 42 萬個元素，
# 每次迭代配置上百 MB。大部分模型的線性預測式對積分變數是仿射的：
#   eta(r, q) = g0[r] + sum_d G[r, d] * t(u_r, q, d)
# 所以只要以列為單位求值 1 + D 次得到 g0、G，其餘（展開到節點、算概似、乘節點權重）
# 在 C++ 的融合迴圈裡做（src/nodes.cpp 的 .affine_loglik、.affine_normal_part），
# 對數密度來自 libjaba/dist.hpp。
#
# 仿射與否先以擾動過的參數值和非整數的積分變數值檢查一次（結果存在 stack_cache），
# 不符合（例如 DINA 的乘積、LCA 的 mu[z]）就回傳 NULL，呼叫端退回原本的路徑。

affine_available <- function(setup) {
  # 聯合積分只收全是連續變數的（bifactor、SEM 的 eta1、eta2）；列舉的離散變數走原本的路徑
  !is.null(setup$latent) && !isTRUE(setup$discrete) && !is.null(setup$stack_cache) &&
    (!isTRUE(setup$joint) || length(setup$disc_cols) == 0)
}

affine_n_units <- function(setup, values) setup$n_units %||% length(values[[setup$latent]])

# 積分變數設成每個單位一個值（Tm 是單位 × 維度）
set_latent_units <- function(setup, values, Tm) {
  if (isTRUE(setup$joint)) return(set_joint(setup, values, Tm))
  v <- setup$latent
  if (!is.null(setup$scatter)) {
    values[[v]][setup$scatter$elem] <- Tm[setup$scatter$unit, 1]
  } else if (is.null(setup$unit_elems)) {
    values[[v]][] <- Tm[, 1]
  } else {
    for (d in seq_len(ncol(Tm))) values[[v]][setup$unit_elems[, d]] <- Tm[, d]
  }
  values
}

# 節點值（單位 × 節點 × 維度），每個 ECM 階段算一次。所有單位共用同一組格點時（不做適應、bifactor）
# 只傳 1 × Q × D，C++ 核心把它當共用格點讀：不複製 N 份，格點留在快取裡
affine_nodes <- function(setup, values) {
  cache <- setup$stack_cache
  if (is.null(cache$T)) {
    cache$T <- if (is.null(setup$node_array) || isTRUE(setup$shared_grid)) {
      dbl(array(setup$nodes, c(1L, dim(setup$nodes))))
    } else {
      dbl(node_values(setup, affine_n_units(setup, values)))
    }
  }
  cache$T
}

# 不動到使用者的亂數狀態
keep_seed <- function(expr) {
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = env)
  on.exit(if (had) assign(".Random.seed", old, envir = env) else if (exists(".Random.seed", envir = env)) rm(".Random.seed", envir = env))
  expr
}

# 檢查用的非整數積分變數值（確定性，不用亂數）
probe_units <- function(n, D, s = 1) matrix(s * sin(seq_len(n * D) * 1.618 + 0.3) * 1.7, n, D)

near <- function(a, b) {
  ok <- (is.finite(a) & is.finite(b) & abs(a - b) <= 1e-9 * (1 + abs(a) + abs(b))) | (!is.finite(a) & identical_nonfinite(a, b))
  all(ok)
}
identical_nonfinite <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)

# 式子對積分變數的仿射係數：list(g0 = 長度 n_rows，G = n_rows × D)。求值失敗回傳 NULL
latent_affine_coef <- function(cm, setup, k, expr, values) {
  n_rows <- cm$ir$decls[[k]]$n_rows
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  f <- function(Tm) rep_len(eval_decl(cm, k, expr, set_latent_units(setup, values, Tm)), n_rows)
  tryCatch({
    z <- matrix(0, n, D)
    g0 <- f(z)
    G <- matrix(0, n_rows, D)
    for (d in seq_len(D)) {
      e <- z
      e[, d] <- 1
      G[, d] <- f(e) - g0
    }
    list(g0 = g0, G = G)
  }, error = function(e) NULL)
}

# 式子是不是對積分變數仿射（擾動參數後，用兩組非整數的積分變數值檢查一次，結果快取）
affine_verified <- function(cm, setup, k, expr, values, unit) {
  key <- paste0("aff:", k, ":", deparse1(expr))
  cache <- setup$stack_cache
  if (!is.null(cache[[key]])) return(cache[[key]])
  ok <- keep_seed({
    set.seed(20261222)
    vj <- jitter_values(cm, values)
    co <- latent_affine_coef(cm, setup, k, expr, vj)
    n <- affine_n_units(setup, values)
    D <- ncol(setup$nodes)
    n_rows <- cm$ir$decls[[k]]$n_rows
    good <- !is.null(co) && all(is.finite(co$g0)) && all(is.finite(co$G)) && all(co$G[is.na(unit), ] == 0)
    for (s in c(1, -2.3)) {
      if (!good) break
      Tm <- probe_units(n, D, s)
      # 聯合積分裡一個元素可以屬於好幾個單位（bifactor 的 g[人]）：用寫回後實際的值
      if (isTRUE(setup$joint)) Tm <- get_joint(setup, set_joint(setup, vj, Tm))
      direct <- tryCatch(rep_len(eval_decl(cm, k, expr, set_latent_units(setup, vj, Tm)), n_rows), error = function(e) NULL)
      u <- ifelse(is.na(unit), 1L, unit)
      pred <- co$g0 + rowSums(co$G * Tm[u, , drop = FALSE])
      good <- !is.null(direct) && near(pred, direct)
    }
    good
  })
  cache[[key]] <- ok
  ok
}

# 一個子宣告的分配資訊：kind（同 .affine_loglik）、線性預測式，以及不讀積分變数的其他參數
affine_family <- function(cm, setup, k, values) {
  d <- cm$ir$decls[[k]]
  # 反應本身是積分變數（SEM 的 eta2 ~ normal(beta * eta1, ...)）：在節點上反應也會變，不能當成固定資料
  if (d$truncated || d$target %in% setup$latent) return(NULL)
  lat <- setup$latent
  free_of_latent <- function(...) !any(unlist(lapply(list(...), all.vars)) %in% lat)
  y <- decl_target(cm, k, values)
  none <- numeric(0)
  one <- matrix(0, 0, 0)
  if (is_ordinal_dist(d$dist)) {
    a <- jaba.ir::ir_dist_args(d)
    if (!free_of_latent(a$cut, a$disc)) return(NULL)
    cut <- eval_decl_mat(cm, k, a$cut, values)
    disc <- if (is.null(a$disc)) matrix(1, 1, 1) else eval_decl_mat(cm, k, a$disc, values)
    return(list(kind = 3L, eta = a$eta, y = dbl(y), a1 = none, a2 = none, otype = ordinal_type(d$dist),
      cut = dbl(cut), disc = dbl(disc)))
  }
  fam <- cm$families[[k]]
  if (fam$type == "logit") {
    if (!free_of_latent(fam$size)) return(NULL)
    return(list(kind = 0L, eta = fam$eta, y = dbl(y), a1 = dbl(rep_len(eval_decl(cm, k, fam$size, values), d$n_rows)),
      a2 = none, otype = 0L, cut = one, disc = one))
  }
  if (fam$type == "probit") {
    return(list(kind = 1L, eta = fam$eta, y = dbl(y), a1 = none, a2 = none, otype = 0L, cut = one, disc = one))
  }
  if (fam$type == "gauss") {
    if (!free_of_latent(fam$scale)) return(NULL)
    sd <- rep_len(eval_decl(cm, k, fam$scale, values), d$n_rows)
    resp <- if (fam$log_response) log(y) else y
    jac <- if (fam$log_response) -resp else none
    return(list(kind = 2L, eta = fam$eta, y = dbl(resp), a1 = dbl(sd), a2 = dbl(jac), otype = 0L, cut = one, disc = one))
  }
  NULL
}

# NRM：z = Z0 + Z1 t（一維積分變數），回傳 kind 4 的分配資訊。
# 線性檢查與「Z0、Z1 各依賴哪些參數」每個 ECM 階段只做一次（cat_affine_deps()）；
# 之後 Z0、Z1 各自依讀到的參數快取：更新斜率時 Z0 不重算，更新截距時 Z1 不重算
affine_cat_family <- function(cm, setup, k, values, unit) {
  d <- cm$ir$decls[[k]]
  if (d$dist != "dcatlogit" || d$truncated || ncol(setup$nodes) != 1 || anyNA(unit)) return(NULL)
  z <- jaba.ir::ir_dist_args(d)$z
  n_units <- affine_n_units(setup, values)
  at <- function(v, t) eval_decl_mat(cm, k, z, set_latent_units(setup, v, matrix(t, n_units, 1)))
  cache <- setup$stack_cache
  key <- paste0("catdep:", k)
  dep <- if (is.null(cache)) NULL else cache[[key]]
  if (is.null(dep)) {
    setup_cat <- setup
    setup_cat$cat_decl <- k
    setup_cat$cat_unit <- unit
    dep <- tryCatch(cat_affine_deps(cm, setup_cat, z, values, at), error = function(e) FALSE)
    if (!is.null(cache)) cache[[key]] <- dep
  }
  if (isFALSE(dep)) return(NULL)
  Z0 <- memo_by_vars(setup, paste0("catZ0:", k), dep$z0, values, \() at(values, 0))
  Z1 <- memo_by_vars(setup, paste0("catZ1:", k), dep$z1, values, \() at(values, 1) - Z0)
  none <- numeric(0)
  list(kind = 4L, y = dbl(decl_target(cm, k, values)), a1 = none, a2 = none, otype = 0L,
    cut = dbl(Z0), disc = dbl(Z1), g0 = numeric(d$n_rows), G = matrix(0, d$n_rows, 1))
}

# z 對積分變數是不是仿射，以及 Z0、Z1 各依賴哪些估計的參數：
# 優先呼叫 jaba.ir::ir_cat_deps() 做零亂數符號拆解（即使斜率起始值全為 0 也不漏判）；
# 若含自訂函數或聯合潛在變數，再退回擾動探測
cat_affine_deps <- function(cm, setup, z, values, at) {
  n_units <- affine_n_units(setup, values)
  at_vec <- function(v, tv) eval_decl_mat(cm, setup$cat_decl, z, set_latent_units(setup, v, matrix(tv, n_units, 1)))
  if (!isTRUE(setup$joint) && length(setup$latent) == 1L && all(expr_call_heads(z) %in% std_ast_funs)) {
    cd <- jaba.ir::ir_cat_deps(cm$ir, setup$cat_decl, setup$latent, est_vars = cm$est_vars, templates = list())
    if (!is.null(cd) && isTRUE(cd$affine)) {
      Z0 <- at(values, 0)
      Z1 <- at(values, 1) - Z0
      if (!all(is.finite(Z0)) || !all(is.finite(Z1))) return(FALSE)
      if (!is.null(setup$cat_unit)) {
        tv <- probe_units(n_units, 1, 1)[, 1]
        pred <- Z0 + Z1 * tv[setup$cat_unit]
        got <- at_vec(values, tv)
        if (!all(is.finite(got)) || max(abs(got - pred)) > 1e-8 * (1 + max(abs(got)))) return(FALSE)
      }
      vars <- expr_vars(z, values, setup)
      base_dep <- setdiff(vars, cm$est_vars)
      return(list(z0 = union(base_dep, cd$est_z0), z1 = union(base_dep, cd$est_z1)))
    }
  }
  probes <- keep_seed({
    set.seed(20261222)
    list(sorted_jitter(cm), sorted_jitter(cm))
  })
  for (vj in probes) {
    Z0 <- at(vj, 0)
    Z1 <- at(vj, 1) - Z0
    scale <- 1 + max(abs(Z0), abs(Z1))
    if (!all(is.finite(Z0)) || !all(is.finite(Z1))) return(FALSE)
    if (max(abs(at(vj, 2) - (Z0 + 2 * Z1))) > 1e-8 * scale) return(FALSE)
    if (!is.null(setup$cat_unit)) {
      tv <- probe_units(n_units, 1, 1)[, 1]
      if (isTRUE(setup$joint)) tv <- get_joint(setup, set_joint(setup, vj, matrix(tv, n_units, 1)))[, 1]
      pred <- Z0 + Z1 * tv[setup$cat_unit]
      got <- at_vec(vj, tv)
      if (!all(is.finite(got)) || max(abs(got - pred)) > 1e-8 * (1 + max(abs(got)))) return(FALSE)
    }
  }
  vj <- probes[[1]]
  Z0 <- at(vj, 0)
  Z1 <- at(vj, 1) - Z0
  scale <- 1 + max(abs(Z0), abs(Z1))
  vars <- expr_vars(z, vj, setup)
  est <- intersect(vars, cm$est_vars)
  dep0 <- dep1 <- setdiff(vars, est)
  for (v in est) {
    vp <- keep_seed({
      set.seed(20261224 + match(v, est))
      out <- vj
      out[[v]] <- jitter_values(cm, vj)[[v]]
      out
    })
    if (identical(vp[[v]], vj[[v]])) {
      dep0 <- c(dep0, v)
      dep1 <- c(dep1, v)
      next
    }
    moved <- tryCatch({
      P0 <- at(vp, 0)
      P1 <- at(vp, 1) - P0
      c(!all(is.finite(P0)) || max(abs(P0 - Z0)) > 1e-10 * scale,
        !all(is.finite(P1)) || max(abs(P1 - Z1)) > 1e-10 * scale)
    }, error = function(e) c(TRUE, TRUE))
    if (moved[1]) dep0 <- c(dep0, v)
    if (moved[2]) dep1 <- c(dep1, v)
  }
  list(z0 = dep0, z1 = dep1)
}

# 子宣告 k 的對數概似。W 是 NULL 時回傳單位 × 節點的加總，否則回傳每列 sum_q W ll（長度 n_rows）。
# unit 是每列讀的單位（1 起算）。不適用時回傳 NULL
affine_loglik <- function(cm, setup, k, values, unit, W = NULL) {
  unit <- as.integer(unit)
  fa <- affine_parts(cm, setup, k, values, unit)
  if (is.null(fa)) return(NULL)
  Wm <- if (is.null(W)) matrix(0, 0, 0) else dbl(W)
  out <- .affine_loglik(fa$kind, fa$y, fa$g0, fa$G, unit, affine_nodes(setup, values), fa$a1, fa$a2, fa$otype,
    fa$cut, fa$disc, Wm, as.integer(affine_n_units(setup, values)), row_freq(setup, k) %||% numeric(0))
  if (is.null(W)) out else as.vector(out)
}

# 分配的資訊與線性預測式的係數。不適用時回傳 NULL
affine_parts <- function(cm, setup, k, values, unit) {
  if (!affine_available(setup)) return(NULL)
  # 依賴剪枝：分配的其他參數（切點、斜率）與線性預測式的係數各自依「式子讀到的變數」快取。
  # 牛頓步只改切點時，g0、G 不重算（反之亦然）
  d <- cm$ir$decls[[k]]
  fa <- memo_by_vars(setup, paste0("fam:", k), decl_vars(cm, k, setup), values, \() {
    f <- affine_family(cm, setup, k, values)
    if (is.null(f)) f <- affine_cat_family(cm, setup, k, values, unit)
    f %||% FALSE
  })
  if (isFALSE(fa)) return(NULL)
  if (is.null(fa$g0)) {
    if (!affine_verified(cm, setup, k, fa$eta, values, unit)) return(NULL)
    co <- memo_by_vars(setup, paste0("coef:", k), expr_vars(fa$eta, values, setup), values, \() {
      latent_affine_coef(cm, setup, k, fa$eta, values) %||% FALSE
    })
    if (isFALSE(co)) return(NULL)
    fa$g0 <- dbl(co$g0)
    fa$G <- dbl(co$G)
  }
  fa
}

# 類別概似在節點權重下的期望值，加上 moved 各方向的梯度與負 Hessian，依 group 加總（.affine_score）。
# moved 是空的時候只有期望值。moved 不經過快取：移動過的值只用一次，存進去會把目前的值擠掉
affine_score <- function(cm, setup, k, values, moved, h, unit, W, group, n, hess) {
  if (!has_score(cm, k)) return(NULL)
  unit <- as.integer(unit)
  base <- affine_parts(cm, setup, k, values, unit)
  if (is.null(base)) return(NULL)
  d <- cm$ir$decls[[k]]
  cat <- d$dist == "dcatlogit"
  a <- jaba.ir::ir_dist_args(d)
  ok <- TRUE
  bumped <- lapply(moved, \(v) {
    changed <- names(v)[!mapply(identical, v, values[names(v)])]
    out <- base[c("g0", "G", "cut", "disc")]
    if (cat) {
      n_units <- affine_n_units(setup, v)
      z <- \(t) eval_decl_mat(cm, k, a$z, set_latent_units(setup, v, matrix(t, n_units, 1)))
      z0 <- z(0)
      return(utils::modifyList(out, list(cut = dbl(z0), disc = dbl(z(1) - z0))))
    }
    if (any(all.vars(a$cut) %in% changed)) out$cut <- dbl(eval_decl_mat(cm, k, a$cut, v))
    if (any(all.vars(a$disc) %in% changed)) out$disc <- dbl(eval_decl_mat(cm, k, a$disc, v))
    if (any(all.vars(a$eta) %in% changed)) {
      co <- latent_affine_coef(cm, setup, k, a$eta, v)
      if (is.null(co)) {
        ok <<- FALSE
        return(out)
      }
      out$g0 <- dbl(co$g0)
      out$G <- dbl(co$G)
    }
    out
  })
  if (!ok) return(NULL)
  .affine_score(score_kind(d$dist), base$y, base[c("g0", "G", "cut", "disc")], bumped, h, unit, affine_nodes(setup, values), dbl(W),
    hess, as.integer(group), as.integer(n), row_freq(setup, k) %||% numeric(0))
}

# 常態區塊一個子宣告的期望貢獻（同 child_normal_part_nodes()，但不展開節點）。
# 線性預測式對區塊變數 x 與積分變數雙線性：eta = A + B x + sum_d (C_d + D_d x) t_d
child_normal_part_affine <- function(cm, setup, b, child, values, weights) {
  if (!affine_available(setup) || isTRUE(child$dynamic) || b$var %in% setup$latent) return(NULL)
  k <- child$decl
  fam <- cm$families[[k]]
  if (!fam$type %in% c("logit", "probit", "gauss") || cm$ir$decls[[k]]$truncated ||
    cm$ir$decls[[k]]$target %in% setup$latent) {
    return(NULL)
  }
  unit <- as.integer(latent_elem(setup, k))
  rows <- !is.na(child$elem)
  if (anyNA(unit[rows])) return(NULL)
  n <- affine_n_units(setup, values)
  D <- ncol(setup$nodes)
  n_rows <- cm$ir$decls[[k]]$n_rows
  f <- function(vals, x, Tm) {
    vals[[b$var]][] <- x
    rep_len(eval_decl(cm, k, fam$eta, set_latent_units(setup, vals, Tm)), n_rows)
  }
  coef <- function(vals) {
    z <- matrix(0, n, D)
    A <- f(vals, 0, z)
    Bc <- f(vals, 1, z) - A
    C <- Dm <- matrix(0, n_rows, D)
    for (d in seq_len(D)) {
      e <- z
      e[, d] <- 1
      C[, d] <- f(vals, 0, e) - A
      Dm[, d] <- f(vals, 1, e) - A - Bc - C[, d]
    }
    list(A = A, B = Bc, C = C, D = Dm)
  }
  key <- paste0("bil:", k, ":", b$var)
  cache <- setup$stack_cache
  if (is.null(cache[[key]])) {
    cache[[key]] <- keep_seed({
      set.seed(20261222)
      vj <- jitter_values(cm, values)
      co <- tryCatch(coef(vj), error = function(e) NULL)
      good <- !is.null(co) && all(is.finite(unlist(co)))
      for (s in c(1, -2.3)) {
        if (!good) break
        Tm <- probe_units(n, D, s)
        if (isTRUE(setup$joint)) Tm <- get_joint(setup, set_joint(setup, vj, Tm))
        xr <- s * cos(seq_along(values[[b$var]]) * 2.1 + 0.4)
        direct <- tryCatch(f(vj, xr, Tm), error = function(e) NULL)
        u <- ifelse(is.na(unit), 1L, unit)
        xe <- ifelse(rows, xr[ifelse(rows, child$elem, 1L)], 0)
        tt <- Tm[u, , drop = FALSE]
        pred <- co$A + co$B * xe + rowSums((co$C + co$D * xe) * tt)
        good <- !is.null(direct) && near(pred[rows], direct[rows])
      }
      good
    })
  }
  if (!isTRUE(cache[[key]])) return(NULL)
  co <- tryCatch(coef(values), error = function(e) NULL)
  if (is.null(co)) return(NULL)
  y <- decl_target(cm, k, values)
  kind <- c(logit = 0L, probit = 1L, gauss = 2L)[[fam$type]]
  a1 <- if (fam$type == "logit") {
    if (any(all.vars(fam$size) %in% setup$latent)) return(NULL)
    rep_len(eval_decl(cm, k, fam$size, values), n_rows)
  } else if (fam$type == "gauss") {
    if (any(all.vars(fam$scale) %in% setup$latent)) return(NULL)
    rep_len(eval_decl(cm, k, fam$scale, values), n_rows)
  } else numeric(0)
  if (fam$type == "gauss" && fam$log_response) y <- log(y)
  sel <- which(rows)
  x <- values[[b$var]][child$elem[sel]]
  p <- .affine_normal_part(kind, dbl(co$A[sel]), dbl(co$B[sel]), dbl(co$C[sel, , drop = FALSE]),
    dbl(co$D[sel, , drop = FALSE]), dbl(x), unit[sel], affine_nodes(setup, values), dbl(weights),
    dbl(y[sel]), dbl(if (length(a1)) a1[sel] else 0))
  e <- child$elem[sel]
  f <- row_freq(setup, k)[sel] %||% 1
  list(prec = sum_by(as.vector(p$prec) * f, e, b$n_elem), num = sum_by(as.vector(p$num) * f, e, b$n_elem))
}

# ---- 依賴剪枝的快取 ----------------------------------------------------------------------
# 式子讀到的變數（不含積分變數：仿射係數在積分變數設成 0、1 時求得，和它目前的值無關）
expr_vars <- function(expr, values, setup) setdiff(intersect(all.vars(expr), names(values)), setup$latent)

decl_vars <- function(cm, k, setup) {
  d <- cm$ir$decls[[k]]
  vars <- c(d$target, unlist(lapply(jaba.ir::ir_dist_args(d), all.vars)))
  setdiff(intersect(vars, names(cm$values)), setup$latent)
}

# 這些變數的值和上次一樣就回傳上次的結果（存在這個 ECM 階段的 stack_cache）
memo_by_vars <- function(setup, key, vars, values, compute) {
  cache <- setup$stack_cache
  snap <- values[vars]
  hit <- cache[[key]]
  if (!is.null(hit) && identical(hit$snap, snap)) return(hit$val)
  val <- compute()
  cache[[key]] <- list(snap = snap, val = val)
  val
}
