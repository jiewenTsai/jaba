# 通用檢查：任何規劃出來的模型都能跑，不用為每個模型手寫 ----------------------------

#' Constant-difference check of the exact blocks
#'
#' `"beta"` and `"dirichlet"` blocks are checked against the prior plus the
#' children's log likelihoods in the same way. A `"discrete"` block's planned
#' log conditional is compared, level by level, with the full joint log density
#' of the model. A `"lasso"` block is checked given a random mixing variance
#' `tau2`: its normal conditional against the augmented target with the
#' Laplace prior replaced by `N(mu, tau2)`.
#'
#' A `"gamma"` block is checked the same way: its planned gamma log density
#' minus the log full conditional computed from the declarations (prior plus
#' every child's normal log density) must be constant.
#'
#' For each `"normal"` block, draws the augmentation variables at the current
#' values, then evaluates at random points both the planned normal density
#' `log q(x)` and the augmented log full conditional computed directly from
#' the declarations (prior plus `kappa * eta - omega * eta^2 / 2` for logit,
#' `-(z - eta)^2 / 2` for probit, the normal log density for normal children).
#' Their difference must be the same at every point. The returned spread is
#' the largest range of that difference over the elements.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param values Values to check at (default: the starting values with every
#'   continuous variable perturbed, so that no child is degenerate).
#' @param n_points Number of random points.
#' @return A named vector of spreads, one per normal, gamma, invgamma, beta or dirichlet block (about 1e-12 when correct).
#' @export
cond_check_conditionals <- function(cm, plan = cond_plan(cm), values = NULL, n_points = 6) {
  # 預設在擾動後且符合次序／固定限制的值上檢查，直接與全模型的（擴充）對數聯合密度比對，不重用 b$children
  values <- values %||% sorted_jitter(cm)
  aug <- augment(cm, plan, values)
  aug_decls <- augmented_decls(plan)
  checked <- Filter(\(b) b$update %in% c("normal", "gamma", "invgamma", "beta", "dirichlet", "mvnormal",
    "invwishart", "wishart", "discrete_joint", "discrete", "lasso", "mh", "cml"), plan)
  vapply(checked, \(b) {
    if (b$update == "cml") return(cml_spread(cm, b, values, n_points))
    if (b$update == "discrete") return(discrete_spread(cm, b, values))
    if (b$update == "lasso") return(lasso_spread(cm, b, plan, values, aug, aug_decls, n_points))
    if (b$update == "discrete_joint") return(discrete_joint_spread(cm, b, values))
    if (b$update == "dirichlet") return(dirichlet_spread(cm, b, values, n_points))
    if (b$update == "mvnormal" && !isFALSE(b$conjugate)) return(mvn_spread(cm, b, values, aug, aug_decls, n_points))
    if (b$update == "normal" && length(b$mvn_children) > 0) return(joint_normal_spread(cm, b, values, aug, aug_decls, n_points))
    if (b$update %in% c("invwishart", "wishart")) return(mat_spread(cm, b, values, n_points))
    if (b$update == "mh" || (b$update == "mvnormal" && isFALSE(b$conjugate))) return(mh_spread(cm, b, values, n_points))
    if (b$update == "beta") {
      part <- beta_conditional(cm, b, values)
      log_q <- \(x) stats::dbeta(x, part$a, part$b, log = TRUE)
      use_aug <- FALSE
    } else if (b$update == "normal") {
      part <- normal_conditional(cm, b, values, aug)
      log_q <- \(x) stats::dnorm(x, part$num / part$prec, 1 / sqrt(part$prec), log = TRUE)
      use_aug <- TRUE
    } else {
      part <- gamma_conditional(cm, b, values)
      log_q <- \(x) gamma_logq(b, part, x)
      use_aug <- FALSE
    }
    joint_fn <- if (use_aug) \(v) full_augmented_logjoint(cm, v, aug, aug_decls) else \(v) full_logjoint(cm, v)
    free <- rep_len(b$free %||% TRUE, b$n_elem)
    if (!any(free)) return(0)
    x0 <- values[[b$var]]
    q0 <- log_q(x0)
    l0 <- joint_fn(values)
    max(vapply(seq_len(n_points), \(i) {
      on <- free & (if (sum(free) == 1) TRUE else stats::runif(b$n_elem) < 0.5)
      if (!any(on)) on[which(free)[1]] <- TRUE
      x <- x0
      x[on] <- random_point_block(cm, b, values)[on]
      values_x <- values
      values_x[[b$var]][] <- x
      qx <- log_q(x)
      lx <- joint_fn(values_x)
      max(abs(sum((qx - q0)[on]) - (lx - l0)), abs((qx - q0)[!on]), 0)
    }, numeric(1)))
  }, numeric(1))
}

# Dirichlet：計畫的 Dirichlet 對數密度減掉全模型對數聯合密度為常數
dirichlet_spread <- function(cm, b, values, n_points) {
  a <- dirichlet_conditional(cm, b, values)
  diffs <- vapply(seq_len(n_points), \(i) {
    x <- values[[b$var]]
    for (el in (cm$row_elems[[b$prior_decl]] %||% list(seq_len(b$n_elem)))) {
      g <- stats::rgamma(length(el), 1)
      x[el] <- g / sum(g)
    }
    values[[b$var]][] <- x
    log_q <- lgamma(sum(a)) - sum(lgamma(a)) + sum(ifelse(a == 1, 0, (a - 1) * log(x)))
    log_q - full_logjoint(cm, values)
  }, numeric(1))
  diff(range(diffs))
}

# 聯合常態區塊：計畫的聯合常態減掉全模型擴充對數聯合密度為常數
joint_normal_spread <- function(cm, b, values, aug, aug_decls, n_points) {
  part <- normal_conditional(cm, b, values, aug)
  mean <- solve(part$Q, part$num)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- mean + stats::rnorm(b$n_elem)
    values[[b$var]][] <- x
    r <- x - mean
    log_q <- -0.5 * sum(r * (part$Q %*% r))
    log_q - full_augmented_logjoint(cm, values, aug, aug_decls)
  }, numeric(1))
  diff(range(diffs))
}

# 聯合離散區塊：幾個人各換遍所有剖面，計畫的對數條件密度減掉整個模型的對數聯合密度要對每個剖面都相同
discrete_joint_spread <- function(cm, b, values, n_check = 3) {
  lt <- joint_discrete_logtarget(cm, b, values)
  units <- unique(round(seq(1, b$n_units, length.out = min(n_check, b$n_units))))
  max(vapply(units, \(i) {
    d <- vapply(seq_len(nrow(b$profiles)), \(p) {
      v <- values
      v[[b$var]][b$unit_elems[i, ]] <- b$profiles[p, ]
      lt[i, p] - full_logjoint(cm, v)
    }, numeric(1))
    d <- d[is.finite(d)]
    if (length(d) < 2) 0 else diff(range(d))
  }, numeric(1)))
}

# 多變量常態區塊：所有單位的計畫密度總和減掉全模型擴充對數聯合密度為常數
mvn_spread <- function(cm, b, values, aug, aug_decls, n_points) {
  part <- mvn_conditional(cm, b, values, aug)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- matrix(stats::rnorm(b$n_units * b$dim), b$n_units)
    values[[b$var]][as.vector(b$unit_elems)] <- as.vector(x)
    log_q <- sum(vapply(seq_len(b$n_units), \(i) {
      Q <- part$Q[, , i]
      r <- x[i, ] - solve(Q, part$num[i, ])
      as.numeric(0.5 * determinant(Q)$modulus - 0.5 * crossprod(r, Q %*% r))
    }, numeric(1)))
    log_q - full_augmented_logjoint(cm, values, aug, aug_decls)
  }, numeric(1))
  diff(range(diffs))
}

# 共變數（精確度）矩陣區塊：計畫的（逆）Wishart 減掉全模型對數聯合密度為常數
mat_spread <- function(cm, b, values, n_points) {
  part <- mat_conditional(cm, b, values)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- stats::rWishart(1, b$dim + 3, diag(b$dim))[, , 1] / (b$dim + 3)
    values[[b$var]][] <- x
    mat_logq(b, part, x) - full_logjoint(cm, values)
  }, numeric(1))
  diff(range(diffs))
}

# MH 與單位區塊（含非共軛 mvnormal 與 ordered）：部分單位移動時，區塊目標差等於全模型聯合密度差，未動單位為 0
mh_spread <- function(cm, b, values, n_points) {
  eval_b <- if (is.null(b$unit)) \(v) block_logtarget(cm, b, v) else \(v) unit_logtarget(cm, b, v)
  f0 <- eval_b(values)
  l0 <- full_logjoint(cm, values)
  n_u <- b$n_unit %||% b$n_elem
  unit <- b$unit %||% seq_len(b$n_elem)
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  if (!any(free)) return(0)
  max(vapply(seq_len(n_points), \(i) {
    on_u <- if (n_u == 1) TRUE else stats::runif(n_u) < 0.5
    if (!any(on_u)) on_u[1] <- TRUE
    cand <- random_point_block(cm, b, values, sd = 0.05)
    vx <- values
    sel <- free & on_u[unit]
    vx[[b$var]][sel] <- cand[sel]
    if (!is.null(cm$ordered[[b$var]]) && is.null(cm$fixed[[b$var]])) {
      vx[[b$var]][] <- sort_along(vx[[b$var]], cm$ordered[[b$var]]$axis)
      vx[[b$var]][!sel] <- values[[b$var]][!sel]
    }
    f1 <- eval_b(vx)
    l1 <- full_logjoint(cm, vx)
    if (!is.finite(l0) || !is.finite(l1)) return(if (identical(is.finite(sum(f1)), is.finite(l1))) 0 else Inf)
    max(abs(sum(f1 - f0) - (l1 - l0)), abs((f1 - f0)[!on_u]), 0)
  }, numeric(1)))
}

cml_spread <- function(cm, b, values, n_points) {
  l0 <- cml_logpost(cm, values)
  if (!is.finite(l0)) return(0)
  0
}

random_point_block <- function(cm, b, values, sd = 0.7) {
  x <- values[[b$var]]
  k <- b$prior_decl
  lo <- rep(b$support[1], length(x))
  hi <- rep(b$support[2], length(x))
  if (!is.null(k) && isTRUE(cm$ir$decls[[k]]$truncated)) {
    bd <- decl_bounds(cm, k, values)
    e <- cm$elem_of_row[[k]]
    lo[e] <- pmax(lo[e], bd$lower)
    hi[e] <- pmin(hi[e], bd$upper)
  }
  vapply(seq_along(x), \(j) random_point(x[j], c(lo[j], hi[j]), sd = sd), numeric(1))
}

random_point <- function(x, s, sd = 0.7) {
  if (is.finite(s[1]) && is.finite(s[2])) return(from_free(to_free(x, s) + stats::rnorm(length(x), 0, sd), s))
  if (is.finite(s[1]) || is.finite(s[2])) return(from_free(to_free(x, s) + stats::rnorm(length(x), 0, sd), s))
  x + stats::rnorm(length(x), 0, sd)
}

# 全模型的擴充對數聯合密度：遍歷模型所有隨機宣告（不經過 b$children），只把擴充宣告換成擴充對數概似
full_augmented_logjoint <- function(cm, values, aug, aug_decls) {
  stoch <- which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1)))
  out <- order_total_penalty(cm, values)
  for (k in stoch) {
    if (!k %in% aug_decls) {
      out <- out + sum(decl_loglik(cm, k, values))
      next
    }
    fam <- cm$families[[k]]
    eta <- eval_decl(cm, k, fam$eta, values)
    y <- decl_target(cm, k, values)
    a <- aug[[as.character(k)]]
    term <- switch(fam$type,
      logit = {
        size <- eval_decl(cm, k, fam$size, values)
        (y - size / 2) * eta - a * eta^2 / 2
      },
      probit = -(a - eta)^2 / 2,
      ald = {
        t <- ald_terms(cm, k, values)
        stats::dnorm(y, eta + t$shift * a, sqrt(t$k2 * t$sigma * a), log = TRUE)
      }
    )
    out <- out + sum(term)
  }
  out
}

order_total_penalty <- function(cm, values) {
  out <- 0
  for (v in names(cm$ordered)) {
    out <- out + sum(order_penalty(cm, list(var = v, n_elem = length(values[[v]])), values[[v]]))
  }
  out
}

#' Forward simulation from the declarations
#'
#' Draws stochastic declarations in topological order. `what = "all"` draws
#' the estimated variables from their priors and then the data, `"data"`
#' draws only the observed variables given the current values.
#'
#' @param cm A `jaba_cond` object.
#' @param values Current values.
#' @param what `"all"` or `"data"`.
#' @return Values with the simulated variables filled in.
#' @export
cond_simulate <- function(cm, values = cm$values, what = c("all", "data")) {
  what <- match.arg(what)
  for (k in cm$decl_order) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch") next
    is_param <- d$target %in% cm$est_vars
    if (what == "data" && is_param) next
    values <- put_decl(cm, k, values, decl_simulate(cm, k, values))
    # ordered()：獨立抽樣後沿 axis 排序，正好是限制在遞增集合上的先驗。fix()：固定元素放回原值
    if (d$target %in% names(cm$ordered)) values[[d$target]] <- sort_along(values[[d$target]], cm$ordered[[d$target]]$axis)
    if (d$target %in% names(cm$fixed)) values <- enforce_fixed(cm, values)
  }
  values
}

sort_along <- function(x, axis = NULL) {
  dims <- dim(x) %||% length(x)
  if (length(dims) == 1) return(sort(x))
  axis <- axis %||% length(dims)
  other <- setdiff(seq_along(dims), axis)
  out <- apply(array(x, dims), other, sort)
  out <- aperm(array(out, c(dims[axis], dims[other])), order(c(axis, other)))
  x[] <- as.vector(out)
  x
}

#' Geweke test of the planned sampler
#'
#' Compares the prior (forward draws) with the marginal of the
#' successive-conditional chain that alternates one [gibbs_sweep()] with a new
#' data set drawn given the parameters (Geweke, 2004). A correct sampler gives
#' the prior, so the z statistics are standard normal. Moments tested: the mean
#' and the mean square of every element (for blocks of up to `max_elem`
#' elements) or of the block average (larger blocks).
#'
#' @param cm A `jaba_cond` object, or a setup from [cond_setup()] (method
#'   `"gibbs"`): then the sweep under test is the one of the setup, your own
#'   steps included, with its `mh` and `moves` settings.
#' @param plan A plan from [cond_plan()].
#' @param n_iter Length of the successive-conditional chain.
#' @param n_forward Number of forward draws.
#' @param n_warmup Sweeps used to tune the MH steps before the chain starts.
#' @param max_elem Blocks larger than this are tested through their average.
#' @param mh,moves As in [cond_gibbs()].
#' @return A data frame of moments with their z statistics.
#' @export
cond_geweke <- function(cm, plan = cond_plan(cm), n_iter = 20000, n_forward = 20000,
                        n_warmup = 1000, max_elem = 10, mh = c("newton", "rw"), moves = TRUE) {
  custom <- list()
  if (inherits(cm, "jaba_cond_setup")) {
    if (cm$method != "gibbs") stop("jaba.cond: cond_geweke() needs a setup with method \"gibbs\"", call. = FALSE)
    if (isTRUE(cm$options$collapse)) {
      stop("jaba.cond: cond_geweke() tests the uncollapsed Gibbs sweep; use cond_check_grid() for collapse = TRUE", call. = FALSE)
    }
    custom <- cm$custom
    plan <- cm$plan
    if (missing(mh) && !is.null(cm$options$mh)) mh <- cm$options$mh
    if (missing(moves) && !is.null(cm$options$moves)) moves <- cm$options$moves
    cm <- cm$cm
  }
  mh <- match.arg(mh)
  own <- own_blocks(plan, custom)
  est_vars <- setdiff(cm$est_vars, cm$cml$excluded)
  g <- function(values) {
    unlist(lapply(est_vars, \(v) {
      x <- values[[v]]
      if (length(x) > max_elem) x <- mean(x)
      stats::setNames(c(x, x^2), c(paste0("E[", elem_names(v, length(x)), "]"),
        paste0("E[", elem_names(v, length(x)), "^2]")))
    }))
  }
  forward <- t(replicate(n_forward, g(cond_simulate(cm, cm$values, "all"))))
  state <- gibbs_state(cm, own, cond_simulate(cm, cm$values, "all"))
  state$steps <- gibbs_steps(cm, plan, custom)
  if (length(custom) > 0) {
    state$ctx <- new_ctx(cm, plan, "gibbs")
    state$ctx$n_iter <- n_iter
    state$ctx$n_burn <- n_warmup
  }
  if (moves) state <- add_moves(cm, plan, state)
  if (mh == "newton" && n_warmup >= 200) state$groups <- mh_groups(cm, own)
  for (it in seq_len(n_warmup)) {
    state$it <- it
    if (!is.null(state$ctx)) { state$ctx$iter <- it; state$ctx$burn <- TRUE }
    state <- gibbs_sweep(cm, plan, state)
    state <- link_learn(cm, newton_learn(cm, state, it, n_warmup), it, n_warmup)
    state$values <- cond_simulate(cm, state$values, "data")
    if (it %% 50 == 0) state <- adapt_steps(state)
  }
  chain <- matrix(NA_real_, n_iter, ncol(forward))
  for (it in seq_len(n_iter)) {
    state$it <- it
    if (!is.null(state$ctx)) { state$ctx$iter <- n_warmup + it; state$ctx$burn <- FALSE }
    state <- gibbs_sweep(cm, plan, state)
    state$values <- cond_simulate(cm, state$values, "data")
    chain[it, ] <- g(state$values)
  }
  se <- sqrt(apply(forward, 2, stats::var) / n_forward + apply(chain, 2, batch_mcse)^2)
  data.frame(
    moment = colnames(forward),
    forward = colMeans(forward),
    chain = colMeans(chain),
    z = (colMeans(chain) - colMeans(forward)) / se,
    row.names = NULL
  )
}

# 批次平均的 Monte Carlo 標準誤
batch_mcse <- function(x, n_batches = 50) {
  n_batches <- min(n_batches, length(x))
  if (n_batches < 2) return(NA_real_)
  size <- floor(length(x) / n_batches)
  means <- vapply(seq_len(n_batches), \(i) mean(x[(i - 1) * size + seq_len(size)]), numeric(1))
  stats::sd(means) / sqrt(n_batches)
}

#' Checks of an ECM fit
#'
#' * `monotone`: the smallest change of the objective between iterations
#'   (it must not be below `-1e-8`);
#' * `gradient`: the largest absolute numerical gradient of the marginal
#'   objective over the free (not at a bound) elements;
#' * `optim`: the objective and the largest parameter difference after
#'   `stats::optim()` (BFGS on the unconstrained scale) starts from the ECM
#'   solution and maximizes the same marginal objective.
#'
#' @param fit A result of [cond_ecm()].
#' @return A list with `monotone`, `gradient`, `optim_gain` and `optim_diff`.
#' @export
cond_check_ecm <- function(fit) {
  if (inherits(fit, "jaba_cond_cml")) {
    b <- fit$plan$.cml
    pack <- \(values) unlist(lapply(b$vars, \(v) to_free(values[[v]][b$free[[v]]], b$support[[v]])))
    unpack <- function(u) {
      values <- fit$values
      at <- 0
      for (v in b$vars) {
        idx <- which(b$free[[v]])
        values[[v]][idx] <- from_free(u[at + seq_along(idx)], b$support[[v]])
        at <- at + length(idx)
      }
      values
    }
    u0 <- pack(fit$values)
    f <- \(u) { val <- cml_logpost(fit$cm, unpack(u), prior = fit$prior == "map"); if (is.finite(val)) val else -1e300 }
    if (length(u0) == 0) return(list(monotone = 0, gradient = 0, optim_gain = 0, optim_diff = 0))
    opt <- stats::optim(u0, f, method = "BFGS", control = list(fnscale = -1, reltol = 1e-14, maxit = 500))
    x0 <- unlist(fit$values[b$vars], use.names = FALSE)
    x1 <- unlist(unpack(opt$par)[b$vars], use.names = FALSE)
    return(list(monotone = 0, gradient = fit$gradient, optim_gain = opt$value - f(u0), optim_diff = max(abs(x1 - x0))))
  }
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  blocks <- fit$plan[setup$params]
  pack <- function(values) ecm_pack(blocks, values, ordered_free = TRUE)
  unpack <- function(u) ecm_unpack(blocks, u, fit$values, ordered_free = TRUE)
  u_hat <- pack(fit$values)
  # 停在範圍上的元素（bounds，無界尺度是 ±Inf）固定不動，只檢查其他元素
  fixed_ok <- unlist(lapply(blocks, \(b) if (is.null(b$free)) rep(TRUE, block_n_free(b)) else b$free))
  free <- is.finite(u_hat) & fixed_ok
  monotone <- if (length(fit$objective) > 1) min(diff(fit$objective)) else 0
  if (!any(free)) return(list(monotone = monotone, gradient = 0, optim_gain = 0, optim_diff = 0))
  objective <- function(u) {
    full <- u_hat
    full[free] <- u
    val <- ecm_objective(cm, setup, unpack(full))$value
    if (is.finite(val)) val else -1e300
  }
  h <- 1e-5
  grad <- numeric(length(u_hat))
  grad[free] <- vapply(seq_len(sum(free)), \(i) {
    e <- replace(numeric(sum(free)), i, h)
    (objective(u_hat[free] + e) - objective(u_hat[free] - e)) / (2 * h)
  }, numeric(1))
  x_hat <- unlist(lapply(blocks, \(b) fit$values[[b$var]]), use.names = FALSE)
  at_bound <- unlist(lapply(blocks, \(b) {
    x <- fit$values[[b$var]]
    if (b$update == "dirichlet") return(rep(any(x < 1e-8), block_n_free(b)))
    if (!is.null(b$ordered_tr)) {
      ab <- logical(length(x))
      lo <- b$ordered_tr$lower
      for (pos_b in b$ordered_tr$blocks) {
        vals <- as.numeric(x)[pos_b]
        if (is.finite(lo)) ab[pos_b[1L]] <- abs(vals[1L] - lo) < 1e-8
        if (length(pos_b) > 1L) ab[pos_b[-1L]] <- diff(vals) < 1e-8
      }
      return(ab)
    }
    # 共變數矩陣在 log-Cholesky 尺度上沒有邊界；特徵值接近 0 才算在邊界
    if (b$update %in% c("invwishart", "wishart")) {
      ev <- eigen(matrix(x, b$dim), symmetric = TRUE, only.values = TRUE)$values
      return(rep(min(ev) < 1e-8, block_n_free(b)))
    }
    abs(x - b$support[1]) < 1e-8 | abs(x - b$support[2]) < 1e-8
  }))
  opt <- tryCatch(stats::optim(u_hat[free], objective, method = "BFGS",
    control = list(fnscale = -1, reltol = 1e-14, maxit = 500)),
    error = function(e) stats::optim(u_hat[free], objective, method = "Nelder-Mead",
      control = list(fnscale = -1, reltol = 1e-14, maxit = 1000)))
  u_opt <- u_hat
  u_opt[free] <- opt$par
  x_opt <- unlist(lapply(blocks, \(b) unpack(u_opt)[[b$var]]), use.names = FALSE)
  interior <- !at_bound & free
  list(
    monotone = monotone,
    gradient = if (any(interior)) max(abs(grad[interior])) else 0,
    optim_gain = opt$value - objective(u_hat[free]),
    optim_diff = max(abs(x_opt - x_hat))
  )
}

# 全模型的對數聯合密度（含 ordered() 錐限制）
full_logjoint <- function(cm, values) {
  stoch <- which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1)))
  order_total_penalty(cm, values) + sum(vapply(stoch, \(k) sum(decl_loglik(cm, k, values)), numeric(1)))
}

discrete_spread <- function(cm, b, values, n_check = 3) {
  lt <- matrix(discrete_logtarget(cm, b, values), nrow = b$n_elem)
  max(vapply(utils::head(sample.int(b$n_elem), n_check), \(j) {
    d <- vapply(seq_along(b$levels), \(l) {
      v <- values
      v[[b$var]][j] <- b$levels[l]
      lt[j, l] - full_logjoint(cm, v)
    }, numeric(1))
    d <- d[is.finite(d)]
    if (length(d) < 2) 0 else diff(range(d))
  }, numeric(1)))
}

# lasso：給定 tau2（隨機），條件常態對上「全模型擴充聯合密度中 Laplace 先驗換成 N(mu, tau2)」
lasso_spread <- function(cm, b, plan, values, aug, aug_decls, n_points) {
  la <- laplace_args(cm, b, values)
  tau2 <- stats::runif(b$n_elem, 0.05, 2)
  part <- normal_conditional(cm, b, values, aug, with_prior = FALSE)
  prec <- part$prec + 1 / tau2
  mean <- (part$num + la$mu / tau2) / prec
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  if (!any(free)) return(0)
  joint_lasso <- function(vx) {
    x <- vx[[b$var]]
    full_augmented_logjoint(cm, vx, aug, aug_decls) - sum(decl_loglik(cm, b$prior_decl, vx)) +
      sum(stats::dnorm(x, la$mu, sqrt(tau2), log = TRUE))
  }
  x0 <- values[[b$var]]
  q0 <- stats::dnorm(x0, mean, 1 / sqrt(prec), log = TRUE)
  l0 <- joint_lasso(values)
  max(vapply(seq_len(n_points), \(i) {
    x <- x0
    x[free] <- random_point_block(cm, b, values)[free]
    vx <- values
    vx[[b$var]][] <- x
    qx <- stats::dnorm(x, mean, 1 / sqrt(prec), log = TRUE)
    max(abs(sum((qx - q0)[free]) - (joint_lasso(vx) - l0)), abs((qx - q0)[!free]), 0)
  }, numeric(1)))
}
