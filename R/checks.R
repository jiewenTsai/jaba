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
  # 預設在擾動後的值上檢查：起始值常讓子宣告的貢獻退化（例如潛在變數全為 0 時迴歸係數的子宣告是常數）
  values <- values %||% jitter_values(cm, cm$values)
  aug <- augment(cm, plan, values)
  exact <- Filter(\(b) b$update %in% c("normal", "gamma", "invgamma", "beta", "dirichlet", "mvnormal",
    "invwishart", "wishart", "discrete_joint", "discrete", "lasso") && !isFALSE(b$conjugate), plan)
  vapply(exact, \(b) {
    if (b$update == "discrete") return(discrete_spread(cm, b, values))
    if (b$update == "lasso") return(lasso_spread(cm, b, values, aug, n_points))
    if (b$update == "discrete_joint") return(discrete_joint_spread(cm, b, values))
    if (b$update == "dirichlet") return(dirichlet_spread(cm, b, values, n_points))
    if (b$update == "mvnormal") return(mvn_spread(cm, b, values, aug, n_points))
    if (b$update == "normal" && length(b$mvn_children) > 0) return(joint_normal_spread(cm, b, values, aug, n_points))
    if (b$update %in% c("invwishart", "wishart")) return(mat_spread(cm, b, values, n_points))
    if (b$update == "beta") {
      part <- beta_conditional(cm, b, values)
      log_q <- \(x) stats::dbeta(x, part$a, part$b, log = TRUE)
      target <- \(v) block_logtarget(cm, b, v)
    } else if (b$update == "normal") {
      part <- normal_conditional(cm, b, values, aug)
      log_q <- \(x) stats::dnorm(x, part$num / part$prec, 1 / sqrt(part$prec), log = TRUE)
      target <- \(v) augmented_target(cm, b, v, aug)
    } else {
      part <- gamma_conditional(cm, b, values)
      log_q <- \(x) gamma_logq(b, part, x)
      target <- \(v) block_logtarget(cm, b, v)
    }
    diffs <- sapply(seq_len(n_points), \(i) {
      x <- random_point(values[[b$var]], b$support)
      values_x <- values
      values_x[[b$var]][] <- x
      log_q(x) - target(values_x)
    })
    # 只有一個元素的區塊，sapply() 回傳向量：固定成「元素 × 點」的矩陣
    diffs <- matrix(diffs, nrow = b$n_elem)
    max(apply(diffs, 1, \(d) diff(range(d))))
  }, numeric(1))
}

# Dirichlet：計畫的 Dirichlet 對數密度減掉先驗加上每個 categorical 子宣告的對數概似（向量只有一個條件分配）
dirichlet_spread <- function(cm, b, values, n_points) {
  a <- dirichlet_conditional(cm, b, values)
  diffs <- vapply(seq_len(n_points), \(i) {
    g <- stats::rgamma(b$n_elem, 1)
    x <- g / sum(g)
    values[[b$var]][] <- x
    log_q <- lgamma(sum(a)) - sum(lgamma(a)) + sum((a - 1) * log(x))
    target <- decl_loglik(cm, b$prior_decl, values) +
      sum(vapply(b$children, \(ch) sum(decl_loglik(cm, ch$decl, values)), numeric(1)))
    log_q - target
  }, numeric(1))
  diff(range(diffs))
}

# 聯合常態區塊（平均讀到它的 multi_normal 子宣告）：計畫的聯合常態減掉擴充後的全條件與 multi_normal 的對數密度
joint_normal_spread <- function(cm, b, values, aug, n_points) {
  part <- normal_conditional(cm, b, values, aug)
  mean <- solve(part$Q, part$num)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- mean + stats::rnorm(b$n_elem)
    values[[b$var]][] <- x
    r <- x - mean
    log_q <- -0.5 * sum(r * (part$Q %*% r))
    target <- sum(augmented_target(cm, b, values, aug)) +
      sum(vapply(b$mvn_children, \(ch) sum(decl_loglik(cm, ch$decl, values)), numeric(1)))
    log_q - target
  }, numeric(1))
  diff(range(diffs))
}

# 聯合離散區塊：幾個人各換遍所有剖面，計畫的對數條件密度減掉整個模型的對數聯合密度
# （所有隨機宣告加總，不用規劃器的子宣告清單）要對每個剖面都相同
discrete_joint_spread <- function(cm, b, values, n_check = 3) {
  lt <- joint_discrete_logtarget(cm, b, values)
  stoch <- which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1)))
  full <- function(v) sum(vapply(stoch, \(k) sum(decl_loglik(cm, k, v)), numeric(1)))
  units <- unique(round(seq(1, b$n_units, length.out = min(n_check, b$n_units))))
  max(vapply(units, \(i) {
    d <- vapply(seq_len(nrow(b$profiles)), \(p) {
      v <- values
      v[[b$var]][b$unit_elems[i, ]] <- b$profiles[p, ]
      lt[i, p] - full(v)
    }, numeric(1))
    d <- d[is.finite(d)]
    if (length(d) < 2) 0 else diff(range(d))
  }, numeric(1)))
}

# 多變量常態區塊：所有單位的計畫密度總和減掉擴充後的全條件總和
mvn_spread <- function(cm, b, values, aug, n_points) {
  part <- mvn_conditional(cm, b, values, aug)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- matrix(stats::rnorm(b$n_units * b$dim), b$n_units)
    values[[b$var]][as.vector(b$unit_elems)] <- as.vector(x)
    log_q <- sum(vapply(seq_len(b$n_units), \(i) {
      Q <- part$Q[, , i]
      r <- x[i, ] - solve(Q, part$num[i, ])
      as.numeric(0.5 * determinant(Q)$modulus - 0.5 * crossprod(r, Q %*% r))
    }, numeric(1)))
    target <- sum(decl_loglik(cm, b$prior_decl, values))
    for (child in b$children) {
      fam <- cm$families[[child$decl]]
      rows <- !is.na(child$unit)
      eta <- eval_decl(cm, child$decl, fam$eta, values)[rows]
      y <- decl_target(cm, child$decl, values)[rows]
      a <- aug[[as.character(child$decl)]][rows]
      target <- target + sum(switch(fam$type,
        logit = (y - rep_len(eval_decl(cm, child$decl, fam$size, values), length(rows))[rows] / 2) * eta - a * eta^2 / 2,
        probit = -(a - eta)^2 / 2,
        gauss = stats::dnorm(if (fam$log_response) log(y) else y, eta,
          eval_decl(cm, child$decl, fam$scale, values)[rows], log = TRUE)))
    }
    log_q - target
  }, numeric(1))
  diff(range(diffs))
}

# 共變數（精確度）矩陣區塊：計畫的（逆）Wishart 減掉先驗加上子宣告的多變量常態
mat_spread <- function(cm, b, values, n_points) {
  part <- mat_conditional(cm, b, values)
  diffs <- vapply(seq_len(n_points), \(p) {
    x <- stats::rWishart(1, b$dim + 3, diag(b$dim))[, , 1] / (b$dim + 3)
    values[[b$var]][] <- x
    target <- decl_loglik(cm, b$prior_decl, values) +
      sum(vapply(b$children, \(ch) sum(decl_loglik(cm, ch$decl, values)), numeric(1)))
    mat_logq(b, part, x) - target
  }, numeric(1))
  diff(range(diffs))
}

random_point <- function(x, s) {
  # 兩邊有界（例如 Beta 的 (0, 1)）：在 logit 尺度上擾動，才不會反射到另一邊界之外
  if (is.finite(s[1]) && is.finite(s[2])) return(from_free(to_free(x, s) + stats::rnorm(length(x), 0, 0.7), s))
  u <- x + stats::rnorm(length(x), 0, 0.7)
  lo <- if (is.finite(s[1])) s[1] else -Inf
  hi <- if (is.finite(s[2])) s[2] else Inf
  u <- ifelse(u <= lo, lo + abs(u - lo) + 1e-3, u)
  ifelse(u >= hi, hi - abs(u - hi) - 1e-3, u)
}

# 擴充後的對數全條件，直接從宣告算（不經過 c0、c1 分解）
augmented_target <- function(cm, b, values, aug) {
  k <- b$prior_decl
  out <- numeric(b$n_elem)
  out[cm$elem_of_row[[k]]] <- decl_loglik(cm, k, values)
  for (child in b$children) {
    child <- child_at(cm, child, values)
    fam <- cm$families[[child$decl]]
    rows <- !is.na(child$elem)
    eta <- eval_decl(cm, child$decl, fam$eta, values)[rows]
    y <- decl_target(cm, child$decl, values)[rows]
    a <- aug[[as.character(child$decl)]][rows]
    term <- switch(fam$type,
      logit = {
        size <- eval_decl(cm, child$decl, fam$size, values)[rows]
        (y - size / 2) * eta - a * eta^2 / 2
      },
      probit = -(a - eta)^2 / 2,
      ald = {
        t <- ald_terms(cm, child$decl, values)
        stats::dnorm(y, eta + t$shift[rows] * a, sqrt((t$k2 * t$sigma)[rows] * a), log = TRUE)
      },
      gauss = {
        resp <- if (fam$log_response) log(y) else y
        s <- eval_decl(cm, child$decl, fam$scale, values)[rows]
        stats::dnorm(resp, eta, s, log = TRUE)
      }
    )
    out <- out + sum_by(term, child$elem[rows], b$n_elem)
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
    custom <- cm$custom
    plan <- cm$plan
    if (missing(mh) && !is.null(cm$options$mh)) mh <- cm$options$mh
    if (missing(moves) && !is.null(cm$options$moves)) moves <- cm$options$moves
    cm <- cm$cm
  }
  mh <- match.arg(mh)
  own <- own_blocks(plan, custom)
  g <- function(values) {
    unlist(lapply(cm$est_vars, \(v) {
      x <- values[[v]]
      if (length(x) > max_elem) x <- mean(x)
      stats::setNames(c(x, x^2), c(paste0("E[", elem_names(v, length(x)), "]"),
        paste0("E[", elem_names(v, length(x)), "^2]")))
    }))
  }
  forward <- t(replicate(n_forward, g(cond_simulate(cm, cm$values, "all"))))
  state <- gibbs_state(cm, own, cond_simulate(cm, cm$values, "all"))
  state$steps <- gibbs_steps(cm, plan, custom)
  if (moves) state <- add_moves(cm, plan, state)
  if (mh == "newton" && n_warmup >= 200) state$groups <- mh_groups(cm, own)
  for (it in seq_len(n_warmup)) {
    state$it <- it
    state <- gibbs_sweep(cm, plan, state)
    state <- link_learn(cm, newton_learn(cm, state, it, n_warmup), it, n_warmup)
    state$values <- cond_simulate(cm, state$values, "data")
    if (it %% 50 == 0) state <- adapt_steps(state)
  }
  chain <- matrix(NA_real_, n_iter, ncol(forward))
  for (it in seq_len(n_iter)) {
    state$it <- it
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
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  blocks <- fit$plan[setup$params]
  pack <- function(values) ecm_pack(blocks, values)
  unpack <- function(u) ecm_unpack(blocks, u, fit$values)
  u_hat <- pack(fit$values)
  # 停在範圍上的元素（bounds，無界尺度是 ±Inf）固定不動，只檢查其他元素
  fixed_ok <- unlist(lapply(blocks, \(b) if (is.null(b$free)) rep(TRUE, block_n_free(b)) else b$free))
  free <- is.finite(u_hat) & fixed_ok
  objective <- function(u) {
    full <- u_hat
    full[free] <- u
    ecm_objective(cm, setup, unpack(full))$value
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
    # 共變數矩陣在 log-Cholesky 尺度上沒有邊界；特徵值接近 0 才算在邊界
    if (b$update %in% c("invwishart", "wishart")) {
      ev <- eigen(matrix(x, b$dim), symmetric = TRUE, only.values = TRUE)$values
      return(rep(min(ev) < 1e-8, block_n_free(b)))
    }
    abs(x - b$support[1]) < 1e-8 | abs(x - b$support[2]) < 1e-8
  }))
  opt <- stats::optim(u_hat[free], objective, method = "BFGS",
    control = list(fnscale = -1, reltol = 1e-14, maxit = 500))
  u_opt <- u_hat
  u_opt[free] <- opt$par
  x_opt <- unlist(lapply(blocks, \(b) unpack(u_opt)[[b$var]]), use.names = FALSE)
  list(
    monotone = min(diff(fit$objective)),
    gradient = max(abs(grad[!at_bound & free])),
    optim_gain = opt$value - objective(u_hat[free]),
    optim_diff = max(abs(x_opt - x_hat))
  )
}

# 離散區塊：計畫的每個值的對數條件（discrete_logtarget()）減掉整個模型的對數聯合密度，對每個值要相同
full_logjoint <- function(cm, values) {
  stoch <- which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1)))
  sum(vapply(stoch, \(k) sum(decl_loglik(cm, k, values)), numeric(1)))
}

discrete_spread <- function(cm, b, values, n_check = 3) {
  lt <- matrix(discrete_logtarget(cm, b, values), nrow = b$n_elem)
  max(vapply(utils::head(sample.int(b$n_elem), n_check), \(j) {
    d <- vapply(seq_along(b$levels), \(l) {
      v <- values
      v[[b$var]][j] <- b$levels[l]
      lt[j, l] - full_logjoint(cm, v)
    }, numeric(1))
    diff(range(d))
  }, numeric(1)))
}

# lasso：給定 tau2（隨機），條件常態對上「Laplace 先驗換成 N(mu, tau2)」的擴充目標
lasso_spread <- function(cm, b, values, aug, n_points) {
  la <- laplace_args(cm, b, values)
  tau2 <- stats::runif(b$n_elem, 0.05, 2)
  part <- normal_conditional(cm, b, values, aug, with_prior = FALSE)
  prec <- part$prec + 1 / tau2
  mean <- (part$num + la$mu / tau2) / prec
  e <- cm$elem_of_row[[b$prior_decl]]
  diffs <- sapply(seq_len(n_points), \(i) {
    x <- random_point(values[[b$var]], b$support)
    vx <- values
    vx[[b$var]][] <- x
    prior_ll <- numeric(b$n_elem)
    prior_ll[e] <- decl_loglik(cm, b$prior_decl, vx)
    target <- augmented_target(cm, b, vx, aug) - prior_ll + stats::dnorm(x, la$mu, sqrt(tau2), log = TRUE)
    stats::dnorm(x, mean, 1 / sqrt(prec), log = TRUE) - target
  })
  diffs <- matrix(diffs, nrow = b$n_elem)
  max(apply(diffs, 1, \(d) diff(range(d))))
}
