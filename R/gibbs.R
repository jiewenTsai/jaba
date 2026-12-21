# Gibbs 引擎：MH 區塊、擴充變數、常態區塊 ------------------------------------------

#' Gibbs sampler built from the plan
#'
#' One sweep runs in this order:
#'
#' 0. every `"discrete"` block (a categorical or Bernoulli variable), from its
#'    exact conditional over all its values; then every `"dirichlet"` and
#'    `"beta"` block, from its conjugate conditional;
#' 1. every `"mh"` block, with the augmentation variables integrated out
#'    (the target is the exact conditional of the block);
#' 2. the augmentation variables of every logit child (Pólya–Gamma) and probit
#'    child (Albert–Chib) of a `"normal"` block, given everything;
#' 3. every `"normal"` block, given the augmentation variables;
#' 4. every `"gamma"` block (a precision with a gamma prior) and `"invgamma"`
#'    block (a variance with an inverse gamma prior), from its exact conditional.
#'
#' Steps 1 and 2 together draw (block, augmentation) from a valid joint
#' kernel, because the augmentation variables are drawn after the MH step and
#' do not enter it. So the sweep leaves the posterior invariant.
#'
#' MH steps are random walks on an unconstrained scale (log or logit of the
#' prior support), with the Jacobian. During burn-in the step size of each
#' element is tuned toward an acceptance rate of 0.44 every 50 sweeps.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param n_iter Number of kept sweeps.
#' @param n_burn Number of burn-in sweeps.
#' @param init Starting values (a named list like `cm$values`).
#' @param monitor Variables to store.
#' @param rng `"r"` draws the augmentation variables (Polya-Gamma, probit)
#'   with R's generator, one row after another. `"stream"` splits the rows
#'   into batches of 4096, each with its own xoshiro256++ stream seeded from
#'   R's generator, and draws the batches on several threads (see
#'   [cond_threads()]). Both are reproducible with `set.seed()`; `"stream"`
#'   gives the same draws whatever the number of threads, but not the same
#'   draws as `"r"`.
#' @param adapt_joint Adaptive Metropolis for blocks whose units have several
#'   elements (the steps or cutpoints of an item, a two-dimensional
#'   person). During the second quarter of burn-in the sampler records each
#'   unit's elements on the unconstrained scale. From the middle of burn-in on
#'   it proposes all elements of a unit together from a normal with that
#'   unit's sample covariance (Haario, Saksman & Tamminen, 2001), and tunes one
#'   scale per unit toward an acceptance rate of 0.234 until burn-in ends.
#'   After burn-in the proposal is fixed, so the kept draws come from a fixed
#'   MH kernel that leaves the posterior invariant. A joint move costs two
#'   evaluations of the unit targets, against two per element. Off by
#'   default: on PCM, GPCM, GRM and TPPCM (N = 1000, J = 8) it halves the
#'   time per sweep but lowers the effective sample size per element about
#'   as much, because the covariance is learned along the chain, where the
#'   person values move too, while each step targets the conditional given
#'   them. On NRM it doubles the effective sample size per second.
#' @return A list with `draws` (a matrix, one column per element), `accept`
#'   (MH acceptance rates by block), `values` (the last state) and `plan`.
#' @export
cond_gibbs <- function(cm, plan = cond_plan(cm), n_iter = 2000, n_burn = 1000,
                       init = cm$values, monitor = setdiff(cm$est_vars, cm$cml$excluded), rng = c("r", "stream"),
                       adapt_joint = FALSE) {
  rng <- match.arg(rng)
  old <- options(jaba.cond.rng = rng)
  on.exit(options(old), add = TRUE)
  state <- gibbs_state(cm, plan, init)
  col_names <- unlist(lapply(monitor, \(v) elem_names(v, length(init[[v]]))))
  draws <- matrix(NA_real_, n_iter, length(col_names), dimnames = list(NULL, col_names))
  state$n_burn <- if (adapt_joint) n_burn else 0
  for (it in seq_len(n_burn + n_iter)) {
    state$it <- it
    state <- gibbs_sweep(cm, plan, state)
    if (it <= n_burn && it %% 50 == 0) state <- adapt_steps(state)
    if (it > n_burn) draws[it - n_burn, ] <- unlist(state$values[monitor], use.names = FALSE)
  }
  accept <- vapply(names(state$tries), \(v) sum(state$accepted[[v]]) / sum(state$tries[[v]]), numeric(1))
  list(draws = draws, accept = accept, values = state$values, plan = plan)
}

# 平行亂數流的種子：由 R 的亂數決定，所以 set.seed() 照樣能重現
stream_seed <- function() floor(stats::runif(1) * 2^31)

elem_names <- function(v, n) if (n == 1) v else sprintf("%s[%d]", v, seq_len(n))

gibbs_state <- function(cm, plan, values) {
  mh <- Filter(\(b) b$update == "mh" || (b$update == "mvnormal" && isFALSE(b$conjugate)), plan)
  n <- vapply(mh, \(b) b$n_elem, numeric(1))
  for (b in Filter(\(b) b$update == "cml", plan)) {
    n[b$vars] <- lengths(b$free)
  }
  steps <- lapply(n, \(k) rep(0.5, k))
  zeros <- lapply(n, \(k) numeric(k))
  list(values = values, step = steps, accepted = zeros, tries = zeros,
    batch_accepted = zeros, batch_tries = zeros, am = list())
}

#' @rdname cond_gibbs
#' @param state A sampler state (internal).
#' @export
gibbs_sweep <- function(cm, plan, state) {
  for (b in plan) {
    if (b$update == "discrete") state$values <- discrete_draw(cm, b, state$values)
    if (b$update == "discrete_joint") state$values <- discrete_joint_draw(cm, b, state$values)
  }
  for (b in plan) {
    state$values <- switch(b$update,
      dirichlet = dirichlet_draw(cm, b, state$values),
      beta = beta_draw(cm, b, state$values),
      state$values)
  }
  for (b in plan) {
    if (b$update == "mh") state <- mh_step(cm, b, state)
    if (b$update == "mvnormal" && isFALSE(b$conjugate)) state <- mh_unit_step(cm, b, state)
    if (b$update == "cml") state <- cml_step(cm, b, state)
  }
  aug <- augment(cm, plan, state$values)
  for (b in plan) {
    if (b$update == "normal") state$values <- enforce_fixed(cm, normal_draw(cm, b, state$values, aug))
    if (b$update == "lasso") state <- lasso_draw(cm, b, state, aug)
    if (b$update == "mvnormal" && !isFALSE(b$conjugate)) state$values <- mvn_draw(cm, b, state$values, aug)
  }
  for (b in plan) {
    if (b$update %in% c("gamma", "invgamma")) state$values <- gamma_draw(cm, b, state$values)
    if (b$update %in% c("invwishart", "wishart")) state$values <- mat_draw(cm, b, state$values)
  }
  state
}

# ---- 精確度與變異數區塊（Gamma、逆 Gamma 共軛）-----------------------------------------------------

# 精確度區塊（gamma）的條件分配是 Gamma(shape, rate)。變異數區塊（invgamma）的條件分配是
# InvGamma(shape, rate)，也就是 1 / x ~ Gamma(shape, rate)。兩者的子宣告貢獻相同：
# 每列 shape 加 1/2，rate 加 r^2 / (2 sd^2)，sd 是區塊設成 1 時的值（r 是反應減平均）。
# weight：每列權重（ECM 是節點的事後權重）
child_gamma_part <- function(cm, b, child, values, weight = 1) {
  child <- child_at(cm, child, values)
  fam <- cm$families[[child$decl]]
  rows <- !is.na(child$elem)
  w <- rep_len(weight, length(rows))[rows]
  resp <- decl_target(cm, child$decl, values)[rows]
  if (fam$log_response) resp <- log(resp)
  r <- resp - eval_decl(cm, child$decl, fam$eta, values)[rows]
  c1 <- precision_coef(cm, b$var, child, values)
  e <- child$elem[rows]
  list(shape = sum_by(w / 2, e, b$n_elem), rate = sum_by(w * c1 * r^2 / 2, e, b$n_elem))
}

# 先驗的部分，依元素排好。gamma：DSL 的 gamma(alpha, beta) 在 IR 是 shape、scale = 1 / beta，
# 所以 rate = beta。invgamma：DSL 的 inv_gamma(alpha, beta) 在 IR 是 shape、rate = 1 / beta，
# 1 / x 的 Gamma rate 是 beta
prior_gamma_part <- function(cm, b, values) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  shape <- numeric(b$n_elem)
  rate <- numeric(b$n_elem)
  shape[e] <- a$shape
  rate[e] <- if (b$update == "gamma") 1 / a$scale else 1 / a$rate
  list(shape = shape, rate = rate)
}

gamma_conditional <- function(cm, b, values, with_prior = TRUE) {
  part <- if (with_prior) prior_gamma_part(cm, b, values) else list(shape = numeric(b$n_elem), rate = numeric(b$n_elem))
  for (child in b$children) {
    p <- child_gamma_part(cm, b, child, values)
    part$shape <- part$shape + p$shape
    part$rate <- part$rate + p$rate
  }
  part
}

gamma_draw <- function(cm, b, values) {
  part <- gamma_conditional(cm, b, values)
  g <- stats::rgamma(b$n_elem, shape = part$shape, rate = part$rate)
  values[[b$var]][] <- if (b$update == "gamma") g else 1 / g
  values
}

# 條件分配的對數密度（cond_check_conditionals() 用）
gamma_logq <- function(b, part, x) {
  if (b$update == "gamma") return(stats::dgamma(x, shape = part$shape, rate = part$rate, log = TRUE))
  stats::dgamma(1 / x, shape = part$shape, rate = part$rate, log = TRUE) - 2 * log(x)
}

# ---- 擴充變數 -----------------------------------------------------------------

# 需要擴充的宣告：常態區塊的 logit 或 probit 子宣告
augmented_decls <- function(plan) {
  kids <- unlist(lapply(plan, \(b) {
    if (!b$update %in% c("normal", "lasso", "mvnormal") || isFALSE(b$conjugate)) return(NULL)
    vapply(Filter(\(ch) ch$type %in% c("logit", "probit"), b$children), `[[`, integer(1), "decl")
  }))
  sort(unique(kids))
}

augment <- function(cm, plan, values) {
  decls <- augmented_decls(plan)
  out <- lapply(decls, \(k) {
    fam <- cm$families[[k]]
    eta <- eval_decl(cm, k, fam$eta, values)
    stream <- identical(getOption("jaba.cond.rng"), "stream")
    if (fam$type == "logit") {
      size <- rep_len(eval_decl(cm, k, fam$size, values), length(eta))
      if (stream) return(.draw_aug_stream(0L, dbl(size), eta, stream_seed(), stream_seed()))
      return(.draw_pg(size, eta))
    }
    y <- decl_target(cm, k, values)
    if (stream) return(.draw_aug_stream(1L, dbl(y), eta, stream_seed(), stream_seed()))
    .draw_probit_z(y, eta)
  })
  stats::setNames(out, as.character(decls))
}

# ---- 常態區塊 -----------------------------------------------------------------

# 一個 child 對區塊的精確度與線性項的貢獻（逐元素加總）。
# weight：每列的權重（Gibbs 是 1，ECM 是節點的事後權重）
child_normal_part <- function(cm, b, child, values, aug_k, weight = 1) {
  child <- child_at(cm, child, values)
  fam <- cm$families[[child$decl]]
  rows <- !is.na(child$elem)
  coef <- affine_coef(cm, b$var, child, values)
  w <- rep_len(weight, length(rows))[rows]
  if (fam$type == "logit") {
    y <- decl_target(cm, child$decl, values)[rows]
    size <- eval_decl(cm, child$decl, fam$size, values)[rows]
    kappa <- y - size / 2
    omega <- aug_k[rows]
    prec_row <- w * omega * coef$c1^2
    num_row <- w * coef$c1 * (kappa - omega * coef$c0)
  } else if (fam$type == "probit") {
    z <- aug_k[rows]
    prec_row <- w * coef$c1^2
    num_row <- w * coef$c1 * (z - coef$c0)
  } else {
    resp <- decl_target(cm, child$decl, values)[rows]
    if (fam$log_response) resp <- log(resp)
    s2 <- eval_decl(cm, child$decl, fam$scale, values)[rows]^2
    prec_row <- w * coef$c1^2 / s2
    num_row <- w * coef$c1 * (resp - coef$c0) / s2
  }
  e <- child$elem[rows]
  list(prec = sum_by(prec_row, e, b$n_elem), num = sum_by(num_row, e, b$n_elem))
}

sum_by <- function(x, group, n) {
  if (is.double(x) && length(x) == length(group) && !is.matrix(x)) return(.sum_by(x, as.integer(group), as.integer(n)))
  out <- numeric(n)
  s <- rowsum(x, group, reorder = FALSE)
  out[as.integer(rownames(s))] <- s[, 1]
  out
}

# 先驗 N(mean, sd) 的部分，依元素排好
prior_normal_part <- function(cm, b, values) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  prec <- numeric(b$n_elem)
  num <- numeric(b$n_elem)
  prec[e] <- 1 / a$sd^2
  num[e] <- a$mean / a$sd^2
  list(prec = prec, num = num)
}

# ---- 貝氏 lasso（Park & Casella, 2008）---------------------------------------------------
# Laplace(mu, s) = 常態 N(mu, tau2) 對 tau2 ~ Exp(rate = 1 / (2 s^2)) 的混合。給定 x，
# 1 / tau2 ~ 逆高斯(mean = 1 / (s |x - mu|), shape = 1 / s^2)。tau2 放在抽樣器狀態裡，不是模型變數
laplace_args <- function(cm, b, values) {
  k <- b$prior_decl
  a <- decl_args(cm, k, values)
  e <- cm$elem_of_row[[k]]
  mu <- numeric(b$n_elem)
  s <- numeric(b$n_elem)
  mu[e] <- a$mu
  s[e] <- 2 * a$sigma
  list(mu = mu, s = s)
}

lasso_draw <- function(cm, b, state, aug) {
  la <- laplace_args(cm, b, state$values)
  tau2 <- state$lasso_tau2[[b$var]]
  if (is.null(tau2)) tau2 <- 2 * la$s^2
  part <- normal_conditional(cm, b, state$values, aug, with_prior = FALSE)
  prec <- part$prec + 1 / tau2
  num <- part$num + la$mu / tau2
  state$values[[b$var]][] <- .draw_gauss(prec, num)
  state$values <- enforce_fixed(cm, state$values)
  d <- pmax(abs(state$values[[b$var]] - la$mu), 1e-12)
  state$lasso_tau2[[b$var]] <- 1 / .draw_invgauss(1 / (la$s * d), rep_len(1 / la$s^2, b$n_elem))
  state
}

# 區塊的條件常態：先驗加上每個子宣告的部分
normal_conditional <- function(cm, b, values, aug, with_prior = TRUE) {
  part <- if (with_prior) prior_normal_part(cm, b, values) else list(prec = numeric(b$n_elem), num = numeric(b$n_elem))
  for (child in b$children) {
    p <- child_normal_part(cm, b, child, values, aug[[as.character(child$decl)]])
    part$prec <- part$prec + p$prec
    part$num <- part$num + p$num
  }
  add_mvn_mean_parts(cm, b, values, part)
}

# multi_normal 子宣告把元素連在一起：精確度變成完整矩陣 part$Q
add_mvn_mean_parts <- function(cm, b, values, part, part_fun = NULL) {
  if (length(b$mvn_children) == 0) return(part)
  Q <- diag(part$prec, b$n_elem)
  num <- part$num
  for (child in b$mvn_children) {
    p <- if (is.null(part_fun)) mvn_mean_part(cm, b, child, values) else part_fun(child)
    Q <- Q + p$Q
    num <- num + p$num
  }
  list(prec = diag(Q), num = num, Q = Q)
}

normal_draw <- function(cm, b, values, aug) {
  part <- normal_conditional(cm, b, values, aug)
  if (!is.null(part$Q)) {
    R <- chol(part$Q)
    mean <- backsolve(R, forwardsolve(t(R), part$num))
    values[[b$var]][] <- mean + backsolve(R, stats::rnorm(b$n_elem))
    return(values)
  }
  k <- b$prior_decl
  if (cm$ir$decls[[k]]$truncated) {
    bounds <- decl_bounds(cm, k, values)
    e <- cm$elem_of_row[[k]]
    lower <- numeric(b$n_elem)
    upper <- numeric(b$n_elem)
    lower[e] <- bounds$lower
    upper[e] <- bounds$upper
    x <- .draw_tgauss(part$prec, part$num, lower, upper)
  } else {
    x <- .draw_gauss(part$prec, part$num)
  }
  values[[b$var]][] <- x
  values
}

# ---- MH 區塊 ------------------------------------------------------------------

# 區塊每個元素的對數條件密度（不含擴充變數）：先驗加上子宣告各列的對數密度
block_logtarget <- function(cm, b, values) {
  k <- b$prior_decl
  out <- order_penalty(cm, b, values[[b$var]])
  e <- cm$elem_of_row[[k]]
  out[e] <- out[e] + decl_loglik(cm, k, values)
  for (child in b$children) {
    child <- child_at(cm, child, values)
    rows <- !is.na(child$elem)
    ll <- decl_loglik(cm, child$decl, values)[rows]
    out <- out + sum_by(ll, child$elem[rows], b$n_elem)
  }
  out
}

# 支撐 (lower, upper) 和無界尺度之間的轉換
to_free <- function(x, s) {
  if (is.finite(s[1]) && is.finite(s[2])) return(stats::qlogis((x - s[1]) / (s[2] - s[1])))
  if (is.finite(s[1])) return(log(x - s[1]))
  if (is.finite(s[2])) return(log(s[2] - x))
  x
}

from_free <- function(u, s) {
  if (is.finite(s[1]) && is.finite(s[2])) return(s[1] + (s[2] - s[1]) * stats::plogis(u))
  if (is.finite(s[1])) return(s[1] + exp(u))
  if (is.finite(s[2])) return(s[2] - exp(u))
  u
}

# log |dx / du|
log_jacobian <- function(u, s) {
  if (is.finite(s[1]) && is.finite(s[2])) {
    return(log(s[2] - s[1]) + stats::plogis(u, log.p = TRUE) + stats::plogis(-u, log.p = TRUE))
  }
  if (is.finite(s[1]) || is.finite(s[2])) return(u)
  rep(0, length(u))
}

mh_step <- function(cm, b, state) {
  if (!is.null(b$unit)) return(mh_unit_step(cm, b, state))
  v <- b$var
  values <- state$values
  x <- values[[v]]
  u <- to_free(x, b$support)
  u_new <- u + state$step[[v]] * stats::rnorm(length(u)) * (b$free %||% 1)
  values_new <- values
  values_new[[v]][] <- from_free(u_new, b$support)
  log_ratio <- block_logtarget(cm, b, values_new) + log_jacobian(u_new, b$support) -
    block_logtarget(cm, b, values) - log_jacobian(u, b$support)
  accept <- log(stats::runif(length(u))) < log_ratio
  accept[is.na(accept)] <- FALSE
  values[[v]][accept] <- values_new[[v]][accept]
  state$values <- values
  state$accepted[[v]] <- state$accepted[[v]] + accept
  state$tries[[v]] <- state$tries[[v]] + 1
  state$batch_accepted[[v]] <- state$batch_accepted[[v]] + accept
  state$batch_tries[[v]] <- state$batch_tries[[v]] + 1
  state
}

# 每 50 次掃描調一次步長：接受率高於 0.44 就放大，低於就縮小
adapt_steps <- function(state) {
  for (v in names(state$step)) {
    rate <- state$batch_accepted[[v]] / pmax(state$batch_tries[[v]], 1)
    state$step[[v]] <- state$step[[v]] * exp(rate - 0.44)
    state$batch_accepted[[v]][] <- 0
    state$batch_tries[[v]][] <- 0
  }
  state
}


# 單位區塊的 MH：每次只提議每個單位的第 h 個元素，依單位的目標比接受。
# 單位的目標只看自己的元素，所以拒絕的單位沿用舊目標、接受的單位換成新目標，
# 下一個位置不必重算目前的目標。燒入期中段以後改成整個單位一起提議（mh_unit_joint()）
mh_unit_step <- function(cm, b, state) {
  v <- b$var
  if (!is.null(state$am[[v]]$groups)) return(mh_unit_joint(cm, b, state))
  cur <- NULL
  for (h in seq_len(max(b$pos))) {
    sel <- b$pos == h & (b$free %||% TRUE)
    if (!any(sel)) next
    values <- state$values
    u <- to_free(values[[v]], b$support)
    u_new <- u
    u_new[sel] <- u[sel] + state$step[[v]][sel] * stats::rnorm(sum(sel))
    values_new <- values
    values_new[[v]][] <- from_free(u_new, b$support)
    jac <- sum_by(log_jacobian(u_new[sel], b$support) - log_jacobian(u[sel], b$support), b$unit[sel], b$n_unit)
    if (is.null(cur)) cur <- unit_logtarget(cm, b, values)
    new_t <- unit_logtarget(cm, b, values_new)
    log_ratio <- new_t - cur + jac
    accept_unit <- log(stats::runif(b$n_unit)) < log_ratio
    accept_unit[is.na(accept_unit)] <- FALSE
    cur[accept_unit] <- new_t[accept_unit]
    accept <- sel & accept_unit[b$unit]
    values[[v]][accept] <- values_new[[v]][accept]
    state$values <- values
    state$accepted[[v]] <- state$accepted[[v]] + accept
    state$tries[[v]] <- state$tries[[v]] + sel
    state$batch_accepted[[v]] <- state$batch_accepted[[v]] + accept
    state$batch_tries[[v]] <- state$batch_tries[[v]] + sel
  }
  am_collect(b, state)
}

# ---- 適應式 Metropolis（Haario et al., 2001）-----------------------------------------------
# 燒入期第二個四分之一記錄無界尺度上的值；到燒入期一半時估每個單位的共變異數。
# 單位依元素個數 d 分組，提議 z = scale * L e 對整組向量化（L 是共變異數的 Cholesky）

am_collect <- function(b, state) {
  n_burn <- state$n_burn %||% 0
  it <- state$it %||% 0
  if (max(b$pos) < 2 || n_burn < 200 || it > n_burn %/% 2) return(state)
  v <- b$var
  if (it > n_burn %/% 4) {
    u <- as.vector(to_free(state$values[[v]], b$support))
    state$am[[v]]$samples <- rbind(state$am[[v]]$samples, u, deparse.level = 0)
  }
  if (it == n_burn %/% 2) state$am[[v]] <- am_setup(b, state$am[[v]]$samples)
  state
}

am_setup <- function(b, X) {
  free <- b$free %||% rep(TRUE, b$n_elem)
  Xc <- sweep(X, 2, colMeans(X))
  n_s <- nrow(X)
  # 每個單位的自由元素，依位置排
  idx <- split(which(free), b$unit[free])
  idx <- lapply(idx, \(i) i[order(b$pos[i])])
  units <- as.integer(names(idx))
  d <- lengths(idx)
  groups <- lapply(sort(unique(d)), \(dd) {
    sel <- which(d == dd)
    I <- matrix(unlist(idx[sel]), ncol = dd, byrow = TRUE)
    L <- array(0, c(length(sel), dd, dd))
    for (j in seq_along(sel)) {
      C <- crossprod(Xc[, I[j, ], drop = FALSE]) / (n_s - 1)
      C <- C + diag(pmax(diag(C), 1e-8) * 1e-3 + 1e-10, dd)
      R <- tryCatch(chol(C), error = function(e) diag(sqrt(diag(C)), dd))
      L[j, , ] <- t(R)
    }
    list(units = units[sel], idx = I, L = L, d = dd, scale = rep(2.38 / sqrt(dd), length(sel)),
      acc = numeric(length(sel)), tries = 0)
  })
  list(groups = groups)
}

mh_unit_joint <- function(cm, b, state) {
  v <- b$var
  am <- state$am[[v]]
  values <- state$values
  u <- to_free(values[[v]], b$support)
  u_new <- u
  sel <- logical(length(u))
  for (g in am$groups) {
    e <- matrix(stats::rnorm(length(g$units) * g$d), ncol = g$d)
    for (r in seq_len(g$d)) {
      z <- numeric(length(g$units))
      for (cc in seq_len(r)) z <- z + g$L[, r, cc] * e[, cc]
      u_new[g$idx[, r]] <- u[g$idx[, r]] + g$scale * z
      sel[g$idx[, r]] <- TRUE
    }
  }
  values_new <- values
  values_new[[v]][] <- from_free(u_new, b$support)
  jac <- sum_by(log_jacobian(u_new[sel], b$support) - log_jacobian(u[sel], b$support), b$unit[sel], b$n_unit)
  log_ratio <- unit_logtarget(cm, b, values_new) - unit_logtarget(cm, b, values) + jac
  accept_unit <- log(stats::runif(b$n_unit)) < log_ratio
  accept_unit[is.na(accept_unit)] <- FALSE
  accept <- sel & accept_unit[b$unit]
  values[[v]][accept] <- values_new[[v]][accept]
  state$values <- values
  state$accepted[[v]] <- state$accepted[[v]] + accept
  state$tries[[v]] <- state$tries[[v]] + sel
  # 燒入期剩下的部分：每 50 次掃描依各單位的接受率調 scale（目標 0.234），燒入期後固定
  adapting <- (state$it %||% Inf) <= (state$n_burn %||% 0)
  for (k in seq_along(am$groups)) {
    g <- am$groups[[k]]
    if (!adapting) break
    g$acc <- g$acc + accept_unit[g$units]
    g$tries <- g$tries + 1
    if (g$tries >= 50) {
      g$scale <- g$scale * exp(g$acc / g$tries - 0.234)
      g$acc[] <- 0
      g$tries <- 0
    }
    am$groups[[k]] <- g
  }
  state$am[[v]] <- am
  state
}
