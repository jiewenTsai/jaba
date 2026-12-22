# 格點上的 Gibbs：能力用和 ECM 相同的數值積分消去，後驗相同的人合併 --------------------------
#
# ECM 的邊際目標是 sum_c f_c log sum_q A_cq(參數)，c 是類（後驗相同的人，f_c 人），q 是節點，
# A_cq 是節點的先驗權重乘上這一類在節點上的概似。這裡抽的是「參數的先驗乘上 exp(邊際目標)」這個後驗，
# 也就是 cond_ecm(prior = "map") 求眾數的那個分配。資料擴充：
#   1. n_c ~ Multinomial(f_c, A_c / sum_q A_cq)：每一類有幾個人落在每個節點
#   2. 每個參數區塊做 MH，目標是 sum_c sum_q n_cq log A_cq 加先驗。這就是 ECM 的期望完整資料對數概似，
#      只是把事後權重換成抽出來的人數，所以直接用 ECM 的 expected_*_target()
# 格點在一開始的 ECM 解上定好（適應式格點也在那裡定），抽樣時不再移動。

grid_updates <- c("mh", "normal", "lasso", "gamma", "invgamma", "beta")

gibbs_grid <- function(cm, plan, n_iter, n_burn, monitor = NULL, n_mh = 2) {
  if (!is.null(cm$cml)) stop("jaba.cond: collapse = TRUE is not for conditional likelihood models (they do not depend on the number of persons)", call. = FALSE)
  start <- ecm_fit(cm, plan, "map", NULL, 1000, 1e-6, NULL, TRUE, NULL, 6, NULL, FALSE, 1, TRUE)
  ccm <- start$collapse$cm %||% start$cm
  cplan <- start$collapse$plan %||% start$plan
  setup <- start$collapse$setup %||% start$setup
  blocks <- cplan[setup$params]
  bad <- Filter(\(b) !b$update %in% grid_updates || length(b$mvn_children) > 0, blocks)
  if (is.null(setup$latent) || isTRUE(setup$discrete) || NCOL(setup$nodes) != 1 || !is.null(setup$bifactor) || length(bad) > 0) {
    stop("jaba.cond: collapse = TRUE needs one quadrature() variable and parameter blocks with independent elements",
      if (length(bad) > 0) sprintf(" (`%s` is a %s block)", bad[[1]]$var, bad[[1]]$update), call. = FALSE)
  }
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- start$values
  values <- start$values
  monitor <- monitor %||% setup$params
  if (!all(monitor %in% setup$params)) {
    stop("jaba.cond: with collapse = TRUE only the parameters can be monitored; the quadrature variable is summarized in `eap` and `psd`", call. = FALSE)
  }
  target <- function(b, values, counts) {
    if (!is.null(b$unit)) expected_unit_target(ccm, setup, b, values, counts) else expected_block_target(ccm, setup, b, values, counts)
  }
  n <- vapply(blocks, \(b) b$n_elem, numeric(1))
  state <- list(step = lapply(n, \(k) rep(0.1, k)), accepted = lapply(n, numeric), tries = lapply(n, numeric),
    batch_accepted = lapply(n, numeric), batch_tries = lapply(n, numeric))
  col_names <- unlist(lapply(monitor, \(v) elem_names(v, length(values[[v]]))))
  draws <- matrix(NA_real_, n_iter, length(col_names), dimnames = list(NULL, col_names))
  eta <- node_values(setup, setup$n_units %||% length(values[[setup$latent]]))[, , 1]
  m1 <- m2 <- 0
  stale <- NULL
  for (it in seq_len(n_burn + n_iter)) {
    o <- ecm_objective(ccm, setup, values)
    if (is.null(stale)) stale <- grid_stale(setup, o$weights)
    size <- setup$freq %||% rep(1, nrow(o$weights))
    counts <- draw_counts(o$weights / size, size)
    for (r in seq_len(n_mh)) {
      for (b in blocks) {
        s <- grid_mh(ccm, b, values, state, \(v) target(b, v, counts))
        values <- s$values
        state <- s$state
      }
    }
    if (it <= n_burn && it %% 25 == 0) state <- adapt_steps(state)
    if (it > n_burn) {
      draws[it - n_burn, ] <- unlist(values[monitor], use.names = FALSE)
      p <- o$weights / size
      mean_i <- rowSums(p * eta)
      m1 <- m1 + mean_i
      m2 <- m2 + rowSums(p * eta^2)
    }
  }
  if (stale(ecm_objective(ccm, setup, values))) {
    warning("jaba.cond: the posterior of the quadrature variable has moved away from the grid set at the start; the draws may be inaccurate", call. = FALSE)
  }
  accept <- vapply(names(state$tries), \(v) sum(state$accepted[[v]]) / sum(state$tries[[v]]), numeric(1))
  eap <- m1 / max(n_iter, 1)
  psd <- sqrt(pmax(m2 / max(n_iter, 1) - eap^2, 0))
  pattern <- setup$pattern %||% seq_along(eap)
  list(draws = draws, accept = accept, values = values, plan = plan, eap = eap[pattern], psd = psd[pattern],
    n_patterns = if (!is.null(start$collapse)) setup$n_units, n_nodes = ncol(o$weights), start = start)
}

# 每列一個多項分配：size 個人依機率 P 的列分到各欄。逐欄用二項分配，對所有列一次抽
draw_counts <- function(P, size) {
  out <- matrix(0, nrow(P), ncol(P))
  left <- size
  rest <- rep(1, nrow(P))
  for (q in seq_len(ncol(P))) {
    p <- pmin(pmax(P[, q] / rest, 0), 1)
    p[rest <= 0] <- 1
    out[, q] <- if (q == ncol(P)) left else stats::rbinom(nrow(P), left, p)
    left <- left - out[, q]
    rest <- rest - P[, q]
  }
  out
}

# 一個區塊的隨機漫步 MH。元素（或單位）的目標彼此獨立，所以一次提議全部、各自接受。
# 單位區塊（一題的幾個步驟）一次只動每個單位的一個位置
grid_mh <- function(cm, b, values, state, f) {
  v <- b$var
  free <- rep_len(b$free %||% TRUE, b$n_elem)
  unit <- b$unit %||% seq_len(b$n_elem)
  pos <- b$pos %||% rep(1L, b$n_elem)
  cur <- f(values)
  for (h in seq_len(max(pos))) {
    sel <- pos == h & free
    if (!any(sel)) next
    u <- to_free(values[[v]], b$support)
    u_new <- u
    u_new[sel] <- u[sel] + state$step[[v]][sel] * stats::rnorm(sum(sel))
    new <- values
    new[[v]][] <- from_free(u_new, b$support)
    new_t <- f(new)
    jac <- numeric(length(cur))
    jac[unit[sel]] <- log_jacobian(u_new[sel], b$support) - log_jacobian(u[sel], b$support)
    ok <- log(stats::runif(length(cur))) < new_t - cur + jac
    ok[is.na(ok)] <- FALSE
    cur[ok] <- new_t[ok]
    take <- sel & ok[unit]
    values[[v]][take] <- new[[v]][take]
    state$accepted[[v]] <- state$accepted[[v]] + take
    state$tries[[v]] <- state$tries[[v]] + sel
    state$batch_accepted[[v]] <- state$batch_accepted[[v]] + take
    state$batch_tries[[v]] <- state$batch_tries[[v]] + sel
  }
  list(values = values, state = state)
}
