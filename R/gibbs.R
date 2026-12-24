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
#' MH steps work on an unconstrained scale (log or logit of the prior
#' support), with the Jacobian; see `mh` for the proposals. During burn-in the
#' random walk step of each element is tuned toward an acceptance rate of 0.44.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param n_iter Number of kept sweeps.
#' @param n_burn Number of burn-in sweeps.
#' @param init Starting values (a named list like `cm$values`).
#' @param monitor Variables to store.
#' @param rng `"stream"` (default) draws the augmentation variables
#'   (Polya-Gamma, probit) on several threads (see [cond_threads()]): the rows
#'   are split into batches of 4096, each with its own xoshiro256++ stream
#'   seeded from R's generator. `"r"` uses R's generator, one row after
#'   another, on one thread. Both are reproducible with `set.seed()`, and
#'   `"stream"` gives the same draws whatever the number of threads.
#' @param mh `"newton"` proposes all elements of a unit together (an item's
#'   slope and cutpoints, a person's value), also across blocks that share the
#'   same units, from `N(u + P^-1 g(u), P^-1)` on the unconstrained scale,
#'   where `g` is a finite-difference gradient of the unit's log conditional
#'   and `P` its negative Hessian, learned during burn-in and fixed after it.
#'   Every fifth sweep uses the random walk instead, so a unit whose
#'   conditional is far from normal cannot get stuck. `"rw"` uses the random
#'   walk, one element at a time, in every sweep. Burn-in shorter than 200
#'   sweeps always means `"rw"`.
#' @param moves Add group moves (Liu & Sabatti, 2000) at the end of each sweep: a
#'   shift or a rescaling of a whole vector such as `theta`, with the
#'   change of the other parameters that leaves the likelihood unchanged
#'   (`theta + d` with `cutpoints + a * d`; `theta * k` with `a / k`;
#'   `speed + d * theta` with `rho - d`). The sampler finds these by a
#'   numerical check of the likelihood, and draws the size of the move from
#'   its exact normal conditional or by slice sampling, so only the priors are
#'   evaluated.
#'   For a multiple-group prior `theta[i] ~ normal(mu[g[i]], s[g[i]])` the shift
#'   also carries the free elements of `mu`. Groups that share little
#'   information with the others can drift together with the items mostly they
#'   answered; the directions in which this is slowest (up to three) are found
#'   during burn-in and get a random walk step of their own.
#' @section Graphs and rules:
#' `cm` can also be a graph from [jaba.code::cond_messages()] (with your changes to
#' messages and nodes) or rules from [jaba.code::cond_rules()] that draw. The sampler is
#' then the program [jaba.code::cond_code()] writes, run in plain R: with the same seed
#' the draws of an unchanged graph are those of `cond_gibbs(cm, rng = "r",
#' mh = "rw", moves = FALSE)`. Only `n_iter`, `n_burn` and `init` are used.
#' The result also has `code` and `rules`. An unchanged graph with the
#' built-in `"gibbs"` rules is what this function does already: it is run as
#' `cond_gibbs(cm, ...)`, with all settings. Rules with a summed-out node
#' (`"marginal"`) are always run as the written program.
#' @param collapse `TRUE` samples the parameters from their marginal posterior:
#'   the `quadrature()` variable is summed out on the grid that [cond_ecm()]
#'   uses, and persons with the same posterior are merged (see `collapse` in
#'   [cond_ecm()]). This is the posterior whose mode `cond_ecm(prior = "map")`
#'   finds. The fit starts with that ECM fit and takes the curvature at the
#'   mode. Each iteration then makes one of three moves, picked at random:
#'   a proposal of all parameters at once from the normal approximation mixed
#'   with a heavy-tailed copy of it (a t distribution with 4 degrees of
#'   freedom, one proposal in five; Metropolis-Hastings), a random-walk step
#'   with the same covariance, or a data augmentation sweep. The sweep draws
#'   a node of the grid for every person from its conditional distribution
#'   and updates the parameters once from the conditional distributions that
#'   `cond_gibbs()` uses without `collapse`; the nodes are drawn again at every
#'   sweep, so the draws are still from the marginal posterior. It is what
#'   moves the chain in the tails when the posterior is far from normal (a
#'   difficulty whose slope is near zero, few persons). The first two moves
#'   cost one evaluation of the marginal likelihood, which depends on the
#'   number of classes, not of persons; a sweep depends on the number of
#'   persons, so it is used less when many persons are merged (at most one
#'   move in four). During the burn-in the step sizes are tuned and, when
#'   its first half has enough distinct draws (five per free parameter), the
#'   proposal is centred and scaled again from them (`adapted` in the result
#'   says whether it was); nothing is tuned after the burn-in. `init` gives
#'   the starting values of the ECM fit (a list with some or all of the
#'   variables; elements fixed with `fix()` keep their values). When that
#'   fit stops at a point that is not a mode (a saddle point, as for slopes
#'   that start at 0 in a model that is the same with all signs changed),
#'   the sampler restarts it from a point further up, and warns if that does
#'   not help. Such a model has mirror modes: the sampler starts in the one
#'   towards larger parameter values, and with little data the chain can
#'   move to the other one, so that the summaries (and `eap`) mix both
#'   signs. Fix a sign in the model (a bound or `fix()`) to avoid that. A
#'   parameter that the ECM fit puts on its bound is sampled like the others.
#'   `rng`, `mh` and `moves` are not used; `monitor` can
#'   only name parameters. The result also has `eap` and `psd` of the
#'   quadrature variable for every person (averaged over the draws), `moves`
#'   (the share of each move, the slice move below included), `accept` and
#'   `accept_rw` (the acceptance rates of the first two), `accept_da` (of the Metropolis steps inside the
#'   sweep, if any; all three after the burn-in), `n_patterns`, `n_free`, `seconds` and `start` (the ECM
#'   fit), and `proposal` (see `n_weights`). [cond_check_grid()] checks the
#'   grid. When the prior of the quadrature variable has parameters (its
#'   standard deviation or covariance matrix is estimated, or several
#'   variables are integrated together), every person has their own grid
#'   around the mode of their own posterior; it is placed again for every
#'   set of parameter values, so the marginal likelihood stays accurate
#'   away from the ECM fit. Placing the grids costs one pass over the
#'   persons at every evaluation, so for these models an iteration is much
#'   slower than without `collapse` (10 to 30 times for 100 to 300 persons
#'   who do not merge) and the gain is only in how far apart the draws are.
#'   The sweep is left out for these models, and for two quadrature
#'   variables reduced as a bifactor model. In its place, one move in ten
#'   is a slice sampling step (Neal, 2003) along one bounded parameter
#'   (a standard deviation, a variance, an element of a covariance matrix),
#'   which reaches the tail near the bound. When the ECM fit that starts
#'   the sampler is not near a mode, it is run once more from perturbed
#'   starting values (those of `init`, if given; this uses R's random
#'   numbers, so `set.seed()` still fixes the result). The sampler stops
#'   with an error when a parameter is then still on its bound with no
#'   mode nearby, as happens with a hierarchical prior on a block of
#'   parameters (`b ~ normal(0, sg)`) when its scale goes to 0. Other
#'   values in `init` help only when the posterior has a mode away from
#'   the bound; `collapse = FALSE` samples such models in any case.
#' @param n_nodes With `collapse = TRUE`: the number of nodes per dimension,
#'   as in [cond_ecm()].
#' @param n_weights With `collapse = TRUE`: after sampling, this many points
#'   are drawn from the proposal (the normal approximation mixed with its
#'   heavy-tailed copy, as centred and scaled in the burn-in) and weighted by
#'   the posterior. `proposal$ess` is their effective share (near 1 when the
#'   posterior is close to that normal), `proposal$log_evidence` the log
#'   marginal likelihood of the model on this grid, and `proposal$mcse` its
#'   relative Monte Carlo error. The heavy-tailed part keeps the weights
#'   bounded, and so the variance of these finite, as long as the tails of
#'   the posterior (on the unbounded scale) are lighter than those of a t
#'   distribution with 4 degrees of freedom. The default is 50 points per
#'   free parameter, and at least 200: with fewer points and many parameters
#'   `mcse` itself is too small. `0` skips this.
#' @param chains Number of chains. They are run one after another with R's
#'   random numbers, so `set.seed()` fixes all of them. With more than one,
#'   `draws` holds the chains one after another, `chain` says which chain a
#'   row comes from, and the R-hat of `summary()` compares the chains. All
#'   chains start from `init` unless `init` is an unnamed list with one set of
#'   starting values per chain; chains that start apart are what makes R-hat
#'   able to show more than one mode.
#' @return A `jaba_cond_gibbs` object: a list with `draws` (a matrix, one
#'   column per element), `accept` (MH acceptance rates by block), `values`
#'   (the last state) and `plan`. `summary()` gives posterior means, standard
#'   deviations, quantiles, effective sample sizes and split R-hat; see
#'   [jaba-methods]. With `chains` above 1 also `chain` and `n_chains`;
#'   `values`, `accept` and the other fields are those of the first chain,
#'   except `eap` and `psd` (`collapse = TRUE`), which pool the chains.
#' @examples
#' # A Rasch model with an estimated SD of theta: 100 persons, 5 items
#' set.seed(1)
#' d <- list(person = rep(1:100, 5), item = rep(1:5, each = 100), N = 100, J = 5)
#' d$y <- rbinom(500, 1, plogis(rnorm(100)[d$person] - seq(-1, 1, length.out = 5)[d$item]))
#' m <- jaba.ir::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   sigma ~ half_normal(2)
#'   theta ~ normal(0, sigma, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(m, d)
#' # set.seed() before it makes the draws reproducible
#' draws <- cond_gibbs(cm, n_iter = 1000, n_burn = 500, monitor = c("b", "sigma"))
#' summary(draws)
#' @export
cond_gibbs <- function(cm, plan = cond_plan(cm), n_iter = 2000, n_burn = 1000,
                       init = cm$values, monitor = setdiff(cm$est_vars, cm$cml$excluded), rng = c("stream", "r"),
                       mh = c("newton", "rw"), moves = TRUE, collapse = FALSE, n_nodes = NULL, n_weights = NULL,
                       chains = 1) {
  if (!is.numeric(chains) || length(chains) != 1L || !is.finite(chains) || chains < 1 || chains != round(chains)) {
    stop("jaba: `chains` must be one whole number, 1 or more", call. = FALSE)
  }
  # init 是每條鏈一組起始值：沒有名稱的 list，每個元素是具名 list
  per_chain <- !missing(init) && is.list(init) && is.null(names(init)) && length(init) > 0L &&
    all(vapply(init, is.list, logical(1)))
  if (per_chain && length(init) != chains) {
    stop(sprintf("jaba: `init` holds %d sets of starting values but `chains` is %d", length(init), chains), call. = FALSE)
  }
  if (chains > 1L || per_chain) {
    args <- list(cm = cm, n_iter = n_iter, n_burn = n_burn, moves = moves, collapse = collapse, n_nodes = n_nodes,
      n_weights = n_weights, chains = 1L)
    if (!missing(plan)) args$plan <- plan
    if (!missing(monitor)) args$monitor <- monitor
    if (!missing(rng)) args$rng <- rng
    if (!missing(mh)) args$mh <- mh
    shared_init <- if (!missing(init) && !per_chain) list(init)
    fits <- lapply(seq_len(chains), \(k) {
      a_k <- args
      if (per_chain) a_k$init <- init[[k]] else if (!is.null(shared_init)) a_k$init <- shared_init[[1]]
      do.call(cond_gibbs, a_k)
    })
    return(gibbs_combine(fits))
  }
  if (inherits(cm, c("jaba_cond_messages", "jaba_cond_rules"))) {
    if (!requireNamespace("jaba.code", quietly = TRUE)) {
      stop("jaba: install 'jaba.code' to run message graphs or rules", call. = FALSE)
    }
    # 沒改過的圖配內建的 "gibbs" 規則：就是套件引擎做的事，交給引擎（所有設定都適用）
    g <- jaba.code::code_graph_engine(cm, "gibbs")
    if (is.null(g)) return(jaba.code::code_graph_fit(cm, "gibbs", n_iter = n_iter, n_burn = n_burn, init = if (missing(init)) list() else init))
    if (missing(plan)) plan <- g$plan
    cm <- g$cm
  }
  if (isTRUE(collapse)) {
    return(gibbs_grid(cm, plan, n_iter, n_burn, if (missing(monitor)) NULL else monitor, n_nodes, n_weights = n_weights,
      init = if (missing(init)) NULL else init))
  }
  gibbs_run(cm, plan, n_iter, n_burn, init, monitor, match.arg(rng), match.arg(mh), moves)
}

# 幾條鏈合成一個結果：draws 一條接一條，chain 記每列是哪一條。其餘欄位用第一條的，
# 只有逐人的 eap 與 psd 把各鏈合起來（psd 是鏈內變異的平均加上鏈間 eap 的變異）
gibbs_combine <- function(fits) {
  out <- fits[[1]]
  n <- vapply(fits, \(f) nrow(f$draws), integer(1))
  out$draws <- do.call(rbind, lapply(fits, \(f) f$draws))
  out$chain <- rep(seq_along(fits), n)
  out$n_chains <- length(fits)
  if (length(fits) > 1L && is.numeric(out$eap) && is.numeric(out$psd) && all(n == n[1])) {
    eap <- vapply(fits, \(f) as.vector(f$eap), numeric(length(out$eap)))
    psd <- vapply(fits, \(f) as.vector(f$psd), numeric(length(out$psd)))
    eap <- matrix(eap, ncol = length(fits))
    psd <- matrix(psd, ncol = length(fits))
    centre <- rowMeans(eap)
    pooled <- sqrt(rowMeans(psd^2) + rowMeans((eap - centre)^2))
    out$eap[] <- centre
    out$psd[] <- pooled
  }
  out
}

# cond_gibbs() 與 cond_fit() 共用的迴圈。custom：使用者的步驟（R/fit.R），callbacks：回呼。
# 兩者都沒有時不建 ctx，和原本的迴圈完全相同
gibbs_run <- function(cm, plan, n_iter, n_burn, init, monitor, rng, mh, moves, custom = list(), callbacks = list()) {
  old <- options(jaba.rng = rng)
  on.exit(options(old), add = TRUE)
  init <- if (is.null(init)) enforce_fixed(cm, cm$values) else if (identical(init, cm$values)) enforce_fixed(cm, init) else grid_init(cm, init)
  own <- own_blocks(plan, custom)
  state <- gibbs_state(cm, own, init)
  state$steps <- gibbs_steps(cm, plan, custom)
  col_names <- unlist(lapply(monitor, \(v) elem_names(v, length(init[[v]]))))
  draws <- matrix(NA_real_, n_iter, length(col_names), dimnames = list(NULL, col_names))
  if (moves) state <- add_moves(cm, plan, state)
  if (mh == "newton" && n_burn >= 200) state$groups <- mh_groups(cm, own)
  ctx <- NULL
  if (length(custom) > 0 || length(callbacks) > 0) {
    ctx <- new_ctx(cm, plan, "gibbs", callbacks)
    ctx$n_iter <- n_iter
    ctx$n_burn <- n_burn
    state$ctx <- ctx
  }
  state <- ctx_call(state, "on_fit_begin")
  kept <- 0L
  for (it in seq_len(n_burn + n_iter)) {
    state$it <- it
    if (!is.null(ctx)) {
      ctx$iter <- it
      ctx$burn <- it <= n_burn
    }
    state <- ctx_call(state, "on_iter_begin")
    state <- gibbs_sweep(cm, plan, state)
    if (it <= n_burn) state <- link_learn(cm, newton_learn(cm, state, it, n_burn), it, n_burn)
    if (it <= n_burn && it %% 50 == 0) state <- adapt_steps(state)
    state <- ctx_call(state, "on_iter_end")
    if (it > n_burn) {
      kept <- it - n_burn
      if (length(col_names) > 0) draws[kept, ] <- unlist(state$values[monitor], use.names = FALSE)
    }
    if (isTRUE(ctx$stop)) break
  }
  accept <- vapply(names(state$tries), \(v) {
    tr <- sum(state$tries[[v]])
    if (tr > 0) sum(state$accepted[[v]]) / tr else NA_real_
  }, numeric(1))
  out <- structure(list(draws = draws[seq_len(kept), , drop = FALSE], accept = accept, values = state$values, plan = plan),
    class = "jaba_cond_gibbs")
  if (!is.null(ctx)) {
    ctx$fit <- out
    state <- ctx_call(state, "on_fit_end")
    out$records <- ctx_records(ctx)
  }
  out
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
    batch_accepted = zeros, batch_tries = zeros)
}

#' @rdname cond_gibbs
#' @param state A sampler state (internal).
#' @export
gibbs_sweep <- function(cm, plan, state) {
  steps <- state$steps %||% gibbs_steps(cm, plan)
  for (s in steps) {
    if (is.null(state$ctx)) {
      state <- s$run(state)
      next
    }
    state$ctx$step <- s$name
    state <- ctx_call(state, "on_step_begin")
    state <- ctx_call(s$run(state), "on_step_end")
  }
  # 擴充變數與「這次掃描已經更新過的區塊」只在一次掃描內有效
  state$aug <- NULL
  state$done <- NULL
  state
}

# 一次掃描的步驟，照執行順序排好。每個步驟是 list(name, update, vars, run)，run(state) 回傳新的狀態。
# 順序（和 cond_gibbs() 的說明相同）：離散 → Dirichlet 與 Beta → MH（先整組的 Newton 提議，再逐區塊）
# → 使用者的步驟 → 擴充變數 → 常態類 → 精確度、變異數與共變數矩陣 → 連動群組 → 群移動。
# custom：使用者的步驟（R/fit.R 的 set_step()、add_step()）。它們取代的區塊不再有內建步驟，
# 而且排在擴充變數之前：使用者的步驟不讀擴充變數，所以和 MH 區塊一樣要先做，掃描才保持不變分配
gibbs_steps <- function(cm, plan, custom = list()) {
  own <- own_blocks(plan, custom)
  steps <- list()
  add <- function(name, update, run, vars = name) {
    steps[[length(steps) + 1]] <<- list(name = name, update = update, vars = vars, run = run)
  }
  on_values <- function(draw, b) {
    force(b)
    \(state) {
      state$values <- draw(cm, b, state$values)
      state
    }
  }
  for (b in own) {
    if (b$update == "discrete") add(b$var, b$update, on_values(discrete_draw, b))
    if (b$update == "discrete_joint") add(b$var, b$update, on_values(discrete_joint_draw, b))
  }
  for (b in own) {
    if (b$update == "dirichlet") add(b$var, b$update, on_values(dirichlet_draw, b))
    if (b$update == "beta") add(b$var, b$update, on_values(beta_draw, b))
  }
  is_unit_mh <- \(b) b$update == "mvnormal" && isFALSE(b$conjugate)
  mh <- Filter(\(b) b$update == "mh" || is_unit_mh(b), own)
  if (length(mh) > 0) {
    # 每 5 次掃描有一次改用隨機漫步（固定的排程，不看狀態，所以不影響不變分配）
    add("(joint proposals)", "newton", vars = names(mh), run = function(state) {
      newton <- if ((state$it %||% 1) %% 5 == 0) list() else Filter(\(g) !is.null(g$L), state$groups)
      for (g in newton) state <- newton_step(cm, g, state)
      state$done <- unlist(lapply(newton, `[[`, "vars"))
      state
    })
  }
  for (b in own) {
    local({
      b <- b
      skip <- \(state, draw) if (b$var %in% state$done) state else draw(cm, b, state)
      if (b$update == "mh") add(b$var, "mh", \(state) skip(state, mh_step))
      if (is_unit_mh(b)) add(b$var, "mh", \(state) skip(state, mh_unit_step))
      if (b$update == "cml") add(b$var, "cml", \(state) cml_step(cm, b, state), vars = b$vars)
    })
  }
  for (s in custom) steps[[length(steps) + 1]] <- custom_gibbs_step(cm, plan, s)
  if (length(augmented_decls(own)) > 0) {
    targets <- vapply(cm$ir$decls[augmented_decls(own)], `[[`, character(1), "target")
    add("(augment)", "augment", vars = unique(targets), run = function(state) {
      state$aug <- augment(cm, own, state$values)
      state
    })
  }
  for (b in own) {
    local({
      b <- b
      if (b$update == "normal") {
        add(b$var, "normal", function(state) {
          state$values <- enforce_fixed(cm, normal_draw(cm, b, state$values, state$aug))
          state
        })
      }
      if (b$update == "lasso") add(b$var, "lasso", \(state) lasso_draw(cm, b, state, state$aug))
      if (b$update == "mvnormal" && !isFALSE(b$conjugate)) {
        add(b$var, "mvnormal", function(state) {
          state$values <- mvn_draw(cm, b, state$values, state$aug)
          state
        })
      }
    })
  }
  for (b in own) {
    if (b$update %in% c("gamma", "invgamma")) add(b$var, b$update, on_values(gamma_draw, b))
    if (b$update %in% c("invwishart", "wishart")) add(b$var, b$update, on_values(mat_draw, b))
  }
  add("(linked groups)", "link", vars = character(), run = function(state) {
    if (length(state$link$dirs) == 0) return(state)
    s <- link_step(cm, plan, state$link, state$values)
    state$values <- s$values
    state$link <- s$link
    state
  })
  add("(group moves)", "moves", vars = character(), run = function(state) {
    for (m in state$moves) state$values <- move_draw(cm, plan, m, state$values)
    state
  })
  steps
}

# 使用者沒有取代的區塊
own_blocks <- function(plan, custom = list()) {
  plan[setdiff(names(plan), unlist(lapply(custom, `[[`, "replaces")))]
}

# ---- 精確度與變異數區塊（Gamma、逆 Gamma 共軛）-----------------------------------------------------

# 精確度區塊（gamma）的條件分配是 Gamma(shape, rate)。變異數區塊（invgamma）的條件分配是
# InvGamma(shape, rate)，也就是 1 / x ~ Gamma(shape, rate)。兩者的子宣告貢獻相同：
# 每列 shape 加 1/2，rate 加 r^2 / (2 sd^2)，sd 是區塊設成 1 時的值（r 是反應減平均）。
# weight：每列權重（ECM 是節點的事後權重）
child_gamma_part <- function(cm, b, child, values, weight = 1) {
  child <- child_at(cm, child, values)
  if (is.null(child$elem)) stop("jaba: precision/variance block does not support multi-element rows", call. = FALSE)
  fam <- cm$families[[child$decl]]
  rows <- used_rows(child$elem)
  w <- pick(rep_len(weight, length(child$elem)), rows)
  resp <- pick(decl_target(cm, child$decl, values), rows)
  if (fam$log_response) resp <- log(resp)
  r <- resp - pick(eval_decl(cm, child$decl, fam$eta, values), rows)
  c1 <- precision_coef(cm, b$var, child, values)
  e <- pick(child$elem, rows)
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
  enforce_fixed(cm, values)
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
    vapply(Filter(\(ch) ch$type %in% c("logit", "probit", "ald"), b$children), `[[`, integer(1), "decl")
  }))
  sort(unique(kids))
}

augment <- function(cm, plan, values) {
  decls <- augmented_decls(plan)
  # 先去掉 C++ 給的 n × 1 維度，之後每個常態區塊的 as.vector() 就不必複製
  out <- lapply(decls, \(k) {
    fam <- cm$families[[k]]
    eta <- eval_decl(cm, k, fam$eta, values)
    stream <- identical(getOption("jaba.rng"), "stream")
    if (fam$type == "logit") {
      size <- eval_decl_short(cm, k, fam$size, values)
      if (stream) return(as.vector(.draw_aug_stream(0L, dbl(size), eta, stream_seed(), stream_seed())))
      return(as.vector(.draw_pg(size, eta)))
    }
    y <- decl_target(cm, k, values)
    if (fam$type == "ald") return(ald_draw_v(y - eta, ald_terms(cm, k, values)))
    if (stream) return(as.vector(.draw_aug_stream(1L, dbl(y), eta, stream_seed(), stream_seed())))
    as.vector(.draw_probit_z(y, eta))
  })
  stats::setNames(out, as.character(decls))
}

# ALD(mu, sigma, tau) = mu + shift v + sqrt(k2 sigma v) z，v ~ Exp(平均 sigma)，z ~ N(0, 1)，
# shift = (1 - 2 tau) / (tau (1 - tau))，k2 = 2 / (tau (1 - tau))（Kozumi & Kobayashi, 2011）
ald_terms <- function(cm, k, values) {
  fam <- cm$families[[k]]
  n <- cm$ir$decls[[k]]$n_rows
  tau <- rep_len(eval_decl(cm, k, fam$tau, values), n)
  list(sigma = rep_len(eval_decl(cm, k, fam$scale, values), n),
    shift = (1 - 2 * tau) / (tau * (1 - tau)), k2 = 2 / (tau * (1 - tau)))
}

# 給定殘差 r，1 / v ~ 逆高斯(平均 sqrt(g / d), shape = g)，d = r^2 / (k2 sigma)，g = 2 / sigma + shift^2 / (k2 sigma)
ald_draw_v <- function(r, a) {
  g <- 2 / a$sigma + a$shift^2 / (a$k2 * a$sigma)
  d <- pmax(abs(r), 1e-10 * a$sigma)^2 / (a$k2 * a$sigma)
  1 / as.vector(.draw_invgauss(sqrt(g / d), g))
}

# ---- 常態區塊 -----------------------------------------------------------------

# 一個 child 對區塊的精確度與線性項的貢獻（逐元素加總）。
# weight：每列的權重（Gibbs 是 1，ECM 是節點的事後權重）
child_normal_part <- function(cm, b, child, values, aug_k, weight = 1) {
  child <- child_at(cm, child, values)
  k <- child$decl
  fam <- cm$families[[k]]
  n <- cm$ir$decls[[k]]$n_rows
  y <- decl_target(cm, k, values)
  aug_k <- if (is.null(aug_k)) numeric() else as.vector(aug_k)
  at <- function(x) {
    values[[b$var]][] <- x
    values
  }
  v0 <- at(0)
  v1 <- at(1)
  fixed <- \(x) list(x = dbl(x), rows = length(x), cols = 1L)
  # C++ 迴圈的種類與每列的常數：logit 是 size，常態是變異數，ALD 化成平均平移後的常態。
  # 沒讀到區塊的列（elem 是 NA）在加總時略過
  if (fam$type == "logit") {
    kind <- 0L
    a1 <- row_arg(cm, k, fam$size, values)
  } else if (fam$type == "probit") {
    kind <- 1L
    a1 <- fixed(1)
  } else if (fam$type == "ald") {
    a <- ald_terms(cm, k, values)
    kind <- 2L
    a1 <- fixed(a$k2 * a$sigma * aug_k)
    y <- y - a$shift * aug_k
  } else {
    kind <- 2L
    if (fam$log_response) y <- log(y)
    a1 <- fixed(eval_decl_short(cm, k, fam$scale, values)^2)
  }
  .normal_part(kind, row_arg(cm, k, fam$eta, v0), row_arg(cm, k, fam$eta, v1), a1, v0, v1, dbl(y), aug_k,
    dbl(if (length(weight) == 1) weight else rep_len(weight, n)), as.integer(child$elem), as.integer(b$n_elem))
}

# 讀到區塊的列。每列都讀到時給 NULL，pick() 就不複製
used_rows <- function(elem) if (anyNA(elem)) which(!is.na(elem)) else NULL
pick <- function(x, rows) if (is.null(rows)) x else x[rows]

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
  tau2 <- lasso_tau2_draw(cm, b, state$values)
  part <- normal_conditional(cm, b, state$values, aug, with_prior = FALSE)
  prec <- part$prec + 1 / tau2
  num <- part$num + la$mu / tau2
  state$values[[b$var]][] <- .draw_gauss(prec, num)
  state$values <- enforce_fixed(cm, state$values)
  state
}

# lasso 的尺度變數 | 係數：1 / tau2 ~ 逆高斯(1 / (s |x - mu|), 1 / s^2)
lasso_tau2_draw <- function(cm, b, values) {
  la <- laplace_args(cm, b, values)
  d <- pmax(abs(values[[b$var]] - la$mu), 1e-12)
  1 / .draw_invgauss(1 / (la$s * d), rep_len(1 / la$s^2, b$n_elem))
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
    # 沒讀到區塊的列（編號是 NA）略過
    out <- out + loglik_by(cm, child$decl, values, child$elem, b$n_elem)
  }
  out
}

# 支撐 (lower, upper) 和無界尺度之間的轉換（直接委派 jaba.ir 0.6.0 統一雙射原語）
to_free <- function(x, s) jaba.ir::ir_to_free(x, s)

from_free <- function(u, s) jaba.ir::ir_from_free(u, s)

# log |dx / du|
log_jacobian <- function(u, s) jaba.ir::ir_log_jacobian(u, s)

in_open_support <- function(x, s) jaba.ir::ir_in_open_support(x, s)

mh_step <- function(cm, b, state) {
  if (!is.null(b$unit)) return(mh_unit_step(cm, b, state))
  v <- b$var
  sel <- which(rep_len(b$free %||% TRUE, b$n_elem))
  if (length(sel) == 0) return(state)
  values <- state$values
  x <- values[[v]][sel]
  u <- to_free(x, b$support)
  u_new <- u + state$step[[v]][sel] * stats::rnorm(length(sel))
  x_new <- from_free(u_new, b$support)
  values_new <- values
  values_new[[v]][sel] <- x_new
  bt_old <- block_logtarget(cm, b, values)[sel]
  bt_new <- block_logtarget(cm, b, values_new)[sel]
  log_ratio <- bt_new + log_jacobian(u_new, b$support) - bt_old - log_jacobian(u, b$support)
  accept <- in_open_support(x_new, b$support) & is.finite(bt_new) & (log(stats::runif(length(sel))) < log_ratio)
  accept[is.na(accept)] <- FALSE
  values[[v]][sel[accept]] <- x_new[accept]
  state$values <- values
  state$accepted[[v]][sel] <- state$accepted[[v]][sel] + accept
  state$tries[[v]][sel] <- state$tries[[v]][sel] + 1
  state$batch_accepted[[v]][sel] <- state$batch_accepted[[v]][sel] + accept
  state$batch_tries[[v]][sel] <- state$batch_tries[[v]][sel] + 1
  state
}

# 每 50 次掃描調一次步長：接受率高於 0.44 就放大，低於就縮小。
# 提議不到 20 次的元素先累積（Newton 提議開始後，隨機漫步只佔五分之一）
adapt_steps <- function(state) {
  for (v in names(state$step)) {
    ready <- state$batch_tries[[v]] >= 20
    rate <- state$batch_accepted[[v]][ready] / state$batch_tries[[v]][ready]
    state$step[[v]][ready] <- state$step[[v]][ready] * exp(rate - 0.44)
    state$batch_accepted[[v]][ready] <- 0
    state$batch_tries[[v]][ready] <- 0
  }
  state
}


# 單位區塊的 MH：每次只提議每個單位的第 h 個元素，依單位的目標比接受。
# 單位的目標只看自己的元素，所以拒絕的單位沿用舊目標、接受的單位換成新目標，
# 下一個位置不必重算目前的目標
mh_unit_step <- function(cm, b, state) {
  v <- b$var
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
    bad_open <- tabulate(b$unit[sel][!in_open_support(values_new[[v]][sel], b$support)], b$n_unit) > 0
    jac <- sum_by(log_jacobian(u_new[sel], b$support) - log_jacobian(u[sel], b$support), b$unit[sel], b$n_unit)
    if (is.null(cur)) cur <- unit_logtarget(cm, b, values)
    new_t <- unit_logtarget(cm, b, values_new)
    log_ratio <- new_t - cur + jac
    accept_unit <- !bad_open & is.finite(new_t) & (log(stats::runif(b$n_unit)) < log_ratio)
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
  state
}
