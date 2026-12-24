# ECM：用和 Gibbs 同一份計畫，求邊際最大概似（或事後眾數） ------------------------

#' ECM with Gauss–Hermite quadrature
#'
#' If the model marks one variable with `|> quadrature()`, that variable is
#' integrated out with Gauss–Hermite quadrature (Bock and Aitkin, 1981) and
#' the other blocks maximize the marginal likelihood (`prior = "ml"`) or the
#' marginal posterior (`prior = "map"`). Without a quadrature variable every
#' block is maximized jointly (a posterior mode under `"map"`).
#'
#' Each iteration computes the node weights of every person once (E-step),
#' then updates the blocks in plan order (CM steps):
#'
#' * a `"normal"` block maximizes a quadratic lower bound of the expected
#'   complete-data log likelihood. For a logit child the bound comes from the
#'   Pólya–Gamma mean `E[omega] = n tanh(eta / 2) / (2 eta)` at the current
#'   value, which touches the logistic log likelihood there (an MM step). For a
#'   probit child it is the EM step with the Albert–Chib latent mean. A normal
#'   child gives the exact quadratic. The maximizer is clamped to the prior's
#'   truncation bounds.
#' * a `"gamma"` block (a precision with a gamma prior) is set to the exact
#'   maximizer of the expected objective, `(shape - 1) / rate` under `"map"` or
#'   `shape / rate` under `"ml"`, with the residuals averaged over the nodes. An
#'   `"invgamma"` block (a variance) is set to `rate / (shape + 1)` or
#'   `rate / shape`.
#' * an `"mh"` block takes elementwise Newton steps (`cm_steps`, 1 by default) on the expected
#'   objective, each kept only if it increases the objective.
#'
#' If one element of the ability's prior mean is held with `fix()` (the
#' reference group of a multiple-group model), `prior = "ml"` first runs with
#' that element free and then shifts the solution back, which leaves the
#' likelihood unchanged (parameter expansion, Liu, Rubin and Wu, 1998). With the
#' element held, EM moves very slowly along that shift.
#'
#' So every CM step increases the expected objective, and the marginal
#' objective never decreases (generalized EM). [cond_check_ecm()] tests this.
#'
#' With `accelerate = TRUE` the iterations are wrapped in SQUAREM (Varadhan and
#' Roland, 2008). One ECM iteration is a map F. From x it takes two plain steps,
#' F(x) and F(F(x)), and extrapolates along their differences on the
#' unconstrained scale of each block (log or logit of the prior support), so
#' the extrapolated point never leaves the support. The extrapolated step is
#' kept only if the objective after it is at least that of the two plain
#' steps; otherwise the two plain steps are kept. So the objective trace still
#' never decreases. SQUAREM needs no derivatives.
#'
#' Before the quadrature grid is built, the main arrays are sized at 8 bytes
#' per number: the unit-by-node weights, the unit-by-node-by-dimension node
#' array, and the row-by-node log likelihood of the largest child. If the sum
#' exceeds half of the physical memory (macOS `hw.memsize`, Linux `MemTotal`),
#' `cond_ecm()` stops with a message instead of exhausting memory.
#' `options(jaba.memory_limit_gb = )` sets another limit in GB; `Inf`
#' turns the check off.
#'
#' @param cm A `jaba_cond` object.
#' @param plan A plan from [cond_plan()].
#' @param prior `"map"` keeps the priors of the blocks, `"ml"` drops them
#'   (truncation bounds are kept).
#' @param n_nodes Number of Gauss–Hermite nodes per dimension (default 21 for
#'   one dimension, 9 for two, 5 for more; a `multi_normal()` variable uses
#'   the product grid).
#' @param max_iter Maximum number of iterations.
#' @param tol Stop when the objective changes by less than `tol`.
#' @param init Starting values. By default those of the model, improved by [cond_start()] when it applies.
#' @param accelerate Use SQUAREM.
#' @param adaptive Adaptive Gauss–Hermite quadrature for a `multi_normal() |>
#'   quadrature()` variable: each person's grid is centred at the conditional
#'   mode with the curvature there, and the fit is rerun until the parameters
#'   stop moving. `NULL` (default) turns it on when the covariance is estimated.
#' @param max_phases Maximum number of adaptive phases. A phase cut short because the grid no longer covers
#'   the posteriors is not counted.
#' @param bounds Optional box constraints for the CM steps: a named list,
#'   `list(guess = c(-9.21, 9.21))`, in the scale of the variable. ML
#'   estimates on the boundary of the parameter space (a probability going to
#'   0, its logit to -Inf) make EM converge sublinearly; a bound stops such an
#'   element at the bound (GDINA keeps probabilities between `1e-4` and `1 - 1e-4`,
#'   that is logits in +-9.21) and lets the others converge. `fit$at_bounds`
#'   lists the elements that end on a bound.
#' @param newton When elements keep drifting toward the boundary (ML with a
#'   probability going to 0 or 1), take ECME-style steps on the observed-data
#'   objective itself: a Newton direction in the drifting elements, then a
#'   line search that doubles the step while the objective rises. EM only
#'   creeps along such a direction; the line search walks down the
#'   exponential tail in a few evaluations. Checked every 25 iterations.
#' @param cm_steps Newton steps per CM step for a block without a closed-form
#'   update (ordinal and nominal items, discriminations, cutpoints). One step
#'   that raises the expected complete-data objective is a generalized EM
#'   step and keeps EM monotone; iterating it to the CM optimum costs a full
#'   pass over the data per step and does not cut the number of EM
#'   iterations. The default 1 is 5 to 14 times faster on PCM, GPCM and GRM
#'   with the same optimum. Blocks that share their units (the slopes and
#'   intercepts of an item) take one joint Newton step.
#' @param collapse Compute the E-step and the objective once per group of
#'   persons with the same posterior node weights, weighted by its size. This
#'   needs one one-dimensional `quadrature()` variable and one unit per person;
#'   its prior may differ between persons (group means, a latent regression).
#'   When the slopes are known, or all items share one slope (Rasch, PCM), the
#'   total score is sufficient: persons with the same items, prior and total
#'   score form one class. Otherwise only persons with identical rows (same
#'   items, responses and covariates) are grouped, as mirt and TAM do. The fit
#'   is the same as without collapsing (up to rounding); `eap`, `psd` and the
#'   node weights are returned for every person. Models outside this scope,
#'   or with no two persons alike, run without collapsing.
#' @param saddle Check the point where ECM stops. A fixed point of ECM
#'   need not be a mode: from a symmetric start (the slopes of a nominal
#'   response model all at 0) every step keeps the symmetry and ECM stops
#'   at a saddle point, where the gradient is 0 but the objective still
#'   rises in some direction. With `saddle = TRUE` the curvature of the
#'   objective is computed at the end; when it has such a direction, ECM
#'   is run again from a point along it, at most twice, and the new fit
#'   is kept when its objective is higher. When both sides give the same
#'   objective (mirror modes: all slopes and the latent variable change
#'   sign together) the fit with the larger parameter values is kept, so
#'   the direction does not depend on rounding. `left_saddle` in the
#'   result counts the restarts. The check needs a `quadrature()` variable
#'   on a grid that does not move (it is skipped with adaptive quadrature
#'   and for the bifactor reduction), and is skipped when a parameter ends
#'   on a bound. It took up to a third of the time of the fit in what was
#'   measured (2PL, 3000 persons, 20 items), usually much less.
#' @section Graphs and rules:
#' `cm` can also be a graph from [jaba.code::cond_messages()] (with your changes to
#' messages and nodes) or rules from [jaba.code::cond_rules()] that do not draw. The
#' fit is then the program [jaba.code::cond_code()] writes, run in plain R: plain ECM
#' with the `quadrature()` variable summed out, or EM for the joint mode when
#' the model has none. Only `n_nodes`, `max_iter`, `tol` and `init` are used.
#' The result is the list the program returns, with `code` and `rules`.
#' An unchanged graph with the built-in rules is what this function does
#' already: it is run as `cond_ecm(cm, ...)`, with all settings.
#' @return A `jaba_cond_ecm` object (`coef()`, `vcov()`, `logLik()`,
#'   `nobs()`, `confint()` and `summary()` work on it; see [jaba-methods]):
#'   a list with `values`, `objective` (the trace, one entry per
#'   iteration), `eap` and `psd` of the quadrature variable, `iterations`
#'   (SQUAREM cycles, or ECM iterations without acceleration), `n_steps` (ECM
#'   iterations run in all), `n_accepted` (accepted extrapolations),
#'   `converged`, `n_patterns` (the number of groups of persons when the fit
#'   was collapsed, otherwise `NULL`), `left_saddle` (see `saddle`), and the
#'   settings.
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
#' fit <- cond_ecm(cm, prior = "ml")
#' fit
#' coef(fit)
#' logLik(fit)
#' @export
cond_ecm <- function(cm, plan = cond_plan(cm), prior = c("map", "ml"), n_nodes = NULL,
                     max_iter = 1000, tol = 1e-8, init = cm$values, accelerate = TRUE,
                     adaptive = NULL, max_phases = 6, bounds = NULL, newton = TRUE, cm_steps = 1,
                     collapse = TRUE, saddle = TRUE) {
  if (inherits(cm, c("jaba_cond_messages", "jaba_cond_rules"))) {
    if (!requireNamespace("jaba.code", quietly = TRUE)) {
      stop("jaba: install 'jaba.code' to run message graphs or rules", call. = FALSE)
    }
    # 沒改過的圖配內建的規則：交給引擎（所有設定都適用）
    g <- jaba.code::code_graph_engine(cm, "ecm")
    if (is.null(g)) {
      return(jaba.code::code_graph_fit(cm, "ecm", n_iter = if (missing(max_iter)) NULL else max_iter, tol = tol, n_nodes = n_nodes,
        init = if (missing(init)) list() else init))
    }
    if (missing(plan)) plan <- g$plan
    cm <- g$cm
  }
  prior <- match.arg(prior)
  fit_from <- function(init) ecm_fit(cm, plan, prior, n_nodes, max_iter, tol, init, accelerate, adaptive, max_phases,
    bounds, newton, cm_steps, collapse)
  fit <- fit_from(if (missing(init)) NULL else init)
  if (isTRUE(saddle)) fit <- ecm_leave_saddle(cm, fit, fit_from)
  fit
}

# ECM 的不動點不一定是眾數。對稱的起點（NRM 的斜率全從 0 出發）每一步都保持對稱，ECM 停在鞍點：
# 梯度是 0，但目標函數在某個方向還往上彎。在停下來的點算曲率（和 collapse 抽樣器的起點用同一套，
# 見 R/gibbs_grid.R）。有往上彎的方向就沿它走出去再跑，最多兩次。兩邊一樣高（鏡像的眾數）時兩邊都跑，
# 取參數值加起來比較大的。新的解目標函數沒有比較高就不換，所以結果不會比原來差
ecm_leave_saddle <- function(cm, fit, fit_from, max_escapes = 2) {
  fit$left_saddle <- 0L
  for (k in seq_len(max_escapes)) {
    down <- tryCatch(ecm_downhill(fit), error = function(e) NULL)
    if (is.null(down)) break
    fits <- lapply(grid_escape(down$m, down$downhill), \(v) {
      init <- cm$values
      init[down$params] <- v[down$params]
      tryCatch(fit_from(enforce_fixed(cm, init)), error = function(e) NULL)
    })
    fits <- Filter(Negate(is.null), fits)
    if (length(fits) == 0) break
    top <- vapply(fits, \(f) utils::tail(f$objective, 1), numeric(1))
    old <- utils::tail(fit$objective, 1)
    if (!any(is.finite(top)) || max(top, na.rm = TRUE) <= old + 1e-6 * (1 + abs(old))) break
    # 一樣高的（鏡像）裡面取參數值加起來比較大的
    near <- which(is.finite(top) & top >= max(top, na.rm = TRUE) - 1e-6 * (1 + abs(old)))
    size <- vapply(fits[near], \(f) sum(unlist(f$values[down$params])), numeric(1))
    fit <- fits[[near[which.max(size)]]]
    fit$left_saddle <- k
  }
  fit
}

# 停下來的那一點如果是鞍點，回報往上彎的方向；不是、或這個模型檢查不了，回 NULL
ecm_downhill <- function(fit) {
  setup <- fit$collapse$setup %||% fit$setup
  if (is.null(setup) || is.null(setup$latent) || isTRUE(setup$discrete) ||
    isTRUE(setup$adaptive) || !is.null(setup$bifactor)) return(NULL)
  ccm <- fit$collapse$cm %||% fit$cm
  cplan <- fit$collapse$plan %||% fit$plan
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$values
  m <- marginal_frame(ccm, setup, cplan[setup$params], fit$values, with_jacobian = FALSE)
  if (m$p == 0) return(NULL)
  H <- marginal_hessian_louis(m, m$u0) %||% marginal_hessian_dense(m, m$u0)
  if (!all(is.finite(H))) return(NULL)
  ev <- eigen(-H, symmetric = TRUE)
  worst <- which.min(ev$values)
  # 門檻比抽樣器的起點寬（千分之一）：這裡只是要抓對稱造成的鞍點，曲率的數值誤差不要當成鞍點
  if (ev$values[worst] >= -1e-3 * max(abs(ev$values))) return(NULL)
  list(m = m, params = setup$params, downhill = list(at = m$u0, dir = ev$vectors[, worst], curv = -ev$values[worst]))
}

# cond_ecm() 與 cond_fit() 共用。init 是 NULL 時用 cond_start() 的起始值。
# custom：使用者的 CM 步（R/fit.R），callbacks：回呼。有使用者的步驟時不合併相同的人、也不先跑放開位置的模型，
# 因為使用者的步驟是照原來的資料寫的
ecm_fit <- function(cm, plan, prior, n_nodes, max_iter, tol, init, accelerate, adaptive, max_phases, bounds, newton,
                    cm_steps, collapse, custom = list(), callbacks = list()) {
  hooked <- length(custom) > 0 || length(callbacks) > 0
  if (!is.null(cm$cml)) {
    if (hooked) stop("jaba: steps and callbacks are not available for conditional ML (cml = )", call. = FALSE)
    return(cml_mode(cm, plan, prior, init %||% cm$values, max_iter))
  }
  if (length(custom) > 0) collapse <- FALSE
  if (is.null(init)) {
    init <- cond_start(cm, plan, collapse)
  } else if (identical(init, cm$values)) {
    init <- enforce_fixed(cm, init)
  } else {
    init <- grid_init(cm, init)
  }
  # ML：先在放開位置限制的等價模型上收斂，再回到原來的模型收尾（見 location_relax()）
  px <- if (prior == "ml" && is.null(bounds) && accelerate && length(custom) == 0) location_relax(cm, plan)
  if (!is.null(px)) {
    first <- cond_ecm(px$cm, px$plan, "ml", n_nodes, max_iter, tol, init, accelerate, adaptive, max_phases, NULL, newton,
      cm_steps, collapse, saddle = FALSE)
    init <- px$back(first$values)
  }
  plan <- ald_blocks_numeric(plan)
  plan <- apply_bounds(plan, bounds, init)
  setup <- keep_seed(ecm_setup(cm, plan, prior, n_nodes))
  adaptive <- adaptive %||% (isTRUE(setup$prior_varies) && !is.null(setup$grid_z) && length(setup$disc_cols) == 0)
  if (adaptive && length(setup$disc_cols) > 0) {
    stop("jaba: adaptive quadrature is not available when a discrete variable is enumerated with it", call. = FALSE)
  }
  if (adaptive && !is.null(setup$bifactor)) {
    stop("jaba: adaptive quadrature is not available for the bifactor reduction (it needs one grid shared by a person's groups)",
      call. = FALSE)
  }
  adapt <- if (isTRUE(setup$joint) || isFALSE(setup$latent_block$conjugate)) adapt_setup_numeric else adapt_setup
  if (adaptive && is.null(setup$grid_z)) {
    stop("jaba: adaptive quadrature is available for a multi_normal() |> quadrature() variable", call. = FALSE)
  }
  if (adaptive && length(custom) > 0) {
    stop("jaba: your own CM steps need a fixed grid; adaptive quadrature moves it for every person", call. = FALSE)
  }
  ctx <- if (hooked) new_ctx(cm, plan, "ecm", callbacks)
  setup$custom <- custom
  setup$ctx <- ctx
  # 相同情況的合併（R/collapse.R）：不在範圍內時是 NULL，照原本的路徑跑
  setup$adaptive <- adaptive
  col <- if (isTRUE(collapse)) keep_seed(collapse_setup(cm, plan, setup)) else NULL
  if (is.null(col)) {
    fit <- ecm_phases(cm, plan, setup, init, adapt, max_phases, max_iter, tol, accelerate, newton, cm_steps)
    setup <- fit$setup
  } else {
    col$setup$ctx <- ctx
    fit <- ecm_phases(col$cm, col$plan, col$setup, init, adapt, max_phases, max_iter, tol, accelerate, newton, cm_steps)
  }
  fit$adaptive <- adaptive
  if (!is.null(px)) fit$expanded <- list(phases = first$phases, n_steps = sum(first$phases$n_steps))
  if (!is.null(col)) {
    # 壓縮過的模型留在 fit$collapse（cond_se()、cond_check_ecm() 用它算目標函數）；
    # fit$cm、fit$plan、fit$setup 換回完整的，cond_scores() 這類以人為單位的函數照常用
    fit$collapse <- list(cm = fit$cm, plan = fit$plan, setup = fit$setup)
    fit$n_patterns <- col$setup$n_units
    setup <- expand_setup(setup, fit$setup)
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- init
    fit$cm <- cm
    fit$plan <- plan
    fit$setup <- setup
  }
  if (hooked) {
    ctx$fit <- fit
    ctx_hook(ctx, "on_fit_end")
    fit$records <- ctx_records(ctx)
    # 環境不留在結果裡（裡面有整個模型）
    fit$setup$ctx <- NULL
    if (!is.null(fit$collapse)) fit$collapse$setup$ctx <- NULL
  }
  fit
}

# ECM 沒有用 ALD 的常態混合：有 ALD 子宣告的常態區塊改用數值牛頓步。
# ALD 的密度有折點，對積分變數做 Gauss-Hermite 積分時誤差不會隨節點數快速變小
ald_blocks_numeric <- function(plan) {
  has_ald <- vapply(plan, \(b) any(vapply(b$children, \(ch) identical(ch$type, "ald"), logical(1))), logical(1))
  for (v in names(plan)[has_ald]) if (plan[[v]]$update == "normal") plan[[v]]$update <- "mh"
  if (any(has_ald)) {
    warning("jaba: an asymmetric Laplace likelihood has kinks, so quadrature over a variable it reads is ",
      "inaccurate; compare several `n_nodes`, or use cond_gibbs()", call. = FALSE)
  }
  plan
}

# 一個階段的 ECM（固定的節點）
# 適應式積分：每個人的格點移到目前的事後平均與共變數，再跑一個階段。
# 每個階段內單調；參數不再變動（或到 max_phases）就停。不是適應式時只有一個階段
ecm_phases <- function(cm, plan, setup, init, adapt, max_phases, max_iter, tol, accelerate, newton, cm_steps, still = 1e-5) {
  phases <- list()
  if (!is.null(setup$ctx)) {
    setup$ctx$nodes <- setup$nodes
    setup$ctx$latent <- setup$latent
    init <- enforce_fixed(cm, check_values(cm, init, ctx_hook(setup$ctx, "on_fit_begin", init), "on_fit_begin"))
  }
  repeat {
    if (isTRUE(setup$adaptive)) setup <- adapt(cm, setup, init)
    if (!is.null(setup$ctx)) setup$ctx$phase <- length(phases) + 1L
    fit <- ecm_run(cm, plan, setup, init, max_iter, tol, accelerate, newton, cm_steps)
    phases[[length(phases) + 1]] <- list(objective = utils::tail(fit$objective, 1), iterations = fit$iterations,
      n_steps = fit$n_steps, stale = fit$stale)
    if (!isTRUE(setup$adaptive) || isTRUE(setup$ctx$stop)) break
    u_new <- ecm_pack(plan[setup$params], fit$values)
    u_old <- ecm_pack(plan[setup$params], init)
    same_inf <- is.infinite(u_new) & is.infinite(u_old) & sign(u_new) == sign(u_old)
    diff_u <- ifelse(same_inf, 0, abs(u_new - u_old))
    change <- if (length(diff_u) == 0) 0 else max(diff_u)
    n_full <- sum(!vapply(phases, `[[`, logical(1), "stale"))
    if ((!fit$stale && change < still) || n_full >= max_phases || length(phases) >= 20 * max_phases) break
    init <- fit$values
  }
  fit$phases <- do.call(rbind, lapply(phases, as.data.frame))
  fit
}

# 適應式格點過時了沒有：每個人的事後平均相對這個階段開始時移動超過半個標準差，或標準差變了 1.5 倍以上。
# 格點固定、先驗的變異數卻一直縮小時，數值積分會失真（先驗密度集中在某個節點上，目標函數沒有上界），
# 所以要在走遠之前換格點。只用在會移動的格點：列舉的離散變數與固定格點不換
grid_stale <- function(setup, weights, shift = 0.5, ratio = 1.5) {
  arr <- setup$node_array
  if (!isTRUE(setup$adaptive) || is.null(arr) || is.null(weights) || length(dim(arr)) != 3 ||
    !identical(dim(arr)[1:2], dim(weights))) {
    return(\(state) FALSE)
  }
  moments <- function(W) {
    if (!is.null(setup$freq)) W <- W / setup$freq
    lapply(seq_len(dim(arr)[3]), \(d) {
      x <- arr[, , d]
      m <- rowSums(W * x)
      list(m = m, sd = sqrt(pmax(rowSums(W * x^2) - m^2, 0)))
    })
  }
  first <- moments(weights)
  function(state) {
    if (any(is.nan(state$weights))) return(TRUE)
    now <- moments(state$weights)
    any(mapply(\(a, b) {
      r <- b$sd / a$sd
      any(abs(b$m - a$m) > shift * a$sd | r > ratio | r < 1 / ratio, na.rm = TRUE)
    }, first, now))
  }
}

# 參數重合的類別：類別 k、l 的參數相同時，每個單位的後驗比 w_ik / w_il 都相同。回傳各組的類別編號
same_class_groups <- function(w, tol = 1e-4) {
  avg <- colMeans(w)
  ok <- which(avg > 1e-8)
  r <- sweep(w[, ok, drop = FALSE], 2, avg[ok], "/")
  group <- -seq_len(ncol(w))
  for (k in seq_along(ok)) {
    if (group[ok[k]] > 0) next
    d <- apply(abs(r - r[, k]), 2, max)
    group[ok[d < tol * max(1, max(r[, k]))]] <- ok[k]
  }
  unname(Filter(\(g) length(g) > 1, split(seq_along(group), group)))
}

class_pairs <- function(groups) unlist(lapply(groups, \(g) utils::combn(g, 2, paste, collapse = "-")))

show_class_groups <- function(groups) paste(vapply(groups, paste, "", collapse = " and "), collapse = "; ")

ecm_run <- function(cm, plan, setup, init, max_iter, tol, accelerate, newton = TRUE, cm_steps = 1) {
  prior <- if (setup$use_prior) "map" else "ml"
  # 積分變數在所有節點上的值只由格點決定，整個 ECM 階段共用（一次求值所有節點）
  if (!is.null(setup$latent) || isTRUE(setup$joint)) {
    # 整欄堆疊（列 × 節點）要用時才建（stacked_of()），全走仿射快速路徑的模型不配置
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- init
  }
  blocks <- lapply(plan[setup$params], ecm_filter_block, setup = setup)
  ctx <- setup$ctx
  trial_env <- new.env(parent = emptyenv())
  trial_env$active <- FALSE
  setup$trial_env <- trial_env
  # 一個狀態：值、目標函數、節點權重（下一次 E 步直接用）
  evaluate <- function(values) {
    o <- ecm_objective(cm, setup, values)
    list(values = values, objective = o$value, weights = o$weights)
  }
  cm_list <- ecm_steps(cm, setup, blocks, cm_steps)
  hook_checked <- function(hook, before) {
    enforce_fixed(cm, check_values(cm, before, ctx_hook(ctx, hook, before), hook))
  }
  # 一輪 ECM：用狀態裡的權重做 E 步，依計畫順序跑 CM 步
  step <- function(state, trial = FALSE) {
    trial_env$active <- trial
    on.exit(trial_env$active <- FALSE, add = TRUE)
    values <- state$values
    if (is.null(ctx)) {
      for (s in cm_list) values <- s$run(values, state$weights)
      return(evaluate(values))
    }
    ctx$iter <- ctx$iter + 1L
    ctx$weights <- state$weights
    ctx$objective <- state$objective
    values <- hook_checked("on_iter_begin", values)
    for (s in cm_list) {
      ctx$step <- s$name
      values <- hook_checked("on_step_begin", values)
      values <- hook_checked("on_step_end", s$run(values, state$weights))
    }
    new <- evaluate(values)
    ctx$step <- "(E)"
    ctx$weights <- new$weights
    ctx$objective <- new$objective
    # 回呼改了值就要重算權重與目標函數
    after <- hook_checked("on_iter_end", values)
    if (identical(after, values)) new else evaluate(after)
  }
  halt <- function() isTRUE(ctx$stop)
  toward_boundary <- character()
  jump <- function(state, history) {
    j <- jump_to_bounds(blocks, state, history, evaluate)
    if (is.null(j) && newton) {
      j <- newton_on_drift(blocks, state, history, evaluate)
      if (!is.null(j)) toward_boundary <<- union(toward_boundary, drifting_elements(blocks, history))
    }
    j
  }
  start <- evaluate(init)
  stale <- grid_stale(setup, start$weights)
  run <- if (accelerate) {
    ecm_squarem(start, step, evaluate, blocks, max_iter, tol, jump, stale, halt)
  } else {
    ecm_plain(start, step, max_iter, tol, \(v) ecm_pack(blocks, v), jump, stale, halt)
  }
  final <- run$state
  # 壓縮過：權重除掉人數。以類為單位算完平均與標準差，最後才展開回每個人
  weights <- if (is.null(setup$freq)) final$weights else final$weights / setup$freq
  out <- list(
    weights = weights,
    values = final$values,
    objective = run$trace,
    iterations = length(run$trace) - 1,
    n_steps = run$n_steps,
    n_accepted = run$n_accepted,
    converged = run$converged,
    stale = run$stale,
    drifting = if (run$converged) character() else drifting_elements(blocks, run$history),
    at_bounds = elements_at_bounds(blocks, final$values),
    toward_boundary = toward_boundary,
    history = run$history,
    accelerate = accelerate,
    prior = prior,
    setup = setup,
    cm = cm,
    plan = plan
  )
  if (isTRUE(setup$discrete)) {
    out$posterior <- weights
    colnames(out$posterior) <- setup$nodes[, 1]
    # 每個人的類別事後機率都一樣：各類的參數相同，資料分不出類別。等類別的起始值讓 ECM 每一步都保持
    # 對稱，停在這一點而且回報收斂（梯度是 0，但不是極大點）
    spread <- if (nrow(weights) > 1 && ncol(weights) > 1) max(apply(weights, 2, \(x) max(x) - min(x))) else NA_real_
    out$identical_classes <- is.finite(spread) && spread < 1e-8
    if (out$identical_classes) {
      warning("jaba: every unit has the same class probabilities, so the classes are identical. ECM stops at this ",
        "symmetric point when it starts from equal classes, and it is not a maximum. Give `init` with different ",
        "values per class (for example a high and a low probability).", call. = FALSE)
    } else if (ncol(weights) > 2 && nrow(weights) > 1) {
      # 只有一部分的類別重合（例如三類裡的兩類）。有些模式本來就分不出某些類別（例如 DINA 的 Q 矩陣分不開
      # 兩種組型），和估計值無關：把參數打散後仍然重合的不算。打散量用固定數列，不動使用者的亂數
      same <- same_class_groups(weights)
      if (length(same) > 0) {
        u <- ecm_pack(blocks, final$values)
        moved <- tryCatch(ecm_unpack(blocks, u + 0.05 * pmax(1, abs(u)) * cos(2.4 * seq_along(u)), final$values),
          error = \(e) NULL)
        w2 <- if (is.null(moved)) NULL else tryCatch(evaluate(moved)$weights, error = \(e) NULL)
        by_design <- if (is.matrix(w2) && all(is.finite(w2))) class_pairs(same_class_groups(w2)) else class_pairs(same)
        same <- Filter(\(g) !all(class_pairs(list(g)) %in% by_design), same)
      }
      out$same_classes <- same
      if (length(same) > 0) {
        warning(sprintf(paste0("jaba: classes %s have the same parameters, so this is a solution with fewer classes. ",
          "ECM keeps classes equal when they start equal. Give `init` with different values for them. If they still ",
          "coincide, the data support fewer classes."), show_class_groups(same)), call. = FALSE)
      }
    }
  } else if (!is.null(setup$latent)) {
    eta <- node_values(setup, nrow(weights))
    out$eap <- sapply(seq_len(dim(eta)[3]), \(j) rowSums(weights * eta[, , j]))
    out$psd <- sqrt(pmax(sapply(seq_len(dim(eta)[3]), \(j) rowSums(weights * eta[, , j]^2)) - out$eap^2, 0))
    out$eap <- matrix(out$eap, nrow(weights))
    out$psd <- matrix(out$psd, nrow(weights))
    if (!is.null(setup$freq)) {
      out$weights <- weights[setup$pattern, , drop = FALSE]
      out$eap <- out$eap[setup$pattern, , drop = FALSE]
      out$psd <- out$psd[setup$pattern, , drop = FALSE]
    }
    if (ncol(out$eap) == 1) {
      out$eap <- as.vector(out$eap)
      out$psd <- as.vector(out$psd)
    }
  }
  structure(out, class = "jaba_cond_ecm")
}

# 一輪 ECM 的 CM 步，照執行順序排好。每個步驟是 list(name, update, vars, run)，run(values, weights) 回傳新的值。
# 同一題的斜率與截距（切點）合成一組，一步解完整的牛頓方程（cm_newton_group()），排在組裡第一個區塊的位置。
# 使用者的步驟（setup$custom）排在它取代的第一個區塊的位置；沒有取代任何區塊的排在最後
closed_cm <- c("normal", "lasso", "gamma", "invgamma", "dirichlet", "mvnormal", "invwishart", "wishart", "beta")

ecm_steps <- function(cm, setup, blocks, cm_steps = 1) {
  custom <- setup$custom %||% list()
  own <- own_blocks(blocks, custom)
  groups <- Filter(\(g) g$D > 1, mh_groups(cm, own))
  grouped <- unlist(lapply(groups, `[[`, "vars"))
  curvature <- new.env(parent = emptyenv())
  first <- vapply(custom, \(s) (s$replaces %||% NA_character_)[1], character(1))
  steps <- list()
  add <- function(name, update, run, vars = name) {
    steps[[length(steps) + 1]] <<- list(name = name, update = update, vars = vars, run = run)
  }
  add_group <- function(g) {
    add(paste(g$vars, collapse = "+"), "newton_group", vars = g$vars,
      run = \(values, weights) cm_newton_group(cm, setup, g, values, weights, curvature, cm_steps))
  }
  add_block <- function(b) {
    update <- switch(b$update,
      normal = cm_normal, lasso = cm_lasso, gamma = , invgamma = cm_gamma, dirichlet = cm_dirichlet,
      mvnormal = cm_mvnormal, invwishart = , wishart = cm_mat, beta = cm_beta,
      \(cm, setup, b, values, weights) cm_newton(cm, setup, b, values, weights, n_steps = cm_steps))
    add(b$var, if (b$update %in% closed_cm) b$update else "newton",
      run = \(values, weights) enforce_fixed(cm, update(cm, setup, b, values, weights)))
  }
  for (b in blocks) {
    for (s in custom[!is.na(first) & first == b$var]) steps[[length(steps) + 1]] <- custom_ecm_step(cm, setup, s)
    if (!b$var %in% names(own)) next
    if (b$var %in% grouped) {
      for (g in Filter(\(g) g$vars[1] == b$var, groups)) add_group(g)
    } else {
      add_block(b)
    }
  }
  for (s in custom[is.na(first)]) steps[[length(steps) + 1]] <- custom_ecm_step(cm, setup, s)
  steps
}

ecm_plain <- function(state, step, max_iter, tol, pack, jump = NULL, stale = \(state) FALSE, halt = \() FALSE) {
  trace <- state$objective
  converged <- moved <- FALSE
  history <- list()
  for (it in seq_len(max_iter)) {
    new <- step(state)
    trace <- c(trace, new$objective)
    history <- c(utils::tail(history, 20), list(pack(new$values)))
    if (!is.null(jump) && it %% 25 == 0) {
      j <- jump(new, history)
      if (!is.null(j)) {
        new <- j
        trace[length(trace)] <- new$objective
        history <- list()
      }
    }
    done <- is.finite(new$objective) && is.finite(state$objective) && abs(new$objective - state$objective) < tol
    state <- new
    moved <- stale(state)
    if (moved || halt()) break
    if (done) {
      converged <- TRUE
      break
    }
  }
  list(state = state, trace = trace, n_steps = length(trace) - 1, n_accepted = 0L, converged = converged,
    stale = moved, history = history)
}

# SQUAREM（Varadhan 與 Roland，2008，S3 步長），照 birtRcpp 的 em_squarem() 改寫：
# s0 是 x，s1 是 F(x)。每一輪先算 s2 = F(F(x))，在無界尺度上外插出 xa，
# 再跑一步 F(xa)。F(xa) 的目標函數不低於 s2 才採用，否則保留兩步普通的 ECM。
# 軌跡記的是 s1 的目標函數，所以不會下降。
ecm_squarem <- function(s0, step, evaluate, blocks, max_iter, tol, jump = NULL, stale = \(state) FALSE,
                        halt = \() FALSE) {
  s1 <- step(s0)
  trace <- c(s0$objective, s1$objective)
  n_steps <- 1L
  n_accepted <- 0L
  converged <- FALSE
  history <- list()
  moved <- stale(s1)
  for (it in seq_len(if (moved || halt()) 0 else max_iter)) {
    s2 <- step(s1)
    n_steps <- n_steps + 1L
    new_s0 <- s1
    new_s1 <- s2
    u0 <- ecm_pack(blocks, s0$values)
    u1 <- ecm_pack(blocks, s1$values)
    u2 <- ecm_pack(blocks, s2$values)
    # 落在支撐邊界上的元素（無界尺度是 ±Inf）不外插，直接用 s2 的值
    ok <- is.finite(u0) & is.finite(u1) & is.finite(u2)
    d1 <- (u1 - u0)[ok]
    d2 <- (u2 - 2 * u1 + u0)[ok]
    s_d1 <- sum(d1^2)
    s_d2 <- sum(d2^2)
    moved <- stale(s2)
    if (!moved && any(ok) && is.finite(s_d1) && is.finite(s_d2) && s_d2 > 0) {
      alpha <- min(-sqrt(s_d1 / s_d2), -1)
      # 外插到格點涵蓋不到的地方時，那裡的目標函數不可信：縮短外插（alpha = -1 就是 s2），最多四次
      for (try in 1:5) {
        ua <- u2
        ua[ok] <- u0[ok] - 2 * alpha * d1 + alpha^2 * d2
        sa <- tryCatch({
          xa <- evaluate(ecm_unpack(blocks, ua, s0$values))
          list(x = xa, fx = if (stale(xa)) NULL else step(xa, trial = TRUE))
        }, error = function(e) NULL)
        if (!is.null(sa) && !is.null(sa$fx)) n_steps <- n_steps + 1L
        far <- !is.null(sa) && (is.null(sa$fx) || stale(sa$fx))
        if (!far || alpha > -1.2) break
        alpha <- (alpha - 1) / 2
      }
      if (far) sa <- NULL
      if (!moved && !is.null(sa) && is.finite(sa$fx$objective) && sa$fx$objective >= s2$objective) {
        new_s0 <- sa$x
        new_s1 <- sa$fx
        n_accepted <- n_accepted + 1L
      }
    }
    trace <- c(trace, new_s1$objective)
    history <- c(utils::tail(history, 20), list(ecm_pack(blocks, new_s1$values)))
    if (!moved && !is.null(jump) && it %% 25 == 0) {
      j <- jump(new_s1, history)
      if (!is.null(j)) {
        new_s0 <- j
        new_s1 <- step(j)
        n_steps <- n_steps + 1L
        trace[length(trace)] <- new_s1$objective
        history <- list()
        moved <- stale(new_s1)
      }
    }
    done <- is.finite(new_s1$objective) && is.finite(s1$objective) && abs(new_s1$objective - s1$objective) < tol
    s0 <- new_s0
    s1 <- new_s1
    if (moved || halt()) break
    if (done) {
      converged <- TRUE
      break
    }
  }
  list(state = s1, trace = trace, n_steps = n_steps, n_accepted = n_accepted, converged = converged,
    stale = moved, history = history)
}

# 區塊的值和無界尺度向量之間的轉換（SQUAREM、cond_se、marginal_frame 與 cond_check_ecm 共用）
ecm_pack <- function(blocks, values, ordered_free = FALSE) {
  unlist(lapply(blocks, \(b) block_to_free(b, values[[b$var]], ordered_free = ordered_free)), use.names = FALSE)
}

ecm_unpack <- function(blocks, u, values, ordered_free = FALSE) {
  pos <- 0
  for (b in blocks) {
    n <- block_n_free(b)
    values[[b$var]][] <- block_from_free(b, u[pos + seq_len(n)], ordered_free = ordered_free)
    pos <- pos + n
  }
  values
}

# ---- 設定：積分變數、節點、目標函數包含哪些宣告 ---------------------------------

ecm_setup <- function(cm, plan, prior, n_nodes) {
  latent <- cm$latent$quadrature
  enumerated <- cm$latent$sum
  stoch <- which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1)))
  setup <- list(latent = NULL, params = cm$est_vars, latent_decls = integer(), weighted_decls = integer(),
    discrete = FALSE)
  # 好幾個變數一起積分（SEM 的 eta1、eta2），或一維常態的先驗依參數而定：聯合積分，通用的適應式格點
  # 好幾個積分變數、enumerate() 與 quadrature() 混用、屬性矩陣（聯合離散區塊）走聯合積分
  joint_vars <- c(latent, enumerated)
  bf <- if (length(latent) == 2 && length(enumerated) == 0) bifactor_shape(cm, plan, latent) else NULL
  if (!is.null(bf)) {
    setup <- bifactor_setup(cm, plan, bf, setup, n_nodes)
    stoch <- setdiff(stoch, bf$priors)
    latent <- character()
  }
  if (length(joint_vars) > 1 && is.null(bf) ||
    any(vapply(enumerated, \(v) plan[[v]]$update == "discrete_joint", logical(1))) ||
    (length(latent) == 1 && varying_normal_prior(cm, plan[[latent]]))) {
    setup <- joint_latent_setup(cm, plan, joint_vars, setup, n_nodes)
    stoch <- setdiff(stoch, vapply(setup$prior_list, `[[`, integer(1), "decl"))
    latent <- character()
    enumerated <- character()
  }
  if (length(enumerated) == 1) {
    # 列舉積分（|> enumerate()）：節點是離散變數的每個值，節點的先驗權重是它的先驗
    # （依參數而定，每次算目標函數時重算）
    lb <- plan[[enumerated]]
    if (lb$update != "discrete") {
      stop(sprintf("jaba: `%s` is marked enumerate() but is not a categorical or Bernoulli variable", enumerated),
        call. = FALSE)
    }
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", enumerated),
        call. = FALSE)
    }
    ecm_memory_check(cm, length(cm$values[[enumerated]]), length(lb$levels), 1, child_decls(lb))
    setup$latent <- enumerated
    setup$discrete <- TRUE
    setup$prior_varies <- TRUE
    setup$nodes <- matrix(lb$levels)
    setup$latent_prior <- lb$prior_decl
    setup$latent_children <- lb$children
    setup$latent_decls <- vapply(lb$children, `[[`, integer(1), "decl")
    setup$weighted_decls <- c(setup$latent_decls, lb$prior_decl)
    setup$latent_prior_elem <- cm$elem_of_row[[lb$prior_decl]]
    setup$params <- setdiff(cm$est_vars, enumerated)
    stoch <- setdiff(stoch, lb$prior_decl)
  }
  if (length(latent) == 1 && plan[[latent]]$update == "mvnormal") {
    # 多變量常態：先驗平均與共變數要是常數，節點是乘積 Gauss–Hermite 格點 m + A z（A A' = 共變數）
    lb <- plan[[latent]]
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", latent),
        call. = FALSE)
    }
    pr <- mvn_prior(cm, lb$prior_decl, cm$values)
    # 平均與共變數的式子有沒有讀到未固定的估計變數
    prior_args <- jaba.ir::ir_dist_args(cm$ir$decls[[lb$prior_decl]])
    reads_param <- expr_reads_free_est(cm, prior_args)
    constant <- !reads_param && pr$shared && nrow(unique(pr$mean)) == 1
    D <- lb$dim
    if (identical(n_nodes, "stroud7")) {
      # Stroud 7 次球徑求積（lumos_stroud7() 的同一個公式）：3 維 27 點，乘積格點 5^3 = 125 點
      sr <- stroud7(D)
      grid <- sr$nodes
      logw <- log(sr$weights)
      ecm_memory_check(cm, lb$n_units, nrow(grid), D, child_decls(lb))
    } else {
      # 乘積格點建之前先檢查記憶體（n^D 列的格點本身就可能很大）
      n_gh <- n_nodes %||% c(21, 9, 5)[min(D, 3)]
      ecm_memory_check(cm, lb$n_units, n_gh^D, D, child_decls(lb))
      gh <- gauss_hermite(n_gh)
      grid <- as.matrix(expand.grid(rep(list(gh$nodes), D)))
      logw <- rowSums(log(as.matrix(expand.grid(rep(list(gh$weights), D)))))
    }
    # 格點放在起始值的先驗上：中心是平均的平均，A A' 是第一個人的共變數
    m0 <- colMeans(pr$mean)
    cov0 <- solve(pr$prec[[1]])
    A <- t(chol(cov0))
    setup$latent <- latent
    setup$nodes <- sweep(grid %*% t(A), 2, m0, "+")
    setup$log_prior_nodes <- logw
    setup$grid_z <- grid
    setup$logw <- logw
    setup$latent_prior <- lb$prior_decl
    setup$latent_prior_elem <- seq_len(lb$n_units)
    if (!constant) {
      # 先驗依參數而定（例如 Phi 要估）：格點固定，節點的先驗權重改成目前參數下的多變量常態密度
      # 除以格點的基準密度 N(m0, cov0)。這樣邊際目標仍是同一個積分的數值近似，
      # Phi 的 M 步（節點權重下的二階動差）就是精確的，ECM 保持單調
      setup$prior_varies <- TRUE
      setup$latent_prior <- lb$prior_decl
      setup$latent_prior_elem <- seq_len(lb$n_units)
      P0 <- solve(cov0)
      z <- sweep(setup$nodes, 2, m0)
      log_base <- 0.5 * as.numeric(determinant(P0)$modulus) - D / 2 * log(2 * pi) - 0.5 * rowSums((z %*% P0) * z)
      setup$log_prior_nodes <- logw - log_base
    }
    setup$n_units <- lb$n_units
    setup$unit_elems <- lb$unit_elems
    setup$parts <- stats::setNames(list(list(var = latent, cols = seq_len(D), unit_elems = lb$unit_elems,
      discrete = FALSE, block = lb)), latent)
    setup$prior_list <- list(list(decl = lb$prior_decl, unit = seq_len(lb$n_units)))
    setup$latent_children <- lb$children
    setup$latent_decls <- vapply(lb$children, `[[`, integer(1), "decl")
    setup$weighted_decls <- if (constant) setup$latent_decls else c(setup$latent_decls, lb$prior_decl)
    setup$latent_block <- lb
    setup$params <- setdiff(cm$est_vars, latent)
    stoch <- setdiff(stoch, lb$prior_decl)
  } else if (length(latent) == 1) {
    lb <- plan[[latent]]
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", latent),
        call. = FALSE)
    }
    a <- decl_args(cm, lb$prior_decl, cm$values)
    constant <- constant_normal_prior(cm, lb)
    # 積分只要先驗是常態；條件分配是不是常態（PG 可以抽）不重要，次序反應的 theta 在 Gibbs 是 MH 區塊
    normal_prior <- cm$ir$decls[[lb$prior_decl]]$dist == "dnorm" && !cm$ir$decls[[lb$prior_decl]]$truncated
    if (!normal_prior || !constant) {
      stop(sprintf("jaba: `%s` needs a normal prior with a constant mean and sd for quadrature", latent),
        call. = FALSE)
    }
    ecm_memory_check(cm, length(cm$values[[latent]]), n_nodes %||% 21, 1, child_decls(lb))
    gh <- gauss_hermite(n_nodes %||% 21)
    setup$latent <- latent
    setup$nodes <- matrix(a$mean[1] + a$sd[1] * gh$nodes)
    setup$log_prior_nodes <- log(gh$weights)
    setup$latent_children <- lb$children
    setup$latent_decls <- vapply(lb$children, `[[`, integer(1), "decl")
    setup$weighted_decls <- setup$latent_decls
    setup$params <- setdiff(cm$est_vars, latent)
    stoch <- setdiff(stoch, lb$prior_decl)
  }
  other <- setdiff(stoch, setup$latent_decls)
  if (prior == "ml") {
    targets <- vapply(cm$ir$decls[other], `[[`, character(1), "target")
    other <- other[!targets %in% cm$est_vars]
  }
  setup$other_decls <- other
  setup$use_prior <- prior == "map"
  setup$active_decls <- union(setup$weighted_decls, setup$other_decls)
  setup$has_discrete <- isTRUE(setup$discrete) || length(setup$disc_cols) > 0
  elim_kind <- if (!is.null(setup$bifactor)) {
    "bifactor"
  } else if (isTRUE(setup$joint)) {
    cm$graph_plan$elim_tree$kind %||% "product"
  } else if (isTRUE(setup$discrete)) {
    "discrete_1d"
  } else if (!is.null(setup$latent) && identical(plan[[setup$latent]]$update, "mvnormal")) {
    "mvnormal"
  } else if (!is.null(setup$latent)) {
    "independent_1d"
  } else {
    "none"
  }
  setup$contract <- list(
    elim_kind = elim_kind,
    prior = prior,
    has_discrete = setup$has_discrete,
    active_decls = sort(setup$active_decls),
    nz_pattern = cm$graph_plan$nz_pattern
  )
  discrete_params <- Filter(\(v) plan[[v]]$update %in% c("discrete", "discrete_joint"), setup$params)
  if (length(discrete_params) > 0) {
    stop(sprintf("jaba: ECM needs the discrete variable `%s` integrated out with |> enumerate()", discrete_params[1]),
      call. = FALSE)
  }
  setup
}

# 只保留目標函數裡實際出現的子宣告（例如 prior = "ml" 時拿掉超先驗的子宣告，使 E 步與 CM 步目標完全一致）
ecm_filter_block <- function(b, setup) {
  if (is.null(setup$active_decls)) return(b)
  b$children <- Filter(\(ch) ch$decl %in% setup$active_decls, b$children)
  b$mvn_children <- Filter(\(ch) ch$decl %in% setup$active_decls, b$mvn_children)
  b
}

# 區塊子宣告的編號
child_decls <- function(lb) vapply(lb$children, `[[`, integer(1), "decl")

# 標準多變量常態的 Stroud 7 次求積（3 到 6 維），移植自 lumos::lumos_stroud7()
stroud7 <- function(d) {
  d <- as.integer(d)
  if (is.na(d) || !(d %in% 3:6)) {
    stop("jaba: n_nodes = \"stroud7\" needs a 3- to 6-dimensional quadrature variable", call. = FALSE)
  }
  parts <- function(tt) c(1 - (d - 1) * (tt - 1)^2 / (2 * tt^2) - 1 / tt^2, 3 - (d - 1) * (tt - 1) / tt - 1 / tt, 16 - 2 * d)
  f <- function(tt) {
    p <- parts(tt)
    p[2]^2 - p[1] * p[3]
  }
  grid <- seq(1.0001, 50, length.out = 5000)
  fv <- vapply(grid, f, numeric(1))
  i <- which(diff(sign(fv)) != 0)[1]
  tt <- stats::uniroot(f, grid[c(i, i + 1)], tol = 1e-15)$root
  p <- parts(tt)
  rr <- p[3] / p[2]
  ss <- 2 * tt / (tt - 1)
  w1 <- p[1] / rr / 2
  w2 <- 1 / (2 * ss^3)
  w3 <- 1 / tt^3 / 2^d
  w0 <- 1 - 2 * d * w1 - 2 * d * (d - 1) * w2 - 2^d * w3
  ax <- do.call(rbind, lapply(seq_len(d), \(ii) {
    e <- matrix(0, 2, d)
    e[, ii] <- c(-1, 1) * sqrt(rr)
    e
  }))
  pr <- do.call(rbind, lapply(utils::combn(d, 2, simplify = FALSE), \(ij) {
    e <- matrix(0, 4, d)
    e[, ij] <- as.matrix(expand.grid(c(-1, 1), c(-1, 1))) * sqrt(ss)
    e
  }))
  cube <- as.matrix(expand.grid(rep(list(c(-1, 1)), d))) * sqrt(tt)
  list(nodes = unname(rbind(numeric(d), ax, pr, unname(cube))),
    weights = c(w0, rep(w1, nrow(ax)), rep(w2, nrow(pr)), rep(w3, nrow(cube))))
}

# 標準常態的 Gauss–Hermite 節點與權重（Golub–Welsch：Hermite 多項式的 Jacobi 矩陣）
# 一維常態先驗的平均與標準差是不是常數（擾動其他變數後也不變）
# 一維常態先驗的平均或標準差隨人或參數而變（多群組、潛在迴歸）。條件分配不必是常態：
# 多類別題的 theta 在 Gibbs 是 MH 區塊，積分時走同一條路
varying_normal_prior <- function(cm, lb) {
  d <- cm$ir$decls[[lb$prior_decl]]
  lb$update %in% c("normal", "mh") && d$dist == "dnorm" && !d$truncated && !constant_normal_prior(cm, lb)
}

constant_normal_prior <- function(cm, lb) {
  d <- cm$ir$decls[[lb$prior_decl]]
  if (d$dist != "dnorm" || isTRUE(d$truncated)) return(FALSE)
  da <- jaba.ir::ir_dist_args(d)
  if (expr_reads_free_est(cm, da)) return(FALSE)
  a <- decl_args(cm, lb$prior_decl, cm$values)
  length(unique(a$mean)) == 1L && length(unique(a$sd)) == 1L
}

# ---- 聯合積分：同一組單位（人）上的好幾個變數 ----------------------------------------

# 每個積分變數的元素對到單位：一維常態的第 i 個元素是第 i 個人，多變量常態用區塊的 unit_elems。
# 每個讀到積分變數的宣告，每一列對到一個人（讀好幾個積分變數時要是同一個人）。
# 先驗宣告（含讀到其他積分變數的，例如 eta2 ~ normal(beta * eta1, ...)）放進 prior_list，
# 每個節點的先驗權重是它們的對數密度總和，隨參數變動
joint_latent_setup <- function(cm, plan, latent, setup, n_nodes) {
  parts <- list()
  col <- 0
  n_units <- NULL
  unit_of <- list()
  discrete_vars <- cm$latent$sum
  for (v in latent) {
    lb <- plan[[v]]
    is_disc <- v %in% discrete_vars
    if (length(lb$mvn_children) > 0) {
      stop(sprintf("jaba: multi_normal() declarations reading the integrated variable `%s` are not supported", v),
        call. = FALSE)
    }
    if (is_disc && !lb$update %in% c("discrete", "discrete_joint")) {
      stop(sprintf("jaba: `%s` is marked enumerate() but is not a categorical or Bernoulli variable", v),
        call. = FALSE)
    }
    normal_prior <- cm$ir$decls[[lb$prior_decl]]$dist %in% c("dnorm", "dmnorm") && !cm$ir$decls[[lb$prior_decl]]$truncated
    if (!is_disc && !(lb$update %in% c("normal", "mvnormal") || (lb$update == "mh" && normal_prior))) {
      stop(sprintf("jaba: `%s` is marked quadrature() but is not a normal or multi_normal variable", v),
        call. = FALSE)
    }
    if (lb$update == "normal" && cm$ir$decls[[lb$prior_decl]]$truncated) {
      stop(sprintf("jaba: quadrature() needs an untruncated prior for `%s`", v), call. = FALSE)
    }
    ue <- if (lb$update %in% c("mvnormal", "discrete_joint")) lb$unit_elems else matrix(seq_len(lb$n_elem))
    if (!is.null(n_units) && nrow(ue) != n_units) {
      stop("jaba: variables integrated together need the same number of units (persons)", call. = FALSE)
    }
    n_units <- nrow(ue)
    u <- integer(length(cm$values[[v]]))
    u[as.vector(ue)] <- rep(seq_len(n_units), ncol(ue))
    unit_of[[v]] <- u
    parts[[v]] <- list(var = v, cols = col + seq_len(ncol(ue)), unit_elems = ue, discrete = is_disc,
      levels = lb$levels, block = lb)
    col <- col + ncol(ue)
  }
  # 每個宣告每一列的人
  row_unit <- list()
  put <- function(k, units) {
    key <- as.character(k)
    old <- row_unit[[key]] %||% rep(NA_integer_, cm$ir$decls[[k]]$n_rows)
    clash <- !is.na(old) & !is.na(units) & old != units
    if (any(clash)) {
      stop(sprintf("jaba: a row of `%s` reads different persons of the integrated variables", cm$ir$decls[[k]]$target),
        call. = FALSE)
    }
    old[is.na(old)] <- units[is.na(old)]
    row_unit[[key]] <<- old
  }
  priors <- integer()
  for (v in latent) {
    lb <- plan[[v]]
    priors <- c(priors, lb$prior_decl)
    put(lb$prior_decl, if (lb$update == "mvnormal") seq_len(n_units) else unit_of[[v]][cm$elem_of_row[[lb$prior_decl]]])
    for (ch in lb$children) {
      if (isTRUE(ch$dynamic)) stop("jaba: integrated variables cannot be read through a class index", call. = FALSE)
      e <- if (lb$update %in% c("mvnormal", "discrete_joint")) ch$unit else unit_of[[v]][ch$elem]
      put(ch$decl, e)
    }
  }
  kids <- setdiff(as.integer(names(row_unit)), priors)
  D <- col
  disc_cols <- unlist(lapply(Filter(\(p) p$discrete, parts), `[[`, "cols"))
  cont_cols <- setdiff(seq_len(D), disc_cols)
  if (identical(n_nodes, "stroud7")) {
    stop("jaba: n_nodes = \"stroud7\" is available for one multi_normal() |> quadrature() variable", call. = FALSE)
  }
  gh <- gauss_hermite(n_nodes %||% c(21, 9, 5)[min(max(length(cont_cols), 1), 3)])
  setup$joint <- TRUE
  setup$latent <- latent
  setup$parts <- parts
  setup$n_units <- n_units
  setup$row_unit <- row_unit
  setup$prior_list <- lapply(priors, \(k) list(decl = k, unit = row_unit[[as.character(k)]]))
  setup$latent_children <- lapply(kids, \(k) list(decl = k, elem = row_unit[[as.character(k)]]))
  setup$latent_decls <- kids
  setup$weighted_decls <- c(kids, priors)
  # 格點：連續的維度是標準 Gauss–Hermite z，離散的維度是各個值。連續部分的權重是 GH 權重
  axes <- vector("list", D)
  wax <- vector("list", D)
  for (p in parts) for (j in seq_along(p$cols)) {
    axes[[p$cols[j]]] <- if (p$discrete) p$levels else gh$nodes
    wax[[p$cols[j]]] <- if (p$discrete) rep(1, length(p$levels)) else gh$weights
  }
  # 乘積格點建之前先檢查記憶體
  ecm_memory_check(cm, n_units, prod(as.numeric(lengths(axes))), D, kids)
  setup$grid_z <- as.matrix(expand.grid(axes))
  setup$logw <- rowSums(log(as.matrix(expand.grid(wax))))
  setup$nodes <- setup$grid_z
  setup$disc_cols <- disc_cols
  setup$cont_cols <- cont_cols
  setup$prior_varies <- TRUE
  setup$params <- setdiff(cm$est_vars, latent)
  fixed_joint_nodes(cm, setup)
}

# 不做適應時的固定節點：連續部分放在起始值的先驗上（一維常態：平均與標準差的平均，
# 多變量常態：第一個人的平均與共變數），節點先驗權重 = GH 權重 − 基準密度（先驗宣告另外加）
fixed_joint_nodes <- function(cm, setup) {
  X <- setup$grid_z
  log_base <- numeric(nrow(X))
  for (p in setup$parts) {
    if (p$discrete) next
    lb <- p$block
    Z <- X[, p$cols, drop = FALSE]
    if (lb$update == "mvnormal") {
      pr <- mvn_prior(cm, lb$prior_decl, cm$values)
      m0 <- pr$mean[1, ]
      A <- t(chol(solve(pr$prec[[1]])))
    } else {
      a <- decl_args(cm, lb$prior_decl, cm$values)
      m0 <- mean(a$mean)
      A <- matrix(mean(a$sd))
    }
    X[, p$cols] <- sweep(Z %*% t(A), 2, m0, "+")
    log_base <- log_base - sum(log(diag(A))) - ncol(Z) / 2 * log(2 * pi) - 0.5 * rowSums(Z^2)
  }
  n <- setup$n_units
  setup$node_array <- array(rep(X, each = n), c(n, nrow(X), ncol(X)))
  setup$log_prior_nodes <- setup$logw - log_base
  setup
}

# 每個人的對數聯合密度（子宣告加先驗宣告，依人加總）
unit_logjoint <- function(cm, setup, values) {
  n <- setup$n_units
  out <- numeric(n)
  for (ch in c(setup$latent_children, lapply(setup$prior_list, \(p) list(decl = p$decl, elem = p$unit)))) {
    rows <- !is.na(ch$elem)
    out <- out + sum_by(freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, values))[rows], ch$elem[rows], n)
  }
  out
}

# 聯合積分變數的值（人 × 維度）
get_joint <- function(setup, values) {
  X <- matrix(0, setup$n_units, length(unlist(lapply(setup$parts, `[[`, "cols"))))
  for (p in setup$parts) X[, p$cols] <- matrix(values[[p$var]][as.vector(p$unit_elems)], setup$n_units)
  X
}

set_joint <- function(setup, values, X) {
  if (!is.null(setup$scatter)) {
    # 合併過（R/collapse.R）：留下的列可能來自同一類裡不同的人，這些人都要有這一類的值
    values[[setup$latent]][setup$scatter$elem] <- X[setup$scatter$unit, 1]
    return(values)
  }
  for (p in setup$parts) values[[p$var]][as.vector(p$unit_elems)] <- as.vector(X[, p$cols, drop = FALSE])
  values
}

# 通用的適應式積分：每個人的條件眾數用數值牛頓法（梯度與 Hessian 用中央差分，所有人一起算），
# 曲率取眾數的負 Hessian。和 adapt_setup() 一樣把格點放成 mu_i + A_i z
adapt_setup_numeric <- function(cm, setup, values, max_newton = 50, h = 1e-3) {
  X <- get_joint(setup, values)
  n <- nrow(X)
  D <- ncol(X)
  f <- function(X) unit_logjoint(cm, setup, set_joint(setup, values, X))
  derivs <- function(X) {
    f0 <- f(X)
    g <- matrix(0, n, D)
    H <- array(0, c(n, D, D))
    fp <- fm <- matrix(0, n, D)
    for (j in seq_len(D)) {
      E <- matrix(0, n, D)
      E[, j] <- h
      fp[, j] <- f(X + E)
      fm[, j] <- f(X - E)
      g[, j] <- (fp[, j] - fm[, j]) / (2 * h)
      H[, j, j] <- (fp[, j] - 2 * f0 + fm[, j]) / h^2
    }
    for (j in seq_len(D)) for (k in seq_len(D)) {
      if (k <= j) next
      E <- matrix(0, n, D)
      E[, j] <- h
      E[, k] <- h
      F <- matrix(0, n, D)
      F[, j] <- h
      F[, k] <- -h
      H[, j, k] <- H[, k, j] <- (f(X + E) - f(X + F) - f(X - F) + f(X - E)) / (4 * h^2)
    }
    list(f = f0, g = g, H = H)
  }
  neg_hess <- function(H, i) {
    M <- -matrix(H[i, , ], D)
    M <- (M + t(M)) / 2
    ev <- eigen(M, symmetric = TRUE)
    ev$vectors %*% diag(pmax(ev$values, 1e-6), D) %*% t(ev$vectors)
  }
  for (it in seq_len(max_newton)) {
    d <- derivs(X)
    step <- if (D == 1) {
      matrix(d$g[, 1] / pmax(-d$H[, 1, 1], 1e-6), n)
    } else {
      matrix(t(vapply(seq_len(n), \(i) solve(neg_hess(d$H, i), d$g[i, ]), numeric(D))), n)
    }
    # 每個人各自做步長減半，只接受不下降的步
    todo <- rep(TRUE, n)
    for (halving in 1:30) {
      Xn <- X
      Xn[todo, ] <- X[todo, ] + step[todo, ]
      fn <- f(Xn)
      ok <- todo & is.finite(fn) & fn >= d$f - 1e-12
      X[ok, ] <- Xn[ok, ]
      todo <- todo & !ok
      if (!any(todo)) break
      step[todo, ] <- step[todo, ] / 2
    }
    if (max(abs(step)) < 1e-8) break
  }
  d <- derivs(X)
  Z <- setup$grid_z
  Q <- nrow(Z)
  arr <- array(0, c(n, Q, D))
  log_base <- matrix(0, n, Q)
  if (D == 1) {
    # 一維：每個人的尺度就是曲率的平方根倒數，不用逐人分解矩陣
    scale <- 1 / sqrt(pmax(-d$H[, 1, 1], 1e-6))
    arr[, , 1] <- X[, 1] + outer(scale, Z[, 1])
    log_base[] <- outer(-log(scale) - 0.5 * log(2 * pi), 0.5 * Z[, 1]^2, "-")
  } else for (i in seq_len(n)) {
    A <- t(chol(solve(neg_hess(d$H, i))))
    arr[i, , ] <- sweep(Z %*% t(A), 2, X[i, ], "+")
    log_base[i, ] <- -sum(log(diag(A))) - D / 2 * log(2 * pi) - 0.5 * rowSums(Z^2)
  }
  setup$node_array <- arr
  setup$log_prior_nodes <- sweep(-log_base, 2, setup$logw, "+")
  setup$prior_varies <- TRUE
  if (!is.null(setup$prior_list)) {
    setup$weighted_decls <- unique(c(setup$weighted_decls, vapply(setup$prior_list, `[[`, integer(1), "decl")))
    setup$active_decls <- union(setup$weighted_decls, setup$other_decls)
  }
  setup
}

gauss_hermite <- function(n) {
  off <- sqrt(seq_len(n - 1))
  jacobi <- matrix(0, n, n)
  jacobi[cbind(1:(n - 1), 2:n)] <- off
  jacobi[cbind(2:n, 1:(n - 1))] <- off
  eig <- eigen(jacobi, symmetric = TRUE)
  ord <- order(eig$values)
  list(nodes = eig$values[ord], weights = eig$vectors[1, ord]^2)
}

# 每個人在每個節點的對數概似（積分變數各元素 × 節點）
node_loglik <- function(cm, setup, values) {
  n <- latent_n(setup, values)
  if (affine_available(setup)) {
    # 仿射快速路徑（R/affine.R），不適用的子宣告逐一退回整欄求值或逐節點迴圈
    out <- matrix(0, n, nrow(setup$nodes))
    for (ch in setup$latent_children) {
      ll <- affine_loglik(cm, setup, ch$decl, values, ch$elem)
      if (is.null(ll)) ll <- child_loglik_nodes(cm, setup, ch, values, n)
      out <- out + ll
    }
    return(out)
  }
  if (!is.null(stacked_of(setup))) {
    out <- matrix(0, n, nrow(setup$nodes))
    for (ch in setup$latent_children) {
      ll <- decl_loglik_nodes(cm, setup, ch$decl, values, stacked_of(setup))
      if (is.null(ll)) {
        out <- NULL
        break
      }
      rows <- !is.na(ch$elem)
      out <- out + sum_by_nodes(freq_rows(setup, ch$decl, ll)[rows, , drop = FALSE], ch$elem[rows], n)
    }
    if (!is.null(out)) return(out)
  }
  out <- matrix(0, n, nrow(setup$nodes))
  for (q in seq_len(nrow(setup$nodes))) {
    values <- set_node(setup, values, q)
    for (ch in setup$latent_children) {
      rows <- !is.na(ch$elem)
      ll <- freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, values))[rows]
      out[, q] <- out[, q] + sum_by(ll, ch$elem[rows], n)
    }
  }
  out
}

# 一個子宣告的單位 × 節點對數概似（整欄求值，不行時逐節點）
child_loglik_nodes <- function(cm, setup, ch, values, n) {
  rows <- !is.na(ch$elem)
  if (!is.null(stacked_of(setup))) {
    ll <- decl_loglik_nodes(cm, setup, ch$decl, values, stacked_of(setup))
    if (!is.null(ll)) return(sum_by_nodes(freq_rows(setup, ch$decl, ll)[rows, , drop = FALSE], ch$elem[rows], n))
  }
  out <- matrix(0, n, nrow(setup$nodes))
  for (q in seq_len(nrow(setup$nodes))) {
    vq <- set_node(setup, values, q)
    out[, q] <- sum_by(freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, vq))[rows], ch$elem[rows], n)
  }
  out
}

# 積分變數設成第 q 個節點（每個元素或每個單位都設成同一個節點）。setup$nodes 是節點 × 維度
set_node <- function(setup, values, q) {
  if (isTRUE(setup$joint)) return(set_joint(setup, values, matrix(setup$node_array[, q, ], setup$n_units)))
  if (!is.null(setup$scatter)) {
    values[[setup$latent]][setup$scatter$elem] <- setup$nodes[q, 1]
  } else if (!is.null(setup$node_array)) {
    values[[setup$latent]][as.vector(setup$unit_elems)] <- as.vector(setup$node_array[, q, ])
  } else if (is.null(setup$unit_elems)) {
    values[[setup$latent]][] <- setup$nodes[q, 1]
  } else {
    values[[setup$latent]][as.vector(setup$unit_elems)] <- rep(setup$nodes[q, ], each = setup$n_units)
  }
  values
}

# 每個人在每個節點的積分變數值（人 × 節點 × 維度）
node_values <- function(setup, n) {
  if (!is.null(setup$node_array)) return(setup$node_array)
  array(rep(setup$nodes, each = n), c(n, nrow(setup$nodes), ncol(setup$nodes)))
}

# 適應式積分（Pinheiro 與 Bates 1995 的作法）：每個人的格點改成 mu_i + A_i z，
# mu_i 是目前參數下積分變數的條件眾數，A_i A_i' 是那裡負 Hessian 的反矩陣。
# 眾數用多變量常態區塊的條件分配迭代（logit 用 Pólya–Gamma 期望，是單調的 MM 步），
# 曲率用真正的 Hessian（logit：size p (1 - p)）。節點的先驗權重改成先驗密度除以 N(mu_i, S_i)
adapt_setup <- function(cm, setup, values, max_newton = 100) {
  lb <- setup$latent_block
  U <- lb$unit_elems
  D <- lb$dim
  n <- lb$n_units
  decl_names <- vapply(lb$children, \(ch) as.character(ch$decl), "")
  solve_units <- function(part) t(vapply(seq_len(n), \(i) solve(part$Q[, , i], part$num[i, ]), numeric(D)))
  for (it in seq_len(max_newton)) {
    aug <- stats::setNames(lapply(lb$children, \(ch) expected_aug(cm, ch$decl, values)), decl_names)
    x <- matrix(solve_units(mvn_conditional(cm, lb, values, aug, with_prior = TRUE)), n)
    change <- max(abs(x - matrix(values[[lb$var]][as.vector(U)], n)))
    values[[lb$var]][as.vector(U)] <- as.vector(x)
    if (change < 1e-8) break
  }
  part_fun <- function(ch) {
    k <- ch$decl
    fam <- cm$families[[k]]
    if (fam$type == "logit") {
      p <- stats::plogis(eval_decl(cm, k, fam$eta, values))
      return(child_mvn_part(cm, lb, ch, values, eval_decl(cm, k, fam$size, values) * p * (1 - p)))
    }
    if (fam$type == "probit") {
      y <- decl_target(cm, k, values)
      eta <- eval_decl(cm, k, fam$eta, values)
      s <- ifelse(y > 0.5, 1, -1)
      r <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(s * eta, log.p = TRUE))
      w <- ifelse(s * eta < -20, 1 / (eta^2 + 1), pmin(pmax(r * (r + s * eta), 0), 1))
      return(child_mvn_part(cm, lb, ch, values, numeric(), weight = w))
    }
    child_mvn_part(cm, lb, ch, values, NULL)
  }
  part <- mvn_conditional(cm, lb, values, NULL, with_prior = TRUE, part_fun = part_fun)
  Z <- setup$grid_z
  Q <- nrow(Z)
  arr <- array(0, c(n, Q, D))
  log_base <- matrix(0, n, Q)
  for (i in seq_len(n)) {
    A <- t(chol(solve(part$Q[, , i])))
    arr[i, , ] <- sweep(Z %*% t(A), 2, x[i, ], "+")
    # N(mu_i, S_i) 在 mu_i + A z 的對數密度：-log|A| - D/2 log(2 pi) - z'z / 2
    log_base[i, ] <- -sum(log(diag(A))) - D / 2 * log(2 * pi) - 0.5 * rowSums(Z^2)
  }
  setup$node_array <- arr
  setup$log_prior_nodes <- sweep(-log_base, 2, setup$logw, "+")
  setup$prior_varies <- TRUE
  setup
}

# 積分變數每個單位的事後平均（單位 × 維度）
latent_posterior_mean <- function(setup, weights) {
  eta <- node_values(setup, nrow(weights))
  matrix(vapply(seq_len(dim(eta)[3]), \(j) rowSums(weights * eta[, , j]), numeric(nrow(weights))), nrow(weights))
}

latent_n <- function(setup, values) setup$n_units %||% length(values[[setup$latent]])

# 離散積分變數每個元素在每個值的對數先驗（元素 × 值）
latent_log_prior <- function(cm, setup, values) {
  if (isTRUE(setup$joint)) {
    if (!is.null(stacked_of(setup))) {
      out <- matrix(0, setup$n_units, nrow(setup$grid_z))
      for (p in setup$prior_list) {
        ll <- decl_loglik_nodes(cm, setup, p$decl, values, stacked_of(setup))
        if (is.null(ll)) {
          out <- NULL
          break
        }
        rows <- !is.na(p$unit)
        out <- out + sum_by_nodes(ll[rows, , drop = FALSE], p$unit[rows], setup$n_units)
      }
      if (!is.null(out)) return(out)
    }
    out <- matrix(0, setup$n_units, nrow(setup$grid_z))
    for (q in seq_len(ncol(out))) {
      vq <- set_node(setup, values, q)
      for (p in setup$prior_list) {
        rows <- !is.na(p$unit)
        out[, q] <- out[, q] + sum_by(decl_loglik(cm, p$decl, vq)[rows], p$unit[rows], setup$n_units)
      }
    }
    return(out)
  }
  k <- setup$latent_prior
  e <- setup$latent_prior_elem
  out <- matrix(0, latent_n(setup, values), nrow(setup$nodes))
  for (q in seq_len(nrow(setup$nodes))) {
    values <- set_node(setup, values, q)
    out[e, q] <- decl_loglik(cm, k, values)
  }
  out
}

# 邊際目標函數與節點權重
ecm_objective <- function(cm, setup, values) {
  other <- sum(vapply(setup$other_decls, \(k) sum(decl_loglik(cm, k, values)), numeric(1)))
  # ordered()：不遞增的切點在參數空間外
  for (v in names(cm$ordered)) {
    other <- other + sum(order_penalty(cm, list(var = v, n_elem = length(values[[v]])), values[[v]]))
  }
  if (is.null(setup$latent)) return(list(value = other, weights = NULL))
  joint <- node_loglik(cm, setup, values)
  if (!is.null(setup$bifactor)) return(bifactor_reduce(setup, joint, other))
  if (isTRUE(setup$prior_varies)) joint <- joint + latent_log_prior(cm, setup, values)
  if (is.matrix(setup$log_prior_nodes)) {
    joint <- joint + setup$log_prior_nodes
  } else if (!is.null(setup$log_prior_nodes)) {
    joint <- sweep(joint, 2, setup$log_prior_nodes, "+")
  }
  log_marginal <- row_logsumexp(joint)
  weights <- exp(joint - log_marginal)
  weights[!is.finite(log_marginal)] <- 0
  # 反應組型壓縮（R/collapse.R）：每列是一個組型，乘上人數。
  # CM 步的加總都是「列的量 × 節點權重」，權重乘上人數就等於對每個人加總
  if (!is.null(setup$freq)) return(list(value = sum(setup$freq * log_marginal) + other, weights = weights * setup$freq))
  list(value = sum(log_marginal) + other, weights = weights)
}

# ---- CM 步：常態區塊 ------------------------------------------------------------

pg_mean <- function(size, eta) {
  out <- size * tanh(eta / 2) / (2 * eta)
  small <- abs(eta) < 1e-6
  if (any(small)) out[small] <- (size / 4 + 0 * eta)[small]
  out
}

probit_latent_mean <- function(y, eta) {
  ratio_pos <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(eta, log.p = TRUE))
  ratio_neg <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(-eta, log.p = TRUE))
  ifelse(y > 0.5, eta + ratio_pos, eta - ratio_neg)
}

# 擴充變數在目前值的期望值（logit：PG 平均，probit：截斷常態平均）
expected_aug <- function(cm, k, values) {
  fam <- cm$families[[k]]
  eta <- eval_decl(cm, k, fam$eta, values)
  if (fam$type == "logit") return(pg_mean(eval_decl(cm, k, fam$size, values), eta))
  if (fam$type == "probit") return(probit_latent_mean(decl_target(cm, k, values), eta))
  NULL
}

# 合併過的列代表好幾列（R/collapse.R）：每列的次數，除以它那一類的人數。沒有合併時是 NULL
row_freq <- function(setup, k) setup$row_freq[[as.character(k)]]

# 每列的量（向量，或列 × 節點的矩陣）乘上次數
freq_rows <- function(setup, k, x) {
  f <- row_freq(setup, k)
  if (is.null(f)) x else x * f
}

# 子宣告 k 每一列在第 q 個節點的權重
node_weight <- function(setup, weights, k, q) freq_rows(setup, k, weights[latent_elem(setup, k), q])

# 子宣告每一列讀的積分變數元素（離散積分變數的先驗宣告：每列定義的元素）
latent_elem <- function(setup, k) {
  if (isTRUE(setup$joint)) return(setup$row_unit[[as.character(k)]])
  if (isTRUE(setup$prior_varies) && k == setup$latent_prior) return(setup$latent_prior_elem)
  ch <- Filter(\(c) c$decl == k, setup$latent_children)
  ch[[1]]$elem
}

expected_prior_normal_part <- function(cm, setup, b, values, weights) {
  k <- b$prior_decl
  e <- cm$elem_of_row[[k]]
  rows <- latent_elem(setup, k)
  if (anyNA(rows)) stop(sprintf("jaba: every row of the prior of `%s` must read the enumerated variable", b$var), call. = FALSE)
  prec <- numeric(b$n_elem)
  num <- numeric(b$n_elem)
  for (q in seq_len(nrow(setup$nodes))) {
    a <- decl_args(cm, k, set_node(setup, values, q))
    w <- weights[rows, q]
    prec <- prec + sum_by(w / a$sd^2, e, b$n_elem)
    num <- num + sum_by(w * a$mean / a$sd^2, e, b$n_elem)
  }
  list(prec = prec, num = num)
}

# 貝氏 lasso 的 CM 步（MAP）：子宣告給出期望目標的二次下界 -prec x^2 / 2 + num x（PG 與 probit 是 EM 的
# 下界，常態是精確的），加上 Laplace 先驗 -|x - mu| / s，逐元素的精確最大值是軟門檻
# x = mu + S(num / prec - mu, 1 / (s prec))。下界在目前值相切，所以目標不會下降。ML 時不用先驗，同 cm_normal()
cm_lasso <- function(cm, setup, b, values, weights) {
  if (!setup$use_prior) return(cm_normal(cm, setup, b, values, weights, with_prior = FALSE))
  part <- cm_normal(cm, setup, b, values, weights, with_prior = FALSE, part_only = TRUE)
  la <- laplace_args(cm, b, values)
  z <- part$num / part$prec - la$mu
  x <- la$mu + sign(z) * pmax(abs(z) - 1 / (la$s * part$prec), 0)
  x <- ifelse(is.finite(x) & part$prec > 0, x, values[[b$var]])
  values[[b$var]][] <- x
  values
}

cm_normal <- function(cm, setup, b, values, weights, with_prior = setup$use_prior, part_only = FALSE) {
  part <- if (b$prior_decl %in% setup$weighted_decls) {
    # 先驗讀到積分變數（EMVS：lam ~ normal(0, sqrt(gam v1 + (1 - gam) v0))，gam 列舉）：先驗是模型的一部分，
    # ML 也要算，而且對節點取期望，精確度是 E[1 / sd^2]
    expected_prior_normal_part(cm, setup, b, values, weights)
  } else if (with_prior) {
    prior_normal_part(cm, b, values)
  } else {
    list(prec = numeric(b$n_elem), num = numeric(b$n_elem))
  }
  for (child in b$children) {
    on_latent <- child$decl %in% setup$weighted_decls
    if (on_latent) {
      p <- child_normal_part_affine(cm, setup, b, child, values, weights)
      if (!is.null(p)) {
        part$prec <- part$prec + p$prec
        part$num <- part$num + p$num
        next
      }
    }
    if (on_latent && !is.null(stacked_of(setup)) && !isTRUE(child$dynamic)) {
      p <- child_normal_part_nodes(cm, setup, b, child, values, weights)
      if (!is.null(p)) {
        part$prec <- part$prec + p$prec
        part$num <- part$num + p$num
        next
      }
    }
    n_q <- if (on_latent) nrow(setup$nodes) else 1
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      aug <- expected_aug(cm, child$decl, values_q)
      p <- child_normal_part(cm, b, child, values_q, aug, weight = w)
      part$prec <- part$prec + p$prec
      part$num <- part$num + p$num
    }
  }
  # multi_normal 子宣告（平均讀到這個區塊）：反應就是積分變數且右側不含積分變數時，期望貢獻只要事後平均；否則對節點加權
  part <- add_mvn_mean_parts(cm, b, values, part, part_fun = \(child) {
    if (!child$decl %in% setup$weighted_decls) return(mvn_mean_part(cm, b, child, values))
    rhs_vars <- unlist(lapply(jaba.ir::ir_dist_args(cm$ir$decls[[child$decl]]), all.vars))
    if (child$target %in% setup$latent && is.null(setup$freq) && !any(rhs_vars %in% setup$latent)) {
      z <- latent_posterior_mean(setup, weights)
      if (isTRUE(setup$joint)) z <- z[, setup$parts[[child$target]]$cols, drop = FALSE]
      return(mvn_mean_part(cm, b, child, values, z = z))
    }
    total <- NULL
    for (q in seq_len(nrow(setup$nodes))) {
      vq <- set_node(setup, values, q)
      w <- node_weight(setup, weights, child$decl, q)
      p <- mvn_mean_part(cm, b, child, vq, weight = w)
      total <- if (is.null(total)) p else list(Q = total$Q + p$Q, num = total$num + p$num)
    }
    total
  })
  if (part_only) return(part)
  if (!is.null(part$Q)) {
    x0 <- as.numeric(values[[b$var]])
    x <- tryCatch(solve(part$Q, part$num), error = function(e) x0)
    if (any(!is.finite(x))) x <- x0
    if (any(is.finite(b$support))) {
      x <- pmin(pmax(x, b$support[1]), b$support[2])
      q_surr <- \(v) -0.5 * sum(v * as.vector(part$Q %*% v)) + sum(part$num * v)
      if (!is.finite(q_surr(x)) || q_surr(x) < q_surr(x0)) x <- x0
    }
    values[[b$var]][] <- x
    return(values)
  }
  x <- part$num / part$prec
  x <- pmin(pmax(x, b$support[1]), b$support[2])
  # 資料沒有提供資訊的元素（例如 a = 0 時的 b）保留原值，目標函數不會因此下降
  x <- ifelse(is.finite(x) & part$prec > 0, x, values[[b$var]])
  values[[b$var]][] <- x
  values
}

# ---- CM 步：精確度區塊（Gamma 共軛，期望目標的精確最大值）-------------------------

# 期望目標在 x 上是 (shape - 1) log x - rate x（map）或 shape log x - rate x（ml），
# 子宣告的 shape、rate 用節點權重取期望。眾數是 (shape - 1) / rate 或 shape / rate
cm_gamma <- function(cm, setup, b, values, weights) {
  part <- if (b$prior_decl %in% setup$weighted_decls) {
    k <- b$prior_decl
    rows <- latent_elem(setup, k)
    if (anyNA(rows)) stop(sprintf("jaba: every row of the prior of `%s` must read the integrated variable", b$var), call. = FALSE)
    sh <- rt <- numeric(b$n_elem)
    for (q in seq_len(nrow(setup$nodes))) {
      pr <- prior_gamma_part(cm, b, set_node(setup, values, q))
      wq <- numeric(b$n_elem)
      wq[cm$elem_of_row[[k]]] <- weights[rows, q]
      sh <- sh + wq * pr$shape
      rt <- rt + wq * pr$rate
    }
    list(shape = sh, rate = rt)
  } else if (setup$use_prior) {
    prior_gamma_part(cm, b, values)
  } else {
    list(shape = numeric(b$n_elem), rate = numeric(b$n_elem))
  }
  has_prior <- setup$use_prior || (b$prior_decl %in% setup$weighted_decls)
  for (child in b$children) {
    on_latent <- child$decl %in% setup$weighted_decls
    n_q <- if (on_latent) nrow(setup$nodes) else 1
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      p <- child_gamma_part(cm, b, child, values_q, weight = w)
      part$shape <- part$shape + p$shape
      part$rate <- part$rate + p$rate
    }
  }
  # gamma：x 的期望目標是 (shape - 1) log x - rate x（ml 時 shape log x - rate x）
  # invgamma：-(shape + 1) log x - rate / x（ml 時 -shape log x - rate / x）
  prior_term <- if (has_prior) 1 else 0
  x <- if (b$update == "gamma") (part$shape - prior_term) / part$rate else part$rate / (part$shape + prior_term)
  # 眾數不在 (0, Inf) 內（資料太少）時保留原值，目標函數不會因此下降
  x <- ifelse(is.finite(x) & x > 0, x, values[[b$var]])
  values[[b$var]][] <- x
  values
}

# ---- CM 步：Dirichlet 與 Beta 區塊（期望目標的精確最大值）-------------------------

# 子宣告的期望部分：積分變數的子宣告（含離散積分變數的先驗）在每個節點算一次，乘上節點權重
expected_parts <- function(cm, setup, b, values, weights, part_fun) {
  total <- NULL
  for (child in b$children) {
    on_latent <- child$decl %in% setup$weighted_decls
    n_q <- if (on_latent) nrow(setup$nodes) else 1
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      p <- part_fun(cm, b, child, values_q, weight = w)
      total <- if (is.null(total)) p else Map(`+`, total, p)
    }
  }
  total
}

# Dirichlet：期望目標是 Σ (alpha_k - 1 + n_k) log w_k（ml 時 Σ n_k log w_k），眾數 w_k ∝ 分子
cm_dirichlet <- function(cm, setup, b, values, weights) {
  counts <- expected_parts(cm, setup, b, values, weights, \(cm, b, child, values, weight) {
    list(n = child_dirichlet_part(cm, b, child, values, weight))
  })$n %||% numeric(b$n_elem)
  prior_term <- if (b$prior_decl %in% setup$weighted_decls) {
    rows <- latent_elem(setup, b$prior_decl)
    if (anyNA(rows) || length(rows) != 1) stop(sprintf("jaba: prior of `%s` cannot vary across multiple units", b$var), call. = FALSE)
    pr <- numeric(b$n_elem)
    for (q in seq_len(nrow(setup$nodes))) {
      pr <- pr + weights[rows, q] * (ddirch_alpha(cm, b$prior_decl, set_node(setup, values, q)) - 1)
    }
    pr
  } else if (setup$use_prior) {
    ddirch_alpha(cm, b$prior_decl, values) - 1
  } else {
    0
  }
  num <- pmax(counts + prior_term, 0)
  if (sum(num) > 0) values[[b$var]][] <- num / sum(num)
  values
}

# Beta：期望目標是 (a - 1 + s) log p + (b - 1 + f) log(1 - p)（ml 時不含先驗），眾數是 (a - 1 + s) / (a + b - 2 + s + f)
cm_beta <- function(cm, setup, b, values, weights) {
  part <- expected_parts(cm, setup, b, values, weights, child_beta_part) %||%
    list(a = numeric(b$n_elem), b = numeric(b$n_elem))
  if (b$prior_decl %in% setup$weighted_decls) {
    k <- b$prior_decl
    rows <- latent_elem(setup, k)
    if (anyNA(rows)) stop(sprintf("jaba: every row of the prior of `%s` must read the integrated variable", b$var), call. = FALSE)
    for (q in seq_len(nrow(setup$nodes))) {
      pr <- prior_beta_part(cm, b, set_node(setup, values, q))
      wq <- numeric(b$n_elem)
      wq[cm$elem_of_row[[k]]] <- weights[rows, q]
      part$a <- part$a + wq * (pr$a - 1)
      part$b <- part$b + wq * (pr$b - 1)
    }
  } else if (setup$use_prior) {
    pr <- prior_beta_part(cm, b, values)
    part$a <- part$a + pr$a - 1
    part$b <- part$b + pr$b - 1
  }
  has_prior <- setup$use_prior || (b$prior_decl %in% setup$weighted_decls)
  old_x <- values[[b$var]]
  lo_edge <- if (has_prior) 1e-12 else 0
  hi_edge <- if (has_prior) 1 - 1e-12 else 1
  cand <- ifelse(part$a > 0 & part$b > 0, part$a / (part$a + part$b),
    ifelse(part$a <= 0 & part$b > 0, lo_edge,
      ifelse(part$b <= 0 & part$a > 0, hi_edge, old_x)))
  q_val <- \(p) weighted_ll(part$a, log(p)) + weighted_ll(part$b, log(1 - p))
  ok <- is.finite(cand) & cand >= 0 & cand <= 1 & is.finite(q_val(cand)) & (q_val(cand) >= q_val(old_x))
  values[[b$var]][] <- ifelse(ok, cand, old_x)
  values
}

# ---- CM 步：多變量常態與共變數矩陣 ------------------------------------------------

# 多變量常態參數（沒有積分時的事後眾數）：和 cm_normal() 同樣的二次下界，每個單位解 Q x = b
cm_mvnormal <- function(cm, setup, b, values, weights) {
  parts <- function(child) {
    on_latent <- child$decl %in% setup$weighted_decls
    n_q <- if (on_latent) nrow(setup$nodes) else 1
    total <- NULL
    for (q in seq_len(n_q)) {
      values_q <- values
      w <- 1
      if (on_latent) {
        values_q <- set_node(setup, values_q, q)
        w <- node_weight(setup, weights, child$decl, q)
      }
      p <- child_mvn_part(cm, b, child, values_q, expected_aug(cm, child$decl, values_q), weight = w)
      total <- if (is.null(total)) p else list(Q = total$Q + p$Q, num = total$num + p$num)
    }
    total
  }
  part <- mvn_conditional(cm, b, values, NULL, with_prior = setup$use_prior, part_fun = parts)
  x <- t(vapply(seq_len(b$n_units), \(i) {
    out <- tryCatch(solve(part$Q[, , i], part$num[i, ]), error = function(e) rep(NA_real_, b$dim))
    if (any(!is.finite(out))) values[[b$var]][b$unit_elems[i, ]] else out
  }, numeric(b$dim)))
  values[[b$var]][as.vector(b$unit_elems)] <- as.vector(matrix(x, b$n_units))
  values
}

# 共變數矩陣的眾數。逆 Wishart：scale / (df + p + 1)（ml：S / n）。
# Wishart（精確度）：(df - p - 1) scale（ml：n S^-1）
# 積分變數的先驗宣告是子宣告時（ECM 估 Phi），S 與 n 用節點權重取期望
cm_mat <- function(cm, setup, b, values, weights) {
  part <- expected_parts(cm, setup, b, values, weights, child_mat_part)
  if (is.null(part)) return(values)
  S <- part$S
  n <- part$n
  a <- mat_prior(cm, b$prior_decl, values)
  p <- b$dim
  x <- tryCatch({
    if (b$update == "invwishart") {
      if (setup$use_prior) (a$scale + S) / (a$df + n + p + 1) else S / n
    } else {
      if (setup$use_prior) (a$df + n - p - 1) * solve(solve(a$scale) + S) else n * solve(S)
    }
  }, error = function(e) matrix(NA_real_, p, p))
  ok <- all(is.finite(x)) && all(eigen((x + t(x)) / 2, symmetric = TRUE, only.values = TRUE)$values > 0)
  if (ok) values[[b$var]][] <- x
  values
}

# ---- CM 步：其他區塊（逐元素牛頓法，只接受上升的步） -------------------------------

# 先驗對區塊（或單位）期望目標的貢獻：若先驗本身讀到積分變數（如 EMVS），ML/MAP 都要對節點權重取期望
expected_prior_target <- function(cm, setup, k, values, weights, group, n_out) {
  if (k %in% setup$weighted_decls) {
    out <- numeric(n_out)
    rows <- !is.na(group)
    for (q in seq_len(nrow(setup$nodes))) {
      vq <- set_node(setup, values, q)
      w <- node_weight(setup, weights, k, q)[rows]
      ll <- decl_loglik(cm, k, vq)[rows]
      out <- out + sum_by(weighted_ll(w, ll), group[rows], n_out)
    }
    return(out)
  }
  if (!setup$use_prior) return(numeric(n_out))
  rows <- !is.na(group)
  sum_by(decl_loglik(cm, k, values)[rows], group[rows], n_out)
}

expected_group_prior <- function(cm, setup, g, values, weights) {
  out <- group_order(cm, g, values)
  for (i in seq_along(g$vars)) {
    k <- g$blocks[[i]]$prior_decl
    out <- out + expected_prior_target(cm, setup, k, values, weights, g$unit[[i]][cm$elem_of_row[[k]]], g$n_unit)
  }
  out
}

# 區塊每個元素的期望目標（積分變數的子宣告用節點權重平均）
expected_block_target <- function(cm, setup, b, values, weights) {
  out <- order_penalty(cm, b, values[[b$var]]) +
    expected_prior_target(cm, setup, b$prior_decl, values, weights, cm$elem_of_row[[b$prior_decl]], b$n_elem)
  for (child in b$children) {
    if (child$decl %in% setup$weighted_decls && !isTRUE(child$dynamic)) {
      ch <- child_at(cm, child, values)
      rows <- !is.na(ch$elem)
      wl <- affine_loglik(cm, setup, child$decl, values, latent_elem(setup, child$decl), W = weights)
      if (!is.null(wl)) {
        out <- out + sum_by(wl[rows], ch$elem[rows], b$n_elem)
        next
      }
    }
    if (child$decl %in% setup$weighted_decls) {
      for (q in seq_len(nrow(setup$nodes))) {
        values_q <- values
        values_q <- set_node(setup, values_q, q)
        ch <- child_at(cm, child, values_q)
        rows <- !is.na(ch$elem)
        w <- node_weight(setup, weights, child$decl, q)[rows]
        ll <- decl_loglik(cm, child$decl, values_q)[rows]
        out <- out + sum_by(weighted_ll(w, ll), ch$elem[rows], b$n_elem)
      }
    } else {
      ch <- child_at(cm, child, values)
      rows <- !is.na(ch$elem)
      ll <- decl_loglik(cm, child$decl, values)[rows]
      out <- out + sum_by(ll, ch$elem[rows], b$n_elem)
    }
  }
  out
}

# 權重乘上對數概似。權重是 0 的節點不算：機率在數值上到了 0 或 1 時那裡的對數概似是 -Inf，
# 0 * -Inf 是 NaN，整個區塊的期望值就壞了（CM 步完全不動，卻看起來像收斂）
weighted_ll <- function(w, ll) {
  out <- w * ll
  if (anyNA(out)) out[w == 0] <- 0
  out
}

# 期望值算不出來的區塊不會更新。只警告一次，不要讓它看起來像收斂
warn_not_number <- function(cm, v, f, setup = NULL) {
  if (isTRUE(setup$trial_env$active)) return(invisible())
  key <- paste0("nan_", v)
  if (!anyNA(f) || is.null(cm$memo) || !is.null(cm$memo[[key]])) return(invisible())
  cm$memo[[key]] <- TRUE
  warning(sprintf("jaba: the expected log likelihood of `%s` is not a number at the current values; these elements are not updated", v),
    call. = FALSE)
}

cm_newton <- function(cm, setup, b, values, weights, n_steps = 10, h = 1e-4) {
  if (!is.null(b$unit)) return(cm_newton_unit(cm, setup, b, values, weights, min(n_steps, 3), h))
  f <- function(u) {
    values[[b$var]][] <- from_free(u, b$support)
    expected_block_target(cm, setup, b, values, weights)
  }
  u <- to_free(values[[b$var]], b$support)
  f0 <- f(u)
  warn_not_number(cm, b$var, f0, setup)
  for (s in seq_len(n_steps)) {
    f_plus <- f(u + h)
    f_minus <- f(u - h)
    grad <- (f_plus - f_minus) / (2 * h)
    hess <- (f_plus - 2 * f0 + f_minus) / h^2
    step <- ifelse(hess < 0, -grad / hess, 0.1 * sign(grad)) * (b$free %||% 1)
    step[!is.finite(step)] <- 0
    for (halving in 1:20) {
      f_new <- f(u + step)
      better <- is.finite(f_new) & f_new >= f0
      u[better] <- u[better] + step[better]
      f0[better] <- f_new[better]
      step[better] <- 0
      if (all(step == 0)) break
      step <- step / 2
    }
  }
  values[[b$var]][] <- from_free(u, b$support)
  values
}

#' @export
print.jaba_cond_ecm <- function(x, ...) {
  cat(sprintf("jaba ECM (%s): %d iterations, converged = %s, objective = %.6f\n",
    x$prior, x$iterations, x$converged, utils::tail(x$objective, 1)))
  if (isTRUE(x$accelerate)) {
    cat(sprintf("SQUAREM: %d ECM steps, %d of %d extrapolations accepted\n",
      x$n_steps, x$n_accepted, x$iterations - 1L))
  }
  if (!is.null(x$n_patterns)) cat(sprintf("E-step on %d %s of %d persons\n", x$n_patterns,
    if (isTRUE(x$collapse$setup$by_score)) "classes (same items, prior and total score)" else "response patterns", nrow(x$weights)))
  if (length(x$drifting) > 0) {
    cat(sprintf("Still moving at a steady pace: %s\n", paste(utils::head(x$drifting, 8), collapse = ", ")))
    cat("The ML estimate is probably on the boundary: use a weak prior (prior = \"map\"),\n")
    cat("or bound it (bounds = list(<variable> = c(lower, upper))) so the other parameters converge.\n")
  }
  if (length(x$at_bounds) > 0) {
    cat(sprintf("On a bound: %s\n", paste(utils::head(x$at_bounds, 8), collapse = ", ")))
  }
  if (isTRUE(x$identical_classes)) {
    cat("The classes are identical (the symmetric point, not a maximum): give `init` with different values per class.\n")
  }
  if (length(x$same_classes) > 0) {
    cat(sprintf("Classes %s have the same parameters: give `init` with different values for them, or use fewer classes.\n",
      show_class_groups(x$same_classes)))
  }
  tb <- setdiff(x$toward_boundary, x$at_bounds)
  if (length(tb) > 0) {
    cat(sprintf("Moved toward the boundary by line search (ML at infinity): %s\n", paste(utils::head(tb, 8), collapse = ", ")))
  }
  invisible(x)
}


# 沒收斂時，最後 20 次迭代在無界尺度上一直往同一方向移動、而且步伐沒有等比縮小的元素。
# 線性收斂時步伐會等比縮小。步伐幾乎不縮小，通常是 ML 解落在邊界（例如某題的猜測機率趨近 0），
# EM 在邊界附近是次線性收斂，加一個弱先驗（prior = "map"）就會離開邊界
drifting_elements <- function(blocks, history) {
  if (length(history) < 21) return(character())
  U <- do.call(cbind, history)
  steps <- U[, -1, drop = FALSE] - U[, -ncol(U), drop = FALSE]
  monotone <- apply(steps, 1, \(x) all(x > 0) || all(x < 0))
  first <- abs(rowSums(steps[, 1:10, drop = FALSE]))
  last <- abs(rowSums(steps[, 11:20, drop = FALSE]))
  total <- first + last
  keep <- monotone & last >= 0.8 * first & total >= 0.1 * max(total) & total > 1e-6 & is.finite(total)
  nm <- unlist(lapply(blocks, \(b) elem_names(b$var, block_n_free(b))))
  unname(nm[keep][order(-total[keep])])
}


# bounds：使用者給的盒狀限制，和區塊原本的支撐取交集（CM 步本來就依支撐夾值）
apply_bounds <- function(plan, bounds, values) {
  if (is.null(bounds)) return(plan)
  for (v in names(bounds)) {
    b <- plan[[v]]
    if (is.null(b)) stop(sprintf("jaba: bounds names `%s`, which is not an estimated variable", v), call. = FALSE)
    if (!b$update %in% c("normal", "mh")) {
      stop(sprintf("jaba: bounds are available for normal and MH blocks; `%s` is a %s block", v, b$update),
        call. = FALSE)
    }
    r <- bounds[[v]]
    if (length(r) != 2 || !(r[1] < r[2])) stop(sprintf("jaba: bounds$%s must be c(lower, upper)", v), call. = FALSE)
    x <- values[[v]]
    if (any(x <= r[1] | x >= r[2])) {
      stop(sprintf("jaba: starting values of `%s` must lie strictly inside its bounds", v), call. = FALSE)
    }
    b$support <- c(max(b$support[1], r[1]), min(b$support[2], r[2]))
    b$bounded <- TRUE
    plan[[v]] <- b
  }
  plan
}

elements_at_bounds <- function(blocks, values) {
  out <- character()
  for (b in blocks) {
    if (!isTRUE(b$bounded)) next
    x <- values[[b$var]]
    hit <- abs(x - b$support[1]) < 1e-10 | abs(x - b$support[2]) < 1e-10
    out <- c(out, elem_names(b$var, length(x))[hit])
  }
  out
}


# 有範圍的區塊裡一直往邊界漂移的元素，直接設到漂移方向那一側的範圍（外插到極限）。
# 只有目標函數沒有下降時才接受，所以仍是 GEM，單調性不變
jump_to_bounds <- function(blocks, state, history, evaluate) {
  if (!any(vapply(blocks, \(b) isTRUE(b$bounded), logical(1)))) return(NULL)
  drift <- drifting_elements(blocks, history)
  if (length(drift) == 0) return(NULL)
  U <- do.call(cbind, history)
  direction <- sign(U[, ncol(U)] - U[, ncol(U) - 1])
  values <- state$values
  pos <- 0
  moved <- FALSE
  for (b in blocks) {
    n <- block_n_free(b)
    if (isTRUE(b$bounded)) {
      nm <- elem_names(b$var, n)
      hit <- which(nm %in% drift)
      for (e in hit) {
        values[[b$var]][e] <- if (direction[pos + e] < 0) b$support[1] else b$support[2]
        moved <- TRUE
      }
    }
    pos <- pos + n
  }
  if (!moved) return(NULL)
  new <- evaluate(values)
  if (is.finite(new$objective) && new$objective >= state$objective) new else NULL
}


# ECME 式的步驟：EM 在漂移方向上只會慢慢爬（似然差距約以 1/k 縮小）。
# 在漂移元素構成的子空間，對觀察資料目標函數本身取牛頓方向（數值梯度與 Hessian），
# 再沿這個方向做步長加倍的線搜尋：指數尾巴上每加倍一次差距就縮小一截，幾次求值就走完。
# 只接受目標函數上升的結果，所以仍是 GEM，單調性不變。
newton_on_drift <- function(blocks, state, history, evaluate, h = 1e-2, max_double = 12) {
  drift <- drifting_elements(blocks, history)
  if (length(drift) == 0) return(NULL)
  nm <- unlist(lapply(blocks, \(b) elem_names(b$var, block_n_free(b))))
  u0 <- ecm_pack(blocks, state$values)
  idx <- match(drift, nm)
  idx <- idx[is.finite(u0[idx])]
  k <- length(idx)
  if (k == 0) return(NULL)
  f <- function(x) {
    u <- u0
    u[idx] <- x
    s <- evaluate(ecm_unpack(blocks, u, state$values))
    if (!is.finite(s$objective)) s$objective <- -Inf
    s
  }
  x0 <- u0[idx]
  f0 <- state$objective
  E <- diag(h, k)
  fp <- vapply(seq_len(k), \(j) f(x0 + E[, j])$objective, numeric(1))
  fm <- vapply(seq_len(k), \(j) f(x0 - E[, j])$objective, numeric(1))
  if (!all(is.finite(c(fp, fm)))) return(NULL)
  g <- (fp - fm) / (2 * h)
  H <- diag((fp - 2 * f0 + fm) / h^2, k)
  for (i in seq_len(k - 1)) for (j in (i + 1):k) {
    H[i, j] <- H[j, i] <- (f(x0 + E[, i] + E[, j])$objective - f(x0 + E[, i] - E[, j])$objective -
      f(x0 - E[, i] + E[, j])$objective + f(x0 - E[, i] - E[, j])$objective) / (4 * h^2)
  }
  ev <- eigen(-(H + t(H)) / 2, symmetric = TRUE)
  # 負定才用牛頓方向；曲率太小或不對的方向用梯度方向補上，再以曲率尺度化
  lam <- pmax(ev$values, 1e-8 * max(abs(ev$values), 1e-8))
  d <- drop(ev$vectors %*% (crossprod(ev$vectors, g) / lam))
  if (!all(is.finite(d)) || sum(d * g) <= 0) d <- g
  best <- NULL
  best_f <- f0
  step <- 1
  for (r in seq_len(max_double)) {
    s <- f(x0 + step * d)
    if (s$objective > best_f) {
      best <- s
      best_f <- s$objective
      step <- step * 2
    } else {
      break
    }
  }
  if (is.null(best)) {
    step <- 0.5
    for (r in 1:10) {
      s <- f(x0 + step * d)
      if (s$objective > f0) return(s)
      step <- step / 2
    }
  }
  best
}


# 單位區塊的期望目標（每個單位一個值）。有一次求值所有節點的路徑時用它
expected_unit_target <- function(cm, setup, b, values, weights) {
  out <- order_penalty(cm, b, values[[b$var]]) +
    expected_prior_target(cm, setup, b$prior_decl, values, weights, b$unit[cm$elem_of_row[[b$prior_decl]]], b$n_unit)
  out + expected_children_target(cm, setup, b, values, weights)
}

# 上面的子宣告部分
expected_children_target <- function(cm, setup, b, values, weights) {
  out <- numeric(b$n_unit)
  for (ch in b$children) {
    rows <- !is.na(ch$unit_row)
    if (ch$decl %in% setup$weighted_decls) {
      le <- latent_elem(setup, ch$decl)[rows]
      wl <- affine_loglik(cm, setup, ch$decl, values, latent_elem(setup, ch$decl), W = weights)
      if (!is.null(wl)) {
        out <- out + sum_by(wl[rows], ch$unit_row[rows], b$n_unit)
        next
      }
      ll <- if (!is.null(stacked_of(setup))) decl_loglik_nodes(cm, setup, ch$decl, values, stacked_of(setup))
      if (!is.null(ll)) {
        wl <- weighted_ll(weights[le, , drop = FALSE], freq_rows(setup, ch$decl, ll)[rows, , drop = FALSE])
        out <- out + sum_by(rowSums(wl), ch$unit_row[rows], b$n_unit)
      } else {
        for (q in seq_len(nrow(setup$nodes))) {
          values_q <- set_node(setup, values, q)
          ll <- freq_rows(setup, ch$decl, decl_loglik(cm, ch$decl, values_q))[rows]
          out <- out + sum_by(weighted_ll(weights[le, q], ll), ch$unit_row[rows], b$n_unit)
        }
      }
    } else {
      out <- out + sum_by(decl_loglik(cm, ch$decl, values)[rows], ch$unit_row[rows], b$n_unit)
    }
  }
  out
}

# 一組區塊（共用單位）每個單位的期望目標：各區塊的先驗加上子宣告（只算一次）
expected_group_target <- function(cm, setup, g, values, u, weights) {
  values <- group_set(g, values, u)
  out <- expected_group_prior(cm, setup, g, values, weights)
  for (i in seq_along(g$decls)) {
    b <- list(var = g$vars[1], n_unit = g$n_unit, children = list(list(decl = g$decls[i], unit_row = g$rows[[i]])))
    out <- out + expected_children_target(cm, setup, b, values, weights)
  }
  out
}

# 子宣告都是類別概似（部分給分、名目 logit、GRM）時的牛頓 CM 步：期望值、梯度、Hessian 走過資料一次算完，
# 試走一步再走一次。Hessian 每次都是新的，不必沿用舊的。不適用時回傳 NULL
cm_newton_fused <- function(cm, setup, g, values, weights, n_steps = 1, h = 1e-6) {
  weighted <- g$decls %in% setup$weighted_decls
  if (!all(weighted) || !all(vapply(g$decls, \(k) has_score(cm, k), logical(1)))) return(NULL)
  D <- g$D
  bump <- lapply(seq_len(D), \(k) g$tab$pos == k)
  has_prior <- setup$use_prior || any(vapply(g$blocks, \(b) b$prior_decl %in% setup$weighted_decls, logical(1)))
  own <- function(values) expected_group_prior(cm, setup, g, values, weights)
  score <- function(u, moves = TRUE) {
    base <- group_set(g, values, u)
    moved <- if (moves) lapply(bump, \(b) group_set(g, values, u + h * b)) else list()
    out <- 0
    for (i in seq_along(g$decls)) {
      k <- g$decls[i]
      s <- affine_score(cm, setup, k, base, moved, h, latent_elem(setup, k), weights, g$rows[[i]], g$n_unit, moves)
      if (is.null(s)) return(NULL)
      out <- out + s
    }
    out[, 1] <- out[, 1] + own(base)
    out
  }
  at <- cbind(g$tab$unit, g$tab$pos)
  u <- group_free(g, values)
  low <- which(lower.tri(diag(D), TRUE), arr.ind = TRUE)
  low <- low[order(low[, 1], low[, 2]), , drop = FALSE]
  for (s in seq_len(n_steps)) {
    now <- score(u)
    if (is.null(now)) return(NULL)
    f0 <- now[, 1]
    G <- now[, 1 + seq_len(D), drop = FALSE]
    H <- array(0, c(g$n_unit, D, D))
    for (r in seq_len(nrow(low))) H[, low[r, 1], low[r, 2]] <- H[, low[r, 2], low[r, 1]] <- now[, 1 + D + r]
    if (has_prior) {
      # 先驗的導數只有參數那麼多個元素，用差分
      h2 <- 1e-3
      f <- function(u) expected_group_prior(cm, setup, g, group_set(g, values, u), weights)
      p0 <- f(u)
      plus <- lapply(bump, \(b) f(u + h2 * b))
      for (i in seq_len(D)) {
        minus <- f(u - h2 * bump[[i]])
        d1 <- (plus[[i]] - minus) / (2 * h2)
        d2 <- -(plus[[i]] - 2 * p0 + minus) / h2^2
        G[, i] <- G[, i] + ifelse(is.finite(d1), d1, 0)
        H[, i, i] <- H[, i, i] + ifelse(is.finite(d2), d2, 0)
      }
    }
    G[!is.finite(G)] <- 0
    L <- curvature_chol(g, H)
    step <- solve_upper(L, solve_lower(L, G))
    # 預期的增量比捨入誤差還小的單位已經到頂，不用再試
    left <- rowSums(step * G) > 1e-14 * (1 + abs(f0))
    left[is.na(left)] <- FALSE
    step <- step[at]
    step[!is.finite(step) | !left[g$tab$unit]] <- 0
    for (halving in 1:20) {
      if (!any(left)) break
      sc <- score(u + step, FALSE)
      if (is.null(sc)) {
        step <- step / 2
        next
      }
      f_new <- sc[, 1]
      take <- left & is.finite(f_new) & f_new >= f0
      m <- take[g$tab$unit]
      u[m] <- u[m] + step[m]
      left <- left & !take
      step[m] <- 0
      step <- step / 2
    }
  }
  group_set(g, values, u)
}


# 一組區塊的 CM 步：每個單位對自己的所有元素走聯合牛頓步，只接受上升的步。
# 梯度用中央差分（2 D 次求值，順便得到對角的二階差分）。非對角的二階差分要再 D (D - 1) / 2 次，
# 所以 Hessian 存在 cache 裡，前三次每次更新，之後每 5 次更新一次（弦牛頓法）。
# 不管 Hessian 新舊，梯度都是目前的，而且步要讓期望目標上升，所以固定點與單調性不變
cm_newton_group <- function(cm, setup, g, values, weights, cache, n_steps = 1, h = 1e-4) {
  fused <- cm_newton_fused(cm, setup, g, values, weights, n_steps)
  if (!is.null(fused)) return(fused)
  key <- paste(g$vars, collapse = "+")
  D <- g$D
  u <- group_free(g, values)
  f <- function(u) expected_group_target(cm, setup, g, values, u, weights)
  at <- cbind(g$tab$unit, g$tab$pos)
  f0 <- f(u)
  for (s in seq_len(n_steps)) {
    old <- cache[[key]]
    n <- (old$n %||% 0) + 1
    G <- matrix(0, g$n_unit, D)
    fresh <- n <= 3 || n %% 5 == 0
    H <- if (fresh) array(0, c(g$n_unit, D, D)) else old$H
    # 二階差分的步長大一點，捨入誤差才小
    h2 <- 1e-3
    bump <- lapply(seq_len(D), \(k) g$tab$pos == k)
    if (fresh) plus <- lapply(bump, \(b) f(u + h2 * b))
    for (k in seq_len(D)) {
      hk <- if (fresh) h2 else h
      f_plus <- if (fresh) plus[[k]] else f(u + hk * bump[[k]])
      f_minus <- f(u - hk * bump[[k]])
      G[, k] <- (f_plus - f_minus) / (2 * hk)
      if (fresh) H[, k, k] <- -(f_plus - 2 * f0 + f_minus) / hk^2
    }
    if (fresh) {
      for (i in seq_len(D)) for (j in seq_len(i - 1)) {
        H[, i, j] <- H[, j, i] <- -(f(u + h2 * (bump[[i]] + bump[[j]])) - plus[[i]] - plus[[j]] + f0) / h2^2
      }
    }
    G[!is.finite(G)] <- 0
    L <- if (fresh) curvature_chol(g, H) else old$L
    if (!isTRUE(setup$trial_env$active)) cache[[key]] <- list(n = n, H = H, L = L)
    step <- solve_upper(L, solve_lower(L, G))[at]
    step[!is.finite(step)] <- 0
    left <- rep(TRUE, g$n_unit)
    for (halving in 1:20) {
      f_new <- f(u + step)
      take <- left & is.finite(f_new) & f_new >= f0
      m <- take[g$tab$unit]
      u[m] <- u[m] + step[m]
      f0[take] <- f_new[take]
      left <- left & !take
      step[m] <- 0
      if (!any(left)) break
      step <- step / 2
    }
  }
  group_set(g, values, u)
}

# 單位區塊的 CM 步：逐座標（每個單位的第 h 個元素）一維牛頓，只接受上升
cm_newton_unit <- function(cm, setup, b, values, weights, n_steps, h) {
  u <- to_free(values[[b$var]], b$support)
  f <- function(u) {
    values[[b$var]][] <- from_free(u, b$support)
    expected_unit_target(cm, setup, b, values, weights)
  }
  f0 <- f(u)
  for (s in seq_len(n_steps)) {
    for (p in seq_len(max(b$pos))) {
      sel <- b$pos == p & (b$free %||% TRUE)
      if (!any(sel)) next
      e <- which(sel)
      un <- b$unit[e]
      d <- numeric(length(u))
      d[e] <- h
      f_plus <- f(u + d)[un]
      f_minus <- f(u - d)[un]
      grad <- (f_plus - f_minus) / (2 * h)
      hess <- (f_plus - 2 * f0[un] + f_minus) / h^2
      step <- numeric(length(u))
      step[e] <- ifelse(hess < 0, -grad / hess, 0.1 * sign(grad))
      step[!is.finite(step)] <- 0
      for (halving in 1:20) {
        f_new <- f(u + step)
        better <- is.finite(f_new) & f_new >= f0
        moved <- sel & better[b$unit]
        u[moved] <- u[moved] + step[moved]
        upd <- better & tabulate(b$unit[sel & step != 0], b$n_unit) > 0
        f0[upd] <- f_new[upd]
        step[moved] <- 0
        if (all(step == 0)) break
        step <- step / 2
      }
    }
  }
  values[[b$var]][] <- from_free(u, b$support)
  values
}
