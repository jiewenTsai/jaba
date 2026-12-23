# 仿 luz 的介面：步驟、ctx、回呼 ------------------------------------------------------
#
# luz 把訓練迴圈固定下來，使用者只換其中一步（step）或在固定的時間點掛回呼（callback），
# 兩者都從 ctx 讀寫目前的狀態。這裡照同樣的分工：
#   cond_setup()  把計畫變成一串有名字的步驟（Gibbs 的一次掃描，或 ECM 的一輪）
#   set_step()    用自己寫的函數換掉其中一步；add_step() 多加一步
#   cond_fit()    跑固定的迴圈，在固定的時間點呼叫回呼
# 內建的步驟就是 cond_gibbs() 與 cond_ecm() 跑的那些（R/gibbs.R 的 gibbs_steps()、R/ecm.R 的 ecm_steps()），
# 所以沒有換步驟、沒有回呼時，cond_fit() 和它們的結果完全相同。

#' Set up a fit as a list of named steps
#'
#' [cond_gibbs()] and [cond_ecm()] run a fixed loop over steps that the plan
#' decides. `cond_setup()` shows these steps and lets you change them, in the
#' way `luz::setup()` and `luz::fit()` split a training loop:
#'
#' * `print()` lists the steps of one Gibbs sweep, or of one ECM pass, in the
#'   order they run, with the conditional each one draws from or maximizes;
#' * [set_step()] replaces the step of a block with your own function, and
#'   [add_step()] adds one;
#' * [cond_fit()] runs the loop and calls your callbacks ([cond_callback()])
#'   at fixed points.
#'
#' Without your own steps and callbacks, `cond_fit()` gives exactly what
#' `cond_gibbs()` or `cond_ecm()` gives with the same seed.
#'
#' @param cm A `jaba_cond` object from [cond_model()].
#' @param method `"gibbs"` or `"ecm"`.
#' @param plan A plan from [cond_plan()].
#' @param ... Settings of the method: any argument of [cond_gibbs()]
#'   (`init`, `monitor`, `rng`, `mh`, `moves`) or of [cond_ecm()] (`prior`,
#'   `n_nodes`, `tol`, `init`, `accelerate`, `adaptive`, `max_phases`,
#'   `bounds`, `newton`, `cm_steps`, `collapse`, `saddle`). The number of
#'   iterations goes to [cond_fit()].
#' @return An object of class `jaba_cond_setup`.
#' @examples
#' \dontrun{
#' cm <- cond_model(model, data)
#' s <- cond_setup(cm, "gibbs")
#' s                                   # the steps of one sweep
#' fit <- cond_fit(s, n_iter = 2000, n_burn = 1000)
#'
#' # your own draw of b, a random walk on its full conditional
#' my_b <- function(ctx) {
#'   old <- ctx$values
#'   new <- old
#'   new$b <- old$b + rnorm(length(old$b), 0, 0.3)
#'   ok <- log(runif(length(old$b))) <
#'     cond_log_conditional(ctx, "b", new) - cond_log_conditional(ctx, "b", old)
#'   ctx$values$b[ok] <- new$b[ok]
#' }
#' s2 <- set_step(s, "b", my_b)
#' cond_geweke(s2)                     # is the sweep still correct?
#' }
#' @export
cond_setup <- function(cm, method = c("gibbs", "ecm"), plan = cond_plan(cm), ...) {
  method <- match.arg(method)
  if (!inherits(cm, "jaba_cond")) stop("jaba.cond: `cm` must come from cond_model()", call. = FALSE)
  options <- list(...)
  engine <- if (method == "gibbs") cond_gibbs else cond_ecm
  allowed <- setdiff(names(formals(engine)), c("cm", "plan", "n_iter", "n_burn", "max_iter"))
  bad <- setdiff(names(options), allowed)
  if (length(bad) > 0 || (length(options) > 0 && is.null(names(options)))) {
    stop(sprintf("jaba.cond: unknown setting for method \"%s\": %s (available: %s)", method,
      paste(if (length(bad) > 0) bad else "<unnamed>", collapse = ", "), paste(allowed, collapse = ", ")), call. = FALSE)
  }
  structure(list(cm = cm, plan = plan, method = method, options = options, custom = list()), class = "jaba_cond_setup")
}

#' Replace or add a step
#'
#' `set_step()` puts your function in place of the built-in step of one or
#' more blocks. `add_step()` adds a step and keeps the built-in ones.
#'
#' Your function gets one argument, the context `ctx` (an environment), reads
#' the current state from `ctx$values` (a named list with every variable of
#' the model, the data included) and writes the new values back, as in
#' `ctx$values$b <- ...`. What it returns is ignored. Also in `ctx`:
#'
#' * `ctx$data`: the data and constants given to [cond_model()] (an environment);
#' * `ctx$cm`, `ctx$plan`, `ctx$method`, `ctx$iter`, `ctx$step`;
#' * Gibbs: `ctx$burn` (`TRUE` during burn-in), `ctx$n_iter`, `ctx$n_burn`;
#' * ECM: `ctx$weights` (posterior weights, one row per element of the
#'   quadrature variable, one column per node), `ctx$nodes` (the nodes, one
#'   column per dimension), `ctx$latent`, `ctx$objective`;
#' * `ctx$log(name, value)` stores a value, returned in `fit$records`;
#' * `ctx$stop <- TRUE` ends the fit after this iteration.
#'
#' What makes a step correct:
#'
#' * Gibbs: the step must leave the full conditional of its variables, given
#'   everything else in `ctx$values`, unchanged (an exact draw, or a
#'   Metropolis–Hastings step). Your steps run before the augmentation
#'   variables are drawn and do not see them, like the built-in MH steps.
#'   Check the whole sweep with `cond_geweke(setup)`.
#' * ECM: the step should not lower the expected complete-data log
#'   likelihood given `ctx$weights`. Check the fit with [cond_check_ecm()].
#'   With your own CM steps persons are not merged (`collapse`) and the grid
#'   is fixed, because your code reads the data as you gave it.
#'
#' @param object A `jaba_cond_setup` from [cond_setup()].
#' @param name Name of the step. For `set_step()` by default also the block
#'   it replaces.
#' @param run A function of `ctx`.
#' @param replaces The blocks (variables) whose built-in steps are dropped.
#' @param about One line that says what the step does (shown by `print()`).
#' @return The changed setup.
#' @export
set_step <- function(object, name, run, replaces = name, about = "your own step") {
  check_setup(object)
  if (!is.function(run) || length(formals(run)) < 1) stop("jaba.cond: `run` must be a function of `ctx`", call. = FALSE)
  if (!is.character(name) || length(name) != 1) stop("jaba.cond: `name` must be one string", call. = FALSE)
  bad <- setdiff(replaces, names(object$plan))
  if (length(bad) > 0) {
    stop(sprintf("jaba.cond: no block named %s; the blocks are: %s", paste(bad, collapse = ", "),
      paste(names(object$plan), collapse = ", ")), call. = FALSE)
  }
  object$custom[[name]] <- list(name = name, run = run, replaces = as.character(replaces), about = about)
  object
}

#' @rdname set_step
#' @export
add_step <- function(object, name, run, about = "your own step") {
  set_step(object, name, run, replaces = character(), about = about)
}

check_setup <- function(object) {
  if (!inherits(object, "jaba_cond_setup")) stop("jaba.cond: `object` must come from cond_setup()", call. = FALSE)
}

#' Run the steps of a setup
#'
#' The loop is fixed. One iteration is one Gibbs sweep, or one ECM pass (the
#' CM steps, then the E step with the objective). Callbacks are called at
#' `on_fit_begin`, then in every iteration at `on_iter_begin`, around every
#' step at `on_step_begin` and `on_step_end`, at `on_iter_end`, and last at
#' `on_fit_end` (where `ctx$fit` holds the result).
#'
#' With `accelerate = TRUE` (the default of [cond_ecm()]) SQUAREM also runs
#' passes from extrapolated values, so the objective seen by a callback can
#' go down between passes. Use `accelerate = FALSE` in [cond_setup()] to
#' watch plain ECM. Two things are not passes and are not shown to
#' callbacks: the fit on the model with free locations that [cond_ecm()]
#' runs first for `prior = "ml"`, and the jump along drifting elements every
#' 25 iterations (`newton = TRUE`). The check for a saddle point at the end
#' (`saddle` in [cond_ecm()]) runs ECM again, so it is left out when there
#' are steps of your own or callbacks.
#'
#' @param object A `jaba_cond_setup` from [cond_setup()], or rules from
#'   [cond_rules()]. Rules are run as the program [cond_code()] writes for
#'   them (plain R, without callbacks); the result also has `code` and
#'   `rules`. Built-in rules on an unchanged graph that [cond_gibbs()] or
#'   [cond_ecm()] already implement are run by those functions.
#' @param n_iter Gibbs: number of kept sweeps (default 2000). ECM: the
#'   largest number of iterations (default 1000).
#' @param n_burn Gibbs: number of burn-in sweeps (default 1000).
#' @param callbacks A callback from [cond_callback()] or a list of them.
#' @return What [cond_gibbs()] or [cond_ecm()] returns, with `records` (the
#'   values stored by `ctx$log()`) when there are callbacks or own steps.
#' @export
cond_fit <- function(object, n_iter = NULL, n_burn = NULL, callbacks = list()) {
  if (inherits(object, "jaba_cond_messages")) {
    stop("jaba.cond: a graph needs rules to be run: cond_fit(cond_rules(g, \"gibbs\")), or \"em\", \"ecm\"", call. = FALSE)
  }
  if (inherits(object, "jaba_cond_rules")) {
    if (!requireNamespace("jaba.code", quietly = TRUE)) {
      stop("jaba.cond: install 'jaba.code' to run message graphs or rules", call. = FALSE)
    }
    if (length(callbacks) > 0) stop("jaba.cond: callbacks are not available for rules; the program is in `fit$code`", call. = FALSE)
    kind <- jaba.code::code_rules_kind(object)
    if (!is.null(jaba.code::code_graph_engine(object, if (kind == "sampler") "gibbs" else "ecm"))) {
      if (kind == "sampler") return(cond_gibbs(object, n_iter = n_iter %||% 2000, n_burn = n_burn %||% 1000))
      return(cond_ecm(object, max_iter = n_iter %||% 1000))
    }
    return(jaba.code::code_graph_fit(object, NULL, n_iter = n_iter, n_burn = n_burn))
  }
  check_setup(object)
  if (inherits(callbacks, "jaba_cond_callback")) callbacks <- list(callbacks)
  if (!all(vapply(callbacks, inherits, logical(1), "jaba_cond_callback"))) {
    stop("jaba.cond: `callbacks` must come from cond_callback()", call. = FALSE)
  }
  cm <- object$cm
  o <- object$options
  if (object$method == "gibbs" && isTRUE(o$collapse)) {
    if (length(object$custom) > 0 || length(callbacks) > 0) {
      stop("jaba.cond: steps and callbacks are not available with collapse = TRUE", call. = FALSE)
    }
    return(gibbs_grid(cm, object$plan, n_iter %||% 2000, n_burn %||% 1000, o$monitor, o$n_nodes,
      n_weights = o$n_weights, init = o$init))
  }
  if (object$method == "gibbs") {
    return(gibbs_run(cm, object$plan, n_iter %||% 2000, n_burn %||% 1000, o$init %||% cm$values,
      o$monitor %||% setdiff(cm$est_vars, cm$cml$excluded), match.arg(o$rng %||% "stream", c("stream", "r")),
      match.arg(o$mh %||% "newton", c("newton", "rw")), o$moves %||% TRUE, object$custom, callbacks))
  }
  fit_from <- function(init) ecm_fit(cm, object$plan, match.arg(o$prior %||% "map", c("map", "ml")), o$n_nodes,
    n_iter %||% 1000, o$tol %||% 1e-8, init, o$accelerate %||% TRUE, o$adaptive, o$max_phases %||% 6, o$bounds,
    o$newton %||% TRUE, o$cm_steps %||% 1, o$collapse %||% TRUE, object$custom, callbacks)
  fit <- fit_from(o$init)
  # 鞍點的檢查會重跑 ECM。有自己的步驟或回呼時不做：回呼會看到兩次擬合
  if (length(object$custom) == 0 && length(callbacks) == 0 && !isFALSE(o$saddle)) fit <- ecm_leave_saddle(cm, fit, fit_from)
  fit
}

# ---- 回呼 ---------------------------------------------------------------------

#' Callbacks
#'
#' A callback is a set of functions of `ctx` (see [set_step()]) that
#' [cond_fit()] calls at fixed points of the loop. A callback may read and
#' change `ctx$values`, store values with `ctx$log()` and end the fit with
#' `ctx$stop <- TRUE`.
#'
#' @param name A name for the callback.
#' @param on_fit_begin,on_iter_begin,on_step_begin,on_step_end,on_iter_end,on_fit_end
#'   Functions of `ctx`, or `NULL`.
#' @return An object of class `jaba_cond_callback`.
#' @examples
#' \dontrun{
#' # the path of the item parameters in ECM
#' path <- cond_callback(on_iter_end = function(ctx) ctx$log("b", ctx$values$b))
#' fit <- cond_fit(cond_setup(cm, "ecm", accelerate = FALSE), callbacks = path)
#' matplot(fit$records$b, type = "l")
#' }
#' @export
cond_callback <- function(name = "callback", on_fit_begin = NULL, on_iter_begin = NULL, on_step_begin = NULL,
                          on_step_end = NULL, on_iter_end = NULL, on_fit_end = NULL) {
  hooks <- list(on_fit_begin = on_fit_begin, on_iter_begin = on_iter_begin, on_step_begin = on_step_begin,
    on_step_end = on_step_end, on_iter_end = on_iter_end, on_fit_end = on_fit_end)
  for (h in names(hooks)) {
    if (!is.null(hooks[[h]]) && (!is.function(hooks[[h]]) || length(formals(hooks[[h]])) < 1)) {
      stop(sprintf("jaba.cond: `%s` must be a function of `ctx`", h), call. = FALSE)
    }
  }
  structure(c(list(name = name), hooks), class = "jaba_cond_callback")
}

#' @rdname cond_callback
#' @param every Print every `every` iterations.
#' @export
cond_callback_progress <- function(every = 100) {
  cond_callback("progress", on_iter_end = function(ctx) {
    if (ctx$iter %% every != 0) return(invisible())
    if (ctx$method == "gibbs") {
      cat(sprintf("sweep %d%s\n", ctx$iter, if (ctx$burn) " (burn-in)" else ""))
    } else {
      cat(sprintf("pass %d: objective %.6f\n", ctx$iter, ctx$objective))
    }
  })
}

#' @rdname cond_callback
#' @param vars Variables to store after every iteration (default: every
#'   estimated variable with at most 50 elements). ECM also stores the
#'   objective. The values are in `fit$records`, one row per iteration.
#' @export
cond_callback_history <- function(vars = NULL) {
  cond_callback("history", on_iter_end = function(ctx) {
    keep <- vars %||% Filter(\(v) length(ctx$values[[v]]) <= 50, ctx$cm$est_vars)
    for (v in keep) ctx$log(v, as.vector(ctx$values[[v]]))
    if (ctx$method == "ecm") ctx$log("objective", ctx$objective)
  })
}

# ---- ctx ----------------------------------------------------------------------

new_ctx <- function(cm, plan, method, callbacks = list()) {
  ctx <- new.env(parent = emptyenv())
  ctx$cm <- cm
  ctx$plan <- plan
  ctx$method <- method
  ctx$callbacks <- callbacks
  ctx$data <- cm$input_env
  ctx$iter <- 0L
  ctx$stop <- FALSE
  ctx$records <- list()
  ctx$log <- function(name, value) {
    ctx$records[[name]] <- c(ctx$records[[name]], list(value))
    invisible(NULL)
  }
  class(ctx) <- "jaba_cond_ctx"
  ctx
}

#' @export
print.jaba_cond_ctx <- function(x, ...) {
  cat(sprintf("jaba.cond context (%s), iteration %d", x$method, x$iter))
  if (!is.null(x$step)) cat(sprintf(", step %s", x$step))
  shown <- setdiff(sort(ls(x)), c("callbacks", "records", "log"))
  cat(sprintf("\n  fields: %s\n  functions: log(name, value)\n", paste(shown, collapse = ", ")))
  invisible(x)
}

# Gibbs：在狀態上呼叫回呼。回呼可以改 ctx$values
ctx_call <- function(state, hook) {
  ctx <- state$ctx
  if (is.null(ctx) || length(ctx$callbacks) == 0) return(state)
  before <- state$values
  state$values <- enforce_fixed(ctx$cm, check_values(ctx$cm, before, ctx_hook(ctx, hook, before), hook))
  state
}

# 呼叫每個回呼的 hook，回傳（可能被改過的）值。values 是 NULL 時不動 ctx$values
ctx_hook <- function(ctx, hook, values = NULL) {
  if (!is.null(values)) ctx$values <- values
  for (cb in ctx$callbacks) if (is.function(cb[[hook]])) cb[[hook]](ctx)
  ctx$values
}

# ctx$log() 存下來的值：每次都是同樣長度的數值時疊成向量或矩陣（一列一次），否則保留成 list
ctx_records <- function(ctx) {
  lapply(ctx$records, \(x) {
    n <- lengths(x)
    if (!all(vapply(x, is.numeric, logical(1))) || length(unique(n)) != 1) return(x)
    if (n[1] == 1) unlist(x) else do.call(rbind, x)
  })
}

# 使用者的步驟或回呼改過的值：每個變數的長度不能變，要估計的變數要是有限的數，資料不能動。
# 寫錯的步驟常讓參數一路發散，放著不管的話後面的抽樣會停不下來
check_values <- function(cm, before, after, where) {
  if (identical(before, after)) return(after)
  fail <- function(msg) stop(sprintf("jaba.cond: after `%s`, %s", where, msg), call. = FALSE)
  if (!is.list(after) || !identical(names(before), names(after))) fail("ctx$values no longer has the variables of the model")
  for (v in names(before)) {
    if (identical(before[[v]], after[[v]])) next
    if (!v %in% cm$est_vars) fail(sprintf("`%s` has changed, but it is data", v))
    if (!is.numeric(after[[v]]) || length(after[[v]]) != length(before[[v]])) {
      fail(sprintf("`%s` has length %d, it must keep length %d", v, length(after[[v]]), length(before[[v]])))
    }
    if (!all(is.finite(after[[v]]))) fail(sprintf("`%s` has values that are missing or not finite", v))
    # 形狀照原來的（使用者常把矩陣寫成向量）
    attributes(after[[v]]) <- attributes(before[[v]])
  }
  after
}

custom_gibbs_step <- function(cm, plan, s) {
  list(name = s$name, update = "custom", vars = s$replaces, about = s$about, run = function(state) {
    ctx <- state$ctx %||% new_ctx(cm, plan, "gibbs")
    ctx$step <- s$name
    ctx$values <- state$values
    s$run(ctx)
    state$values <- enforce_fixed(cm, check_values(cm, state$values, ctx$values, s$name))
    state
  })
}

custom_ecm_step <- function(cm, setup, s) {
  list(name = s$name, update = "custom", vars = s$replaces, about = s$about, run = function(values, weights) {
    ctx <- setup$ctx
    ctx$step <- s$name
    ctx$values <- values
    ctx$weights <- weights
    s$run(ctx)
    enforce_fixed(cm, check_values(cm, values, ctx$values, s$name))
  })
}

# ---- 列出步驟 -------------------------------------------------------------------

#' The steps of a setup
#'
#' @param object A `jaba_cond_setup` from [cond_setup()].
#' @return A data frame with one row per step, in the order they run: `step`
#'   (its name), `update` (the kind of step), `variables` and `about`.
#' @export
cond_steps <- function(object) {
  check_setup(object)
  cm <- object$cm
  if (object$method == "gibbs" && isTRUE(object$options$collapse)) {
    steps <- list(list(name = "(marginal sampler)", update = "collapse",
      vars = setdiff(cm$est_vars, cm$latent$quadrature),
      about = "marginal posterior sampler with quadrature() variables integrated out on a grid"))
  } else if (object$method == "gibbs") {
    steps <- gibbs_steps(cm, object$plan, object$custom)
  } else if (!is.null(cm$cml)) {
    steps <- list(list(name = "(conditional likelihood)", update = "cml_newton", vars = cm$cml$item_vars))
  } else {
    o <- object$options
    plan <- ald_blocks_numeric(object$plan)
    setup <- keep_seed(ecm_setup(cm, plan, match.arg(o$prior %||% "map", c("map", "ml")), o$n_nodes))
    setup$custom <- object$custom
    blocks <- lapply(plan[setup$params], ecm_filter_block, setup = setup)
    e_step <- list(name = "(E)", update = "E", vars = setup$latent %||% character(),
      about = sprintf("%s (%d nodes)", step_about("ecm", "E"), NROW(setup$nodes)))
    steps <- c(list(e_step), ecm_steps(cm, setup, blocks, o$cm_steps %||% 1))
  }
  data.frame(
    step = vapply(steps, `[[`, character(1), "name"),
    update = vapply(steps, `[[`, character(1), "update"),
    variables = vapply(steps, \(s) paste(s$vars, collapse = ", "), character(1)),
    about = vapply(steps, \(s) s$about %||% step_about(object$method, s$update), character(1))
  )
}

#' @export
print.jaba_cond_setup <- function(x, ...) {
  tab <- cond_steps(x)
  cat(sprintf("jaba.cond setup: %s, %d steps%s\n",
    if (x$method == "gibbs") "one Gibbs sweep" else "one ECM pass", nrow(tab),
    if (length(x$custom) > 0) sprintf(" (%d of your own)", length(x$custom)) else ""))
  for (i in seq_len(nrow(tab))) {
    cat(sprintf("%2d. %s  [%s]\n", i, tab$step[i], tab$update[i]))
    cat(paste0("      ", strwrap(tab$about[i], width = 88), collapse = "\n"), "\n", sep = "")
  }
  invisible(x)
}

# 每種步驟做什麼，一句話。x 是區塊的元素，「rows」是讀到它的資料列
step_about <- function(method, update) {
  gibbs <- c(
    discrete = "x[i] | rest ~ Categorical: P(x[i] = k) is proportional to prior(k) times the likelihood of the rows that read x[i], at k",
    discrete_joint = "all binary attributes of a unit together: P(profile) is proportional to prior(profile) times the likelihood of the unit's rows",
    dirichlet = "x | rest ~ Dirichlet(alpha + number of units in each category)",
    beta = "x | rest ~ Beta(a + successes, b + failures) over the rows that read it",
    newton = "MH for all elements of a unit (an item, a person) at once: proposal N(u + g / P, 1 / P) from the gradient g and curvature P of the unit's log conditional; runs in 4 sweeps of 5 once burn-in has learned P",
    mh = "random-walk MH on the unconstrained scale, one element at a time; target: prior times the likelihood of the rows that read the element (skipped in the sweeps where the joint proposal has updated it)",
    cml = "random-walk MH, one element at a time; target: conditional likelihood (given the total scores) times prior",
    augment = "augmentation variables given everything: omega ~ Polya-Gamma(size, eta) for logit rows, z ~ N(eta, 1) truncated by y for probit rows",
    normal = "x | omega, rest ~ N(m, 1 / P). With eta = c0 + c1 x and kappa = y - size / 2: P = 1 / sd0^2 + sum(omega c1^2), m = (mean0 / sd0^2 + sum(c1 (kappa - omega c0))) / P; normal rows enter with 1 / sd^2 in place of omega",
    lasso = "as a normal step with prior variance tau2[j] for each element; then 1 / tau2[j] | x ~ InverseGaussian (Laplace prior as a scale mixture)",
    mvnormal = "x[i, ] | omega, rest ~ MVN(Q^-1 h, Q^-1): Q = Sigma^-1 + sum(omega c1 c1'), h = Sigma^-1 mu + sum(c1 (kappa - omega c0))",
    gamma = "x | rest ~ Gamma(shape0 + n / 2, rate0 + sum(c r^2) / 2), r = y - mean, over the rows whose precision is c x",
    invgamma = "x | rest ~ InvGamma(shape0 + n / 2, scale0 + sum(r^2 / c) / 2), r = y - mean, over the rows whose variance is c x",
    invwishart = "x | rest ~ InvWishart(df0 + n, S0 + sum(r r')), r = the unit's vector minus its mean",
    wishart = "x | rest ~ Wishart(df0 + n, (S0^-1 + sum(r r'))^-1), r = the unit's vector minus its mean",
    link = "one MH step that moves weakly linked groups together with the items they mostly answered (directions found in burn-in; does nothing in other models)",
    moves = "shift or rescale a whole vector together with the change of the other parameters that keeps the likelihood the same; the size of the move is drawn from its exact conditional (moves = TRUE)"
  )
  ecm <- c(
    E = "w[i, q] is proportional to prior(node q) times the likelihood of unit i's rows at node q; the objective is the sum over units of the log of that sum",
    normal = "closed form: maximizes the expected augmented log likelihood, a weighted least squares with E(omega) and the weights w",
    lasso = "closed form: the normal update followed by soft thresholding (Laplace prior)",
    gamma = "closed form from the expected sum of squared residuals",
    invgamma = "closed form from the expected sum of squared residuals",
    dirichlet = "closed form from the expected counts of each category",
    beta = "closed form from the expected successes and failures",
    mvnormal = "closed form from the expected first and second moments",
    invwishart = "closed form from the expected cross products",
    wishart = "closed form from the expected cross products",
    newton = "one Newton step per element on Q(x) = sum over units and nodes of w[i, q] log p(rows of i | node q, x), plus the log prior for MAP",
    newton_group = "one joint Newton step for the parameters of each unit (an item's slope and intercepts), on the same Q",
    cml_newton = "Newton on the conditional likelihood (given the total scores), times the prior for MAP; no E step"
  )
  out <- (if (method == "gibbs") gibbs else ecm)[update]
  if (is.na(out)) "" else unname(out)
}

# ---- 寫步驟用得到的工具 --------------------------------------------------------------

#' Tools for writing your own step
#'
#' `cond_log_conditional()` gives, for every element of a block, the log of
#' its full conditional density up to a constant: the log prior plus the log
#' likelihood of the rows that read the element (no augmentation variables).
#' It is what a Metropolis–Hastings step needs. For a block whose rows read
#' several elements at once (the step parameters of an item) the values are
#' per unit (item).
#'
#' `cond_draw_pg()` draws Pólya–Gamma variables `PG(size, eta)`.
#'
#' @param ctx The context passed to a step or callback.
#' @param var Name of a block.
#' @param values Values to evaluate at (a list like `ctx$values`).
#' @return A numeric vector.
#' @export
cond_log_conditional <- function(ctx, var, values = ctx$values) {
  b <- ctx$plan[[var]]
  if (is.null(b)) stop(sprintf("jaba.cond: no block named %s", var), call. = FALSE)
  if (!b$update %in% c("mh", "normal", "lasso", "gamma", "invgamma", "beta") || length(b$mvn_children) > 0) {
    stop(sprintf("jaba.cond: cond_log_conditional() is not available for the %s block `%s`", b$update, var), call. = FALSE)
  }
  if (!is.null(b$unit)) unit_logtarget(ctx$cm, b, values) else block_logtarget(ctx$cm, b, values)
}

#' @rdname cond_log_conditional
#' @param size,eta The parameters of the Pólya–Gamma distribution (`size` is
#'   1 for a Bernoulli row, `eta` its linear predictor).
#' @export
cond_draw_pg <- function(size, eta) {
  if (!all(is.finite(eta)) || !all(is.finite(size)) || any(size <= 0)) {
    stop("jaba.cond: cond_draw_pg() needs finite `eta` and positive `size`", call. = FALSE)
  }
  as.vector(.draw_pg(rep_len(as.numeric(size), length(eta)), as.numeric(eta)))
}

#' Draw from a truncated normal distribution
#'
#' The sampler the Gibbs steps use for truncated normal conditionals and for
#' the latent response of a probit row. Standalone code written by
#' `jaba.code::cond_code()` calls it.
#'
#' @param mean,sd Mean and standard deviation before truncation.
#' @param lower,upper Bounds (`-Inf` and `Inf` for none).
#' @return A vector as long as `mean`.
#' @export
cond_draw_tnorm <- function(mean, sd = 1, lower = -Inf, upper = Inf) {
  n <- length(mean)
  as.vector(.draw_tnorm(as.numeric(mean), rep_len(as.numeric(sd), n), rep_len(as.numeric(lower), n), rep_len(as.numeric(upper), n)))
}
