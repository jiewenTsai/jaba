# 三個估計入口：jaba_ml()（在 jaba.R）、jaba_elgm()、jaba_mcmc()
# 實作在 bayes.R（jaba_aghq、jaba_stan）與 mcmc.R（jaba_mh、jaba_gibbs），都不匯出

# 一步完成：第一個引數是 BUGS 碼（而不是 jaba() 的模式）時，先用 data 與其餘引數建模
model_or_build <- function(model, data, args, caller, bayes = FALSE) {
  if (inherits(model, "jaba_model")) {
    if (!is.null(data) || length(args) > 0) {
      stop(caller, ": `model` is already built by jaba(); give `data` and model settings to jaba(), not here",
        call. = FALSE)
    }
    return(model)
  }
  if (is.null(data)) data <- list()
  if (bayes) args$bayes <- TRUE
  do.call(jaba, c(list(code = model, data = data), args), quote = TRUE)
}

# 需要先驗的估計器：模式不是 bayes = TRUE 時，用同樣的設定重建
as_bayes <- function(model, caller) {
  if (!inherits(model, "jaba_model")) stop(caller, ": `model` must come from jaba()", call. = FALSE)
  if (isTRUE(model$bayes)) return(model)
  if (is.null(model$input)) {
    stop(caller, ": rebuild the model with jaba(..., bayes = TRUE) so the objective includes the priors",
      call. = FALSE)
  }
  message(caller, ": rebuilding the model with bayes = TRUE (adds the priors of `fixed`)")
  do.call(jaba, c(model$input, list(bayes = TRUE)), quote = TRUE)
}

#' Integrate the outer layer by quadrature (ELGM)
#'
#' Following Stringer, Brown and Stafford (2023), the inner layers are
#' integrated inside the objective (Laplace for `random`, a grid sum for `sr`,
#' an exact sum for `marginalize`), and the outer parameters are integrated by
#' adaptive Gauss-Hermite quadrature (aghq package) on the unconstrained scale
#' (bounded parameters are mapped by log or logit, with the Jacobian included).
#'
#' * `k = 1` is the Gaussian approximation at the posterior mode. It is fast,
#'   but the posterior SDs are often too small (10-30% in the package
#'   examples). It matches INLA's `int.strategy = "eb"` (called empirical Bayes
#'   in INLA and ELGM) in the integration over the outer parameters: one point,
#'   the mode, so the inner-layer summaries and log p(y) are those at the mode
#'   (log p(y) is then the Laplace approximation). It differs in the summary of
#'   the outer parameters themselves: jaba reports the Gaussian from the
#'   Hessian, while INLA computes its hyperparameter marginals separately. It is
#'   not classical empirical Bayes, which treats the outer parameters as known
#'   and gives them no posterior SD.
#' * `k > 1` with the product grid has `k^d` points for `d` outer parameters,
#'   so it suits small `d`. Quantiles come from aghq's one-dimensional
#'   marginals.
#' * `grid = "sparse"` uses a Smolyak sparse grid of level `k` from mvQuad
#'   (for `d = 30`, level 3 has 1,891 points instead of `3^30`). It gives
#'   moments only; for intervals use `jaba_draws()`.
#'
#' The summary is on the scale of `model$obj$par`: `log_par` variables appear
#' as `log(v)`. `$log_ml` is the log evidence log p(y), priors included.
#'
#' @param model A model from `jaba()`. If it was built with `bayes = FALSE`,
#'   it is rebuilt with `bayes = TRUE` (a message says so). Or BUGS code: the
#'   model is then built by `jaba(model, data, ..., bayes = TRUE)`.
#' @param data,... Data and other [jaba()] arguments when `model` is BUGS code.
#' @param k Quadrature points per dimension (product grid) or level (sparse
#'   grid).
#' @param grid `"product"` (default) or `"sparse"`.
#' @param start Optional start for `model$obj$par`; by default the posterior
#'   mode from `jaba_ml()`.
#' @param control Extra `nlminb()` settings for finding the mode.
#' @param max_points Refuse grids with more points than this.
#' @return An object of class `jaba_bayes` with the summary (`$summary`), the
#'   aghq object (`$quad`) and the log evidence (`$log_ml`). Use `jaba_draws()`
#'   and `jaba_moment()` on it.
#' @export
jaba_elgm <- function(model, data = NULL, ..., k = 3, grid = c("product", "sparse"), start = NULL,
                      control = list(), max_points = 1e5) {
  grid <- match.arg(grid)
  model <- model_or_build(model, data, list(...), "jaba_elgm", bayes = TRUE)
  model <- as_bayes(model, "jaba_elgm")
  out <- jaba_aghq(model, k = k, grid = grid, start = start, control = control, max_points = max_points)
  if (k == 1) out$method <- "ELGM k = 1 (Gaussian at the mode)"
  out
}

#' Sample the outer layer by MCMC
#'
#' The inner layers stay integrated inside the objective, as in `jaba_elgm()`;
#' MCMC replaces the quadrature of the outer layer.
#'
#' * `method = "mh"` (default): random-walk Metropolis-Hastings on the
#'   unconstrained scale (the MCMC-INLA structure of Gomez-Rubio and Rue,
#'   2018). The proposal covariance is the inverse Hessian at the posterior
#'   mode; the step size is adapted during warmup towards an acceptance rate of
#'   0.234. Each step costs one evaluation of the objective (one inner
#'   optimization when there is a `random` layer). Needs no Stan.
#' * `method = "stan"`: NUTS through `tmbstan::tmbstan()`. With
#'   `laplace = FALSE` (default) the `random` layer is sampled too; with
#'   `laplace = TRUE` it stays Laplace-integrated. `sr` and `marginalize` are
#'   always integrated inside the objective.
#' * `method = "gibbs"` (chosen automatically when `gibbs` is given): for
#'   discrete outer parameters such as a change point. Write them in the BUGS
#'   code with their prior (`cp ~ dcat(pi[1:K])`), give a starting value in
#'   `data` when calling `jaba()`, and list their possible values in `gibbs`.
#'   One model is built per combination of values; each iteration draws every
#'   discrete parameter from its exact conditional, then takes `mh_steps` MH
#'   steps for the continuous ones. The number of models is the product of the
#'   numbers of values, so keep it to a few discrete parameters. For a discrete
#'   latent variable per person, use `marginalize` in `jaba()` instead.
#'
#' @param model A model from `jaba()`. If it was built with `bayes = FALSE`,
#'   it is rebuilt with `bayes = TRUE` (a message says so). Or BUGS code: the
#'   model is then built by `jaba(model, data, ..., bayes = TRUE)`.
#' @param data Data when `model` is BUGS code.
#' @param method `"mh"`, `"stan"` or `"gibbs"`.
#' @param iter Total iterations per chain, warmup included. Default 6000 for
#'   `"mh"` and `"gibbs"`, 2000 for `"stan"`.
#' @param warmup Warmup iterations. Default 1000 for `"mh"` and `"gibbs"`,
#'   `iter / 2` for `"stan"`.
#' @param thin Keep every `thin`-th draw after warmup.
#' @param seed Random seed; the global RNG state is restored on exit.
#' @param gibbs For `"gibbs"`: named list of the possible values of each
#'   discrete parameter, for example `list(cp = 1:20)`.
#' @param chains For `"stan"`: number of chains.
#' @param laplace For `"stan"`: keep the `random` layer Laplace-integrated.
#' @param start,control For `"mh"`: optional start for `model$obj$par`, and
#'   `nlminb()` settings for finding the mode.
#' @param mh_steps For `"gibbs"`: MH steps for the continuous parameters per
#'   iteration.
#' @param max_models For `"gibbs"`: refuse more combinations than this.
#' @param ... When `model` is BUGS code: other [jaba()] arguments (such as
#'   `latent`). When `model` is built: for `"stan"`, further arguments for
#'   `tmbstan()` (for example `cores`).
#' @return An object of class `jaba_bayes` with the draws (`$draws`, on the
#'   scale of `model$obj$par`) and a summary with effective sample sizes. For
#'   `"gibbs"` also the posterior frequencies of the discrete values
#'   (`$discrete`); for `"stan"` the stanfit (`$stanfit`).
#' @export
jaba_mcmc <- function(model, data = NULL, ..., method = c("mh", "stan", "gibbs"), iter = NULL, warmup = NULL,
                      thin = 1, seed = 1, gibbs = NULL, chains = 4, laplace = FALSE, start = NULL, control = list(),
                      mh_steps = 1, max_models = 500) {
  if (missing(method) && !is.null(gibbs)) method <- "gibbs"
  method <- match.arg(method)
  # 模式已建好時，... 是給 tmbstan() 的；否則是給 jaba() 的
  stan_args <- list()
  if (inherits(model, "jaba_model")) {
    stan_args <- list(...)
    if (!is.null(data)) stop("jaba_mcmc: give `data` to jaba(), not here", call. = FALSE)
  } else {
    model <- model_or_build(model, data, list(...), "jaba_mcmc", bayes = method != "gibbs")
  }
  if (method == "stan") {
    if (is.null(iter)) iter <- 2000
    if (is.null(warmup)) warmup <- floor(iter / 2)
    model <- as_bayes(model, "jaba_mcmc")
    return(do.call(jaba_stan, c(list(model, chains = chains, iter = iter, warmup = warmup, seed = seed,
      laplace = laplace, thin = thin), stan_args)))
  }
  if (is.null(iter)) iter <- 6000
  if (is.null(warmup)) warmup <- 1000
  if (method == "mh") {
    model <- as_bayes(model, "jaba_mcmc")
    return(jaba_mh(model, iter = iter, warmup = warmup, thin = thin, start = start, seed = seed, control = control))
  }
  if (is.null(gibbs)) {
    stop("jaba_mcmc: method = \"gibbs\" needs `gibbs`, for example gibbs = list(cp = 1:20)", call. = FALSE)
  }
  if (!inherits(model, "jaba_model") || is.null(model$input)) {
    stop("jaba_mcmc: `model` must come from jaba()", call. = FALSE)
  }
  input <- model$input
  gvars <- names(gibbs)
  missing_start <- setdiff(gvars, names(input$data))
  if (length(missing_start) > 0) {
    stop(sprintf("jaba_mcmc: give a starting value of %s in `data` when calling jaba()",
      paste(missing_start, collapse = ", ")), call. = FALSE)
  }
  inits <- utils::modifyList(input$inits, input$data[gvars])
  data <- input$data[setdiff(names(input$data), gvars)]
  layer_args <- input[setdiff(names(input), c("code", "data", "constants", "inits"))]
  do.call(jaba_gibbs, c(list(code = input$code, gibbs = gibbs, data = data, constants = input$constants,
    inits = inits), layer_args, list(iter = iter, warmup = warmup, thin = thin, mh_steps = mh_steps, seed = seed,
    max_models = max_models)), quote = TRUE)
}
