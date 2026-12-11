# 估計架構：不經過 BUGS，直接把 RTMB 目標函數交給 jaba 的估計器
# 估計器（jaba_ml、summary、jaba_elgm、jaba_mcmc、jaba_draws、jaba_moment）只用到模式物件的
# obj、lower／upper、layers（標籤與轉換）與 bayes；這裡從使用者的函數組出同樣的物件

#' Use jaba's estimators on a hand-written RTMB objective
#'
#' Builds a `jaba_model` from an RTMB function instead of a [jaba_model()], so that
#' [jaba_ml()], [summary()], [jaba_elgm()], [jaba_mcmc()], [jaba_draws()] and
#' [jaba_moment()] work on it unchanged. The layers mean what they mean in
#' [jaba()]: `random` is integrated by Laplace, `sr` by a grid sum (TMB's
#' sequential reduction), and everything else is an outer parameter.
#'
#' `f` follows the RTMB convention: it takes the parameter list and returns
#' the negative log-likelihood (with `bayes = TRUE`, the negative log posterior
#' of the outer parameters, priors included; the inner layers are integrated
#' inside). Outer parameters in `log_par` are on the log scale inside `pars`
#' (the function should `exp()` them), and their summaries are also given on
#' the original scale.
#'
#' Not available for these models: [jaba_casewise()], `sr_adaptive`,
#' [jaba_values()] and the automatic rebuild with priors (give a function that
#' already contains them and `bayes = TRUE`).
#'
#' @param f RTMB objective `function(pars)`.
#' @param parameters Named list of starting values (as for `RTMB::MakeADFun`).
#' @param random,sr Names of parameters integrated by Laplace or by a grid sum.
#' @param sr_grid Grid for `sr` (one vector, or a list named by variable).
#' @param log_par Outer parameters that `f` uses on the log scale.
#' @param lower,upper Bounds for the outer parameters (scalar, or one per
#'   element of the outer parameter vector).
#' @param bayes `TRUE` when `f` returns a negative log posterior.
#' @param map Optional `map` for `MakeADFun()`.
#' @param silent Passed to `MakeADFun()`.
#' @return A `jaba_model`.
#' @export
jaba_rtmb <- function(f, parameters, random = character(), sr = character(), sr_grid = seq(-7, 7, 0.2),
                      log_par = character(), lower = -Inf, upper = Inf, bayes = FALSE, map = list(),
                      silent = TRUE) {
  if (!is.function(f)) stop("jaba_rtmb: `f` must be an RTMB objective function(pars)", call. = FALSE)
  bad <- setdiff(c(random, sr, log_par), names(parameters))
  if (length(bad) > 0) stop("jaba_rtmb: not in `parameters`: ", paste(bad, collapse = ", "), call. = FALSE)
  integ <- NULL
  if (length(sr) > 0) {
    grids <- lapply(stats::setNames(sr, sr), \(v) TMB::SR(sr_grid_of(sr_grid, v)))
    integ <- eng_sr_integrate(grids, lengths(parameters[sr]))
  }
  t0 <- proc.time()[["elapsed"]]
  obj <- RTMB::MakeADFun(f, parameters, random = c(random, sr), integrate = integ, map = map, silent = silent)
  sec_tape <- proc.time()[["elapsed"]] - t0
  n_par <- length(obj$par)
  outer <- unique(names(obj$par))
  structure(list(obj = obj, ir = NULL, f = f, make_unit_f = NULL, code = NULL, code_text = NULL,
    layers = list(fixed = outer, random = random, sr = sr, marginalize = character(), pd_par = character(),
      simplex_par = character(), log_par = intersect(log_par, outer)),
    bayes = bayes, input = NULL, sr_adaptive = NULL, auto = NULL,
    lower = rep_len(lower, n_par), upper = rep_len(upper, n_par), idx = NULL, source = list(type = "rtmb"),
    timing = c(parse = 0, generate = 0, tape = sec_tape),
    size = c(nodes = NA_integer_, vectorized = NA_integer_, row_loops = NA_integer_)),
    class = "jaba_model")
}
