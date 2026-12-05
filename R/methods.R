# 標準的 S3 方法：nobs、anova、貝氏結果的 summary 與 vcov、simulate，以及還沒有實作的 fitted、residuals

#' Number of independent units
#'
#' The number of independent units of the likelihood: the smallest groups of
#' latent variables that the data connect (persons in an IRT model, clusters
#' in a random-intercept model; [jaba_casewise()]`$units` lists them). Without
#' latent variables it is the number of observed data nodes. `BIC()` uses it.
#'
#' @param object A `jaba_fit`.
#' @param ... Unused.
#' @return An integer.
#' @export
nobs.jaba_fit <- function(object, ...) {
  model <- object$model
  if (is.null(model$ir)) stop("nobs: needs a model built from BUGS code", call. = FALSE)
  lay <- model$layers
  latent <- c(lay$random, lay$sr)
  if (length(c(latent, lay$marginalize)) > 0) {
    ul <- unit_labels(model$ir, latent, lay$marginalize, model$idx)
    return(as.integer(ul$n_unit))
  }
  as.integer(sum(model$ir$row_obs))
}

#' Likelihood-ratio tests of nested fits
#'
#' Compares nested `jaba_ml()` fits of the same data, ordered by the number of
#' parameters: -2 log-likelihood difference, its degrees of freedom and the
#' chi-square p-value, with AIC and BIC.
#'
#' The p-value assumes the restriction is in the interior of the parameter
#' space. Testing a variance or standard deviation against 0 puts it on the
#' edge, where the reference is a chi-bar-square mixture (for one variance,
#' halve the p-value). The fits must integrate the latent variables in the
#' same way: -logLik from Laplace, adaptive quadrature and a fixed grid
#' differ by the integration error.
#'
#' @param object A `jaba_fit`.
#' @param ... Further `jaba_fit` objects.
#' @return A data frame with class `anova`.
#' @export
anova.jaba_fit <- function(object, ...) {
  fits <- c(list(object), list(...))
  if (length(fits) < 2) stop("anova: give two or more nested jaba_ml() fits", call. = FALSE)
  for (f in fits) {
    if (!inherits(f, "jaba_fit")) stop("anova: every argument must be a jaba_ml() fit", call. = FALSE)
    if (isTRUE(f$model$bayes)) stop("anova: a fit built with bayes = TRUE has no likelihood", call. = FALSE)
    if (!is.null(f$weights)) stop("anova: weighted fits give a pseudo-likelihood; the test does not apply", call. = FALSE)
    if (inherits(f, "jaba_vi")) stop("anova: a jaba_vi() fit has an ELBO, not a log-likelihood", call. = FALSE)
  }
  how <- vapply(fits, integration_label, character(1))
  if (length(unique(how)) > 1) {
    warning("anova: the fits integrate the latent variables differently (", paste(unique(how), collapse = "; "),
      "), so their -logLik also differ by the integration error", call. = FALSE)
  }
  n_par <- vapply(fits, \(f) length(f$par), numeric(1))
  ord <- order(n_par)
  fits <- fits[ord]
  n_par <- n_par[ord]
  ll <- vapply(fits, \(f) -f$nll, numeric(1))
  n_obs <- vapply(fits, \(f) tryCatch(nobs(f), error = function(e) NA_integer_), integer(1))
  chisq <- c(NA, 2 * diff(ll))
  df <- c(NA, diff(n_par))
  p <- ifelse(!is.na(df) & df > 0, stats::pchisq(pmax(chisq, 0), df, lower.tail = FALSE), NA_real_)
  calls <- as.character(sys.call())[-1]
  out <- data.frame(npar = n_par, logLik = ll, AIC = -2 * ll + 2 * n_par, BIC = -2 * ll + log(n_obs) * n_par,
    Chisq = chisq, Df = df, `Pr(>Chisq)` = p, check.names = FALSE,
    row.names = if (length(calls) == length(fits)) calls[ord] else paste0("fit", ord))
  structure(out, heading = "Likelihood-ratio tests (jaba_ml fits)\n", class = c("anova", "data.frame"))
}

# 積分方式的簡短描述（anova 用來比較）
integration_label <- function(fit) {
  model <- fit$model
  lay <- model$layers
  if (inherits(fit, "jaba_vi")) return("variational")
  parts <- c(
    if (length(lay$sr) > 0) {
      if (!is.null(model$sr_adaptive)) sprintf("quadrature %d pts", model$sr_adaptive) else
        if (isTRUE(model$sr_laplace)) "Laplace" else "grid"
    },
    if (length(lay$random) > 0) "Laplace",
    if (length(lay$marginalize) > 0) "sum")
  if (length(parts) == 0) "none" else paste(parts, collapse = " + ")
}

#' Summary of a Bayesian result
#'
#' @param object A `jaba_bayes` from [jaba_elgm()] or [jaba_mcmc()].
#' @param scale `"estimation"` (default): the summary on the estimation scale
#'   (`log(v)` for positive parameters). `"original"`: the same table with the
#'   rows of positive parameters on their own scale (posterior means and SDs
#'   of `v`, not `exp()` of those of `log(v)`).
#' @param ... Unused.
#' @return A data frame.
#' @export
summary.jaba_bayes <- function(object, scale = c("estimation", "original"), ...) {
  scale <- match.arg(scale)
  out <- object$summary
  orig <- object$summary_orig
  if (scale == "estimation" || is.null(orig)) return(out)
  # log(v) 的列換成 v 的列，其餘不變
  key <- sub("^log\\((.*)\\)$", "\\1", out$par)
  hit <- match(key, orig$par)
  rows <- lapply(seq_len(nrow(out)), \(i) {
    if (is.na(hit[i])) return(out[i, , drop = FALSE])
    r <- out[i, , drop = FALSE]
    shared <- intersect(names(orig), names(r))
    r[shared] <- orig[hit[i], shared]
    r[setdiff(names(r), shared)] <- NA
    r
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Posterior covariance of the outer parameters
#'
#' On the estimation scale: from the quadrature for `jaba_elgm(k > 1)`, from
#' the draws otherwise.
#'
#' @param object A `jaba_bayes`.
#' @param ... Unused.
#' @return A square matrix labelled like the summary.
#' @export
vcov.jaba_bayes <- function(object, ...) {
  labels <- outer_labels(object$model)
  d <- length(labels)
  if (is.null(object$draws) && !is.null(object$quad) && isTRUE(object$k > 1)) {
    m1 <- jaba_moment(object, identity)
    m2 <- matrix(jaba_moment(object, \(p) as.vector(tcrossprod(p))), d, d)
    v <- m2 - tcrossprod(m1)
  } else {
    v <- stats::cov(jaba_draws(object))
  }
  dimnames(v) <- list(labels, labels)
  v
}

not_implemented <- function(what) {
  stop(sprintf(paste0("%s is not implemented for jaba fits. Fitted values of the latent variables: ",
    "jaba_casewise(fit)$eap; class probabilities: post_class(fit); functions of the estimates: jaba_delta()"),
    what), call. = FALSE)
}

#' @export
fitted.jaba_fit <- function(object, ...) not_implemented("fitted()")

#' @export
residuals.jaba_fit <- function(object, ...) not_implemented("residuals()")

#' Simulate data from a fitted model
#'
#' Draws new data sets from the model at the estimate. Random effects
#' (Laplace-integrated latent variables) are drawn again from their
#' distribution for every data set; outer parameters stay at the estimate
#' (the posterior mode for Bayesian fits). This uses RTMB's simulation
#' (`obj$simulate()`): the observed variables are marked with `RTMB::OBS()`
#' in the generated objective, so `RTMB::checkConsistency(fit$model$obj)`
#' also works, a check of the Laplace approximation.
#'
#' Not every model can be simulated: the outcome's density must be one RTMB
#' can draw from (`dnorm`, `dbern`, `dbin`, `dpois`, `dgamma`, `dbeta`,
#' `dmnorm` and the other RTMB densities). Densities that are jaba's own
#' (ordinal, partial credit, zero-inflated, Wishart, ...), latent variables
#' integrated on a grid (`sr`) and discrete latent variables that are summed
#' out are not simulated. These give an error.
#'
#' @param object A `jaba_fit`.
#' @param nsim Number of data sets.
#' @param seed Optional seed; the random number state is restored afterwards.
#' @param random Also return the drawn random effects.
#' @param ... Unused.
#' @return A list of `nsim` data sets. Each is a named list of the observed
#'   variables in the shape of the data (and of the random effects with
#'   `random = TRUE`).
#' @export
simulate.jaba_fit <- function(object, nsim = 1, seed = NULL, random = FALSE, ...) {
  model <- object$model
  obj <- model$obj
  if (length(model$layers$sr) > 0 || !is.null(model$sr_adaptive)) {
    stop("simulate(): latent variables integrated on a grid (sr) cannot be simulated yet; integrate them by Laplace",
      call. = FALSE)
  }
  local_seed(seed)
  # 外層參數放在估計值；obj$fn() 也把隨機效果放在眾數，simulate() 再從先驗重抽
  obj$fn(object$par)
  full <- obj$env$last.par.best
  dims <- lapply(model$ir$vars, \(v) v$dims)
  re_names <- unique(names(obj$env$par)[obj$env$random])
  shape <- function(sim) {
    keep <- names(sim)
    if (!random) keep <- setdiff(keep, re_names)
    out <- lapply(stats::setNames(keep, keep), \(v) {
      x <- sim[[v]]
      d <- dims[[v]]
      if (!is.null(d) && length(d) > 1 && prod(d) == length(x)) dim(x) <- d
      x
    })
    out
  }
  sims <- lapply(seq_len(nsim), \(r) {
    s <- tryCatch(obj$simulate(full), error = \(e) {
      stop("simulate(): this model cannot be simulated (", conditionMessage(e), "). ",
        "The outcome needs a density RTMB can draw from; see ?simulate.jaba_fit", call. = FALSE)
    })
    shape(s)
  })
  obj$fn(object$par)
  sims
}
