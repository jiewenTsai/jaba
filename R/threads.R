#' Number of threads for the C++ kernels
#'
#' The ECM kernels (log-likelihood at every quadrature node, expected
#' contributions to the normal blocks) and the Gibbs kernels (linear
#' predictors, likelihoods, contributions to the normal blocks, augmentation
#' variables with `rng = "stream"`) run on several threads through
#' 'RcppParallel'. Work is split by rows or by nodes so that every thread
#' writes its own part: results do not depend on the number of threads.
#'
#' @param n Number of threads, or `"auto"` for all cores. With no argument,
#'   returns the current setting.
#' @return The number of threads (invisibly when setting).
#' @export
cond_threads <- function(n) {
  if (missing(n)) {
    cur <- Sys.getenv("RCPP_PARALLEL_NUM_THREADS")
    return(if (nzchar(cur)) as.integer(cur) else RcppParallel::defaultNumThreads())
  }
  RcppParallel::setThreadOptions(numThreads = n)
  invisible(cond_threads())
}
