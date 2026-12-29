# Lazy on-demand backend installers (cmdstanr-style) and unified status helpers.

#' List packages in the 'jaba' ecosystem
#'
#' Returns a data frame summarizing all packages in the 'jaba' family,
#' whether each package is installed, its version, and its role.
#'
#' @param include_self Logical; include the 'jaba' meta-package itself (default `TRUE`).
#' @return A `data.frame` with columns `package`, `installed`, `version`, `attached`, and `role`.
#' @export
jaba_packages <- function(include_self = TRUE) {
  pkgs <- c(
    if (isTRUE(include_self)) "jaba",
    "jaba.graph",
    "jaba.rcpp",
    "jaba.torch",
    "jaba.nuts"
  )
  roles <- c(
    jaba       = "meta-package (ecosystem loader & installers)",
    jaba.graph = "model DSL, probabilistic graph IR, jaba_data(), S3 generics",
    jaba.rcpp  = "native C++/Rcpp ecm() and universal gibbs() (zero external deps)",
    jaba.torch = "PyTorch 3-layer cvb() (Louis-GGN) & iwvi()/gvaq()/amvi()",
    jaba.nuts  = "optional RTMB + tmbstan HMC/NUTS backend"
  )
  inst <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
  vers <- vapply(pkgs, pkg_ver_str, character(1))
  att  <- vapply(pkgs, is_attached, logical(1))
  data.frame(
    package = pkgs,
    installed = unname(inst),
    version = unname(vers),
    attached = unname(att),
    role = unname(roles[pkgs]),
    stringsAsFactors = FALSE
  )
}

#' Unified situation report for the 'jaba' ecosystem
#'
#' Prints the status of all 'jaba' R packages, the optional Python/PyTorch
#' worker (`jaba.torch` / `pyjaba`), and the optional RTMB + `tmbstan` HMC
#' backend (`jaba.nuts`).
#'
#' @return Invisibly returns a list with `packages`, `python_available`, and `nuts_available`.
#' @export
jaba_sitrep <- function() {
  tbl <- jaba_packages(include_self = TRUE)
  py_ok <- tryCatch(isTRUE(jaba.torch::jaba_py_available()), error = function(e) FALSE)
  nuts_ok <- requireNamespace("jaba.nuts", quietly = TRUE) &&
    requireNamespace("RTMB", quietly = TRUE) &&
    requireNamespace("tmbstan", quietly = TRUE)

  cat(sprintf("jaba ecosystem %s\n", pkg_ver_str("jaba")))
  cat("-------------------------------------------------------------\n")
  for (i in seq_len(nrow(tbl))) {
    mark <- if (tbl$installed[i]) "v" else "o"
    ver  <- if (is.na(tbl$version[i])) "not installed" else tbl$version[i]
    cat(sprintf("  %s %-11s %-13s %s\n", mark, tbl$package[i], ver, tbl$role[i]))
  }
  cat("\nOptional heavy runtimes (installed on demand):\n")
  if (py_ok) {
    cat("  v Python/PyTorch (`jaba.torch` / `pyjaba`): ready\n")
  } else {
    cat("  o Python/PyTorch (`jaba.torch` / `pyjaba`): not configured -> run install_pyjaba()\n")
  }
  if (nuts_ok) {
    cat(sprintf(
      "  v RTMB + tmbstan (`jaba.nuts`): ready (RTMB %s, tmbstan %s)\n",
      pkg_ver_str("RTMB"), pkg_ver_str("tmbstan")
    ))
  } else {
    cat("  o RTMB + tmbstan (`jaba.nuts`): not installed -> run install_tmbstan()\n")
  }
  invisible(list(packages = tbl, python_available = py_ok, nuts_available = nuts_ok))
}

#' Install optional heavy runtimes for 'jaba' on demand
#'
#' Follows the 'cmdstanr' pattern: installing 'jaba' pulls in zero Python and
#' zero Stan/RTMB dependencies so the native C++ backend (`jaba.rcpp`: `ecm()`
#' and `gibbs()`) works immediately. Call these installers only when you want
#' the PyTorch (`jaba.torch`) or RTMB + Stan NUTS (`jaba.nuts`) backends:
#'
#' * `install_pyjaba()`: installs an isolated Python environment with PyTorch,
#'   NumPy, and SciPy for `cvb()`, `iwvi()`, `gvaq()`, and `amvi()` (forwards
#'   to [jaba.torch::install_jaba_py()]).
#' * `install_tmbstan()` (aliases `install_tmbstanr()`, `install_jaba_nuts()`):
#'   installs `RTMB`, `rstan`, `tmbstan`, and `jaba.nuts` on demand to enable
#'   `nuts()`.
#'
#' @param ... Arguments forwarded to [jaba.torch::install_jaba_py()] (for
#'   `install_pyjaba()`) or to `install_tmbstan()`.
#' @param repo GitHub repository for `jaba.nuts` (default `"jiewenTsai/jaba.nuts"`).
#' @param install_cran_deps Logical; install missing CRAN dependencies (`RTMB`,
#'   `rstan`, `tmbstan`) before installing `jaba.nuts` (default `TRUE`).
#' @param repos CRAN repository URL(s) passed to [utils::install.packages()].
#' @return Invisibly returns `TRUE` on success (or the Python path for `install_pyjaba()`).
#' @name jaba_installers
#' @export
install_pyjaba <- function(...) {
  jaba.torch::install_jaba_py(...)
}

#' @rdname jaba_installers
#' @export
install_tmbstan <- function(repo = "jiewenTsai/jaba.nuts",
                            install_cran_deps = TRUE,
                            repos = getOption("repos"),
                            ...) {
  if (isTRUE(install_cran_deps)) {
    cran_pkgs <- c("RTMB", "rstan", "tmbstan")
    missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing_cran) > 0L) {
      message("jaba: installing CRAN packages for NUTS backend: ", paste(missing_cran, collapse = ", "))
      utils::install.packages(missing_cran, repos = repos)
    }
  }
  if (!requireNamespace("jaba.nuts", quietly = TRUE)) {
    if (requireNamespace("pak", quietly = TRUE)) {
      getExportedValue("pak", "pkg_install")(repo, ...)
    } else if (requireNamespace("remotes", quietly = TRUE)) {
      getExportedValue("remotes", "install_github")(repo, ...)
    } else {
      stop(
        sprintf(
          "jaba: install either 'remotes' or 'pak' to install '%s', e.g.:\n  install.packages('remotes'); remotes::install_github('%s')",
          repo, repo
        ),
        call. = FALSE
      )
    }
  }
  if (requireNamespace("jaba.nuts", quietly = TRUE) && !is_attached("jaba.nuts")) {
    suppressPackageStartupMessages(
      do.call("library", list("jaba.nuts", character.only = TRUE, warn.conflicts = FALSE, quietly = TRUE))
    )
  }
  invisible(TRUE)
}

# Keep CRAN/R CMD check happy that core Imports are referenced in code
.jaba_core_anchor <- function() {
  list(jaba.graph::jaba_graph, jaba.rcpp::ecm, jaba.torch::cvb)
}

#' @rdname jaba_installers
#' @export
install_tmbstanr <- function(...) {
  install_tmbstan(...)
}

#' @rdname jaba_installers
#' @export
install_jaba_nuts <- function(...) {
  install_tmbstan(...)
}
