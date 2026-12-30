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
    jaba.torch = "PyTorch 3-layer cvb() (Louis-GGN) & iwvi()",
    jaba.nuts  = "optional: writes a graph as a Stan program, nuts()"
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
#' worker (`jaba.torch` / `pyjaba`), and CmdStan for `nuts()` (`jaba.nuts`).
#'
#' @return Invisibly returns a list with `packages`, `python_available`, and `nuts_available`.
#' @export
jaba_sitrep <- function() {
  tbl <- jaba_packages(include_self = TRUE)
  py_ok <- tryCatch(isTRUE(jaba.torch::jaba_py_available()), error = function(e) FALSE)
  stan <- cmdstan_ver()
  nuts_ok <- requireNamespace("jaba.nuts", quietly = TRUE) && !is.na(stan)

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
    cat(sprintf("  v CmdStan (`jaba.nuts`): ready (%s)\n", stan))
  } else {
    cat("  o CmdStan (`jaba.nuts`): not installed -> run install_stan()\n")
  }
  invisible(list(packages = tbl, python_available = py_ok, nuts_available = nuts_ok))
}

# The version of CmdStan that cmdstanr finds, or NA
cmdstan_ver <- function() {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) return(NA_character_)
  out <- getExportedValue("cmdstanr", "cmdstan_version")(error_on_NA = FALSE)
  if (is.null(out)) NA_character_ else out
}

#' Install optional runtimes for 'jaba' on demand
#'
#' Installing 'jaba' needs neither Python nor Stan, and `ecm()` and `gibbs()` work at once. These functions add the others:
#'
#' * `install_pyjaba()`: a Python environment with PyTorch, NumPy and SciPy for `cvb()` and `iwvi()` (see
#'   [jaba.torch::install_jaba_py()]).
#' * `install_stan()`: 'cmdstanr', CmdStan when there is none, and 'jaba.nuts' for `nuts()`.
#'
#' @param ... Arguments for [jaba.torch::install_jaba_py()], or for `cmdstanr::install_cmdstan()`.
#' @param repo GitHub repository of 'jaba.nuts'.
#' @return Invisibly `TRUE` (or the Python path for `install_pyjaba()`).
#' @name jaba_installers
#' @export
install_pyjaba <- function(...) {
  jaba.torch::install_jaba_py(...)
}

#' @rdname jaba_installers
#' @export
install_stan <- function(repo = "jiewenTsai/jaba.nuts", ...) {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    utils::install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
  }
  if (is.na(cmdstan_ver())) getExportedValue("cmdstanr", "install_cmdstan")(...)
  if (!requireNamespace("jaba.nuts", quietly = TRUE)) {
    if (requireNamespace("pak", quietly = TRUE)) {
      getExportedValue("pak", "pkg_install")(repo)
    } else if (requireNamespace("remotes", quietly = TRUE)) {
      getExportedValue("remotes", "install_github")(repo)
    } else {
      stop(sprintf("jaba: install 'remotes' or 'pak' first, then remotes::install_github('%s')", repo), call. = FALSE)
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
