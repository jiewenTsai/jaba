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
    jaba.torch = "PyTorch 3-layer variational()",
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
#' worker (`jaba.torch` / `pyjaba`), and the samplers for `nuts()` (`jaba.nuts`).
#'
#' @return Invisibly returns a list with `packages`, `python_available`, and `nuts_available`.
#' @export
jaba_sitrep <- function() {
  tbl <- jaba_packages(include_self = TRUE)
  py_ok <- tryCatch(isTRUE(jaba.torch::jaba_py_available()), error = function(e) FALSE)
  stan <- cmdstan_ver()
  pie <- pkg_ver_str("nutpieR")
  nuts_ok <- requireNamespace("jaba.nuts", quietly = TRUE) && !(is.na(stan) && is.na(pie))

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
    has <- c(nutpie = pie, CmdStan = stan)
    has <- has[!is.na(has)]
    cat(sprintf("  v Samplers of `jaba.nuts`: %s\n", paste(names(has), has, collapse = ", ")))
  } else {
    cat("  o Samplers of `jaba.nuts`: not installed -> run install_nuts()\n")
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
#' * `install_pyjaba()`: a Python environment with PyTorch, NumPy and SciPy for `variational()` (see
#'   [jaba.torch::install_jaba_py()]).
#' * `install_nuts()`: 'jaba.nuts', and all that `nuts()` needs: 'nutpieR', and CmdStan unless `cmdstan = FALSE`. It says what is
#'   missing and asks first.
#'
#' @param ... Arguments for [jaba.torch::install_jaba_py()], or for `jaba.nuts::install_nuts()`.
#' @param repo GitHub repository of 'jaba.nuts'.
#' @return Invisibly `TRUE` (or the Python path for `install_pyjaba()`).
#' @name jaba_installers
#' @export
install_pyjaba <- function(...) {
  jaba.torch::install_jaba_py(...)
}

#' @rdname jaba_installers
#' @export
install_nuts <- function(..., repo = "jiewenTsai/jaba.nuts") {
  if (!requireNamespace("jaba.nuts", quietly = TRUE)) {
    how <- Filter(\(p) requireNamespace(p, quietly = TRUE), c("pak", "remotes"))[1L]
    if (is.na(how)) stop(sprintf("jaba: install 'remotes' or 'pak' first, then remotes::install_github('%s')", repo), call. = FALSE)
    if (!requireNamespace("cmdstanr", quietly = TRUE)) {
      utils::install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
    }
    getExportedValue(how, if (how == "pak") "pkg_install" else "install_github")(repo)
  }
  works <- getExportedValue("jaba.nuts", "install_nuts")(...)
  if (!is_attached("jaba.nuts")) {
    suppressPackageStartupMessages(
      do.call("library", list("jaba.nuts", character.only = TRUE, warn.conflicts = FALSE, quietly = TRUE))
    )
  }
  invisible(works)
}

# Keep CRAN/R CMD check happy that core Imports are referenced in code
.jaba_core_anchor <- function() {
  list(jaba.graph::jaba_graph, jaba.rcpp::ecm, jaba.torch::variational)
}
