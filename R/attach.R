# Core attachment logic for the jaba meta-package (tidyverse-style).

jaba_core_pkgs <- function() c("jaba.graph", "jaba.rcpp", "jaba.torch")
jaba_opt_pkgs  <- function() c("jaba.nuts")

is_attached <- function(pkg) {
  paste0("package:", pkg) %in% search()
}

attach_one <- function(pkg) {
  if (is_attached(pkg)) return(invisible(TRUE))
  if (!requireNamespace(pkg, quietly = TRUE)) return(invisible(FALSE))
  suppressPackageStartupMessages(
    attachNamespace(pkg)
  )
  invisible(TRUE)
}

pkg_ver_str <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) return(NA_character_)
  as.character(utils::packageVersion(pkg))
}

.onAttach <- function(libname, pkgname) {
  core <- jaba_core_pkgs()
  for (pk in core) {
    if (!is_attached(pk)) {
      tryCatch(
        suppressPackageStartupMessages(
          do.call("library", list(pk, character.only = TRUE, warn.conflicts = FALSE, quietly = TRUE))
        ),
        error = function(e) NULL
      )
    }
  }
  nuts_ok <- requireNamespace("jaba.nuts", quietly = TRUE)
  if (nuts_ok && !is_attached("jaba.nuts")) {
    tryCatch(
      suppressPackageStartupMessages(
        do.call("library", list("jaba.nuts", character.only = TRUE, warn.conflicts = FALSE, quietly = TRUE))
      ),
      error = function(e) NULL
    )
  }

  py_ok <- tryCatch(isTRUE(jaba.torch::jaba_py_available()), error = function(e) FALSE)
  ver_self <- as.character(utils::packageVersion("jaba"))

  lines <- c(
    sprintf("-- Attaching jaba ecosystem (%s) --", ver_self),
    sprintf("  v jaba.graph %-7s (jaba_model, jaba_graph, jaba_data, fit)", pkg_ver_str("jaba.graph")),
    sprintf("  v jaba.rcpp  %-7s (ecm, gibbs -- ready, zero external deps)", pkg_ver_str("jaba.rcpp")),
    sprintf(
      "  v jaba.torch %-7s (cvb, iwvi -- Python/PyTorch: %s)",
      pkg_ver_str("jaba.torch"),
      if (py_ok) "ready" else "not configured; run install_pyjaba()"
    ),
    if (nuts_ok) {
      sprintf("  v jaba.nuts  %-7s (nuts -- RTMB + tmbstan ready)", pkg_ver_str("jaba.nuts"))
    } else {
      "  o jaba.nuts          (optional -- run install_tmbstan() for RTMB + Stan NUTS)"
    }
  )
  packageStartupMessage(paste(lines, collapse = "\n"))
}
