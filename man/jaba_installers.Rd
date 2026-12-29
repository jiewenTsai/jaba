\name{jaba_installers}
\alias{jaba_installers}
\alias{install_pyjaba}
\alias{install_tmbstan}
\alias{install_tmbstanr}
\alias{install_jaba_nuts}
\title{Install optional heavy runtimes for \code{jaba} on demand}
\usage{
install_pyjaba(...)

install_tmbstan(
  repo = "jiewenTsai/jaba.nuts",
  install_cran_deps = TRUE,
  repos = getOption("repos"),
  ...
)

install_tmbstanr(...)

install_jaba_nuts(...)
}
\arguments{
\item{...}{Arguments forwarded to \code{\link[jaba.torch]{install_jaba_py}} or \code{install_tmbstan()}.}

\item{repo}{GitHub repository for \code{jaba.nuts} (default \code{"jiewenTsai/jaba.nuts"}).}

\item{install_cran_deps}{Logical; install missing CRAN dependencies (\code{RTMB}, \code{rstan}, \code{tmbstan}) before installing \code{jaba.nuts}.}

\item{repos}{CRAN repository URL(s) passed to \code{\link[utils]{install.packages}}.}
}
\value{
Invisibly returns \code{TRUE} on success (or the configured Python executable path for \code{install_pyjaba()}).
}
\description{
Follows the \code{cmdstanr} lazy-runtime pattern: installing \code{jaba} requires neither Python nor Stan/RTMB so \code{jaba.rcpp} (\code{ecm()}, \code{gibbs()}) works out of the box. Use \code{install_pyjaba()} to enable PyTorch inference (\code{cvb()}, \code{iwvi()}) and \code{install_tmbstan()} (aliases \code{install_tmbstanr()}, \code{install_jaba_nuts()}) to enable RTMB + \code{tmbstan} HMC/NUTS (\code{nuts()}).
}
