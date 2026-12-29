\name{jaba_packages}
\alias{jaba_packages}
\alias{jaba_sitrep}
\title{Inspect packages and backend readiness in the \code{jaba} ecosystem}
\usage{
jaba_packages(include_self = TRUE)

jaba_sitrep()
}
\arguments{
\item{include_self}{Logical; include the \code{jaba} meta-package itself (default \code{TRUE}).}
}
\value{
\code{jaba_packages()} returns a data frame of ecosystem packages, installation status, versions, attachment status, and roles. \code{jaba_sitrep()} prints a unified status report and invisibly returns a list with \code{packages}, \code{python_available}, and \code{nuts_available}.
}
\description{
Lists packages in the \code{jaba} psychometric modeling family (\code{jaba.graph}, \code{jaba.rcpp}, \code{jaba.torch}, \code{jaba.nuts}) and reports readiness of optional Python/PyTorch and RTMB/\code{tmbstan} runtimes.
}
