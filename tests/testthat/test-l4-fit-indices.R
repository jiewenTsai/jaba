test_that("fit indices match lavaan for a one-factor CFA, complete and with missing values (FIML)", {
  skip_if_not_installed("lavaan")
  set.seed(21)
  n <- 300
  f <- rnorm(n)
  y <- sapply(c(1, 0.8, 0.6, 0.7), \(l) l * f + rnorm(n, 0, 0.7))
  y[, 4] <- y[, 4] + 0.25 * y[, 3]
  colnames(y) <- paste0("y", 1:4)
  code <- nimbleCode({
    lam[1] <- 1
    for (j in 2:4) {
      lam[j] <- l[j - 1]
    }
    for (i in 1:N) {
      z[i] ~ dnorm(0, sd = 1)
      for (j in 1:4) {
        y[i, j] ~ dnorm(nu[j] + lam[j] * sf * z[i], sd = s[j])
      }
    }
  })
  fit_one <- function(dat) {
    md <- jaba(code, constants = list(N = nrow(dat)), data = list(y = dat),
      inits = list(nu = rep(0, 4), l = rep(1, 3), sf = 1, s = rep(1, 4)),
      fixed = c("nu", "l", "sf", "s"), log_par = c("sf", "s"), random = "z")
    jaba_fit_indices(jaba_ml(md), y = dat)
  }
  ref_one <- function(dat, missing) {
    fl <- lavaan::cfa("f =~ y1 + y2 + y3 + y4", data = as.data.frame(dat), meanstructure = TRUE,
      missing = missing)
    lavaan::fitMeasures(fl, c("logl", "unrestricted.logl", "chisq", "df", "cfi", "tli", "rmsea",
      "rmsea.ci.lower", "rmsea.ci.upper", "aic", "bic"))
  }
  ours <- fit_one(y)
  ref <- ref_one(y, "listwise")
  expect_equal(unname(ours[c("logLik", "logLik_H1", "chisq", "df", "CFI", "TLI", "RMSEA", "RMSEA_lower",
    "RMSEA_upper", "AIC", "BIC")]), unname(ref), tolerance = 1e-4)
  y_na <- y
  y_na[sample(length(y_na), 120)] <- NA
  ours_na <- fit_one(y_na)
  ref_na <- ref_one(y_na, "ml")
  expect_equal(unname(ours_na[c("logLik", "logLik_H1", "chisq", "df", "CFI", "TLI", "RMSEA")]),
    unname(ref_na[c("logl", "unrestricted.logl", "chisq", "df", "cfi", "tli", "rmsea")]), tolerance = 1e-4)
})
