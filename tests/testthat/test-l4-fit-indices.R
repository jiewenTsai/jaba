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

test_that("fit indices with covariates use the conditional saturated model (lavaan fixed.x, FIML)", {
  skip_if_not_installed("lavaan")
  set.seed(5)
  n <- 400
  x <- matrix(rnorm(n * 2), n, 2)
  y1 <- 0.5 + 0.6 * x[, 1] + rnorm(n)
  y2 <- -0.2 + 0.4 * x[, 2] + 0.5 * y1 + 0.2 * x[, 1] + rnorm(n)
  y1[sample(n, 50)] <- NA
  y2[sample(n, 50)] <- NA
  code <- nimbleCode({
    for (i in 1:N) {
      y1[i] ~ dnorm(a[1] + b[1] * x[i, 1], sd = s[1])
      y2[i] ~ dnorm(a[2] + b[2] * x[i, 2] + b[3] * y1[i], sd = s[2])
    }
  })
  md <- jaba(code, constants = list(N = n, x = x), data = list(y1 = y1, y2 = y2),
    inits = list(a = c(0, 0), b = c(0, 0, 0), s = c(1, 1)), fixed = c("a", "b", "s"), log_par = "s",
    random = "y1")
  ours <- jaba_fit_indices(jaba_ml(md), y = cbind(y1, y2), x = x)
  dat <- data.frame(y1 = y1, y2 = y2, x1 = x[, 1], x2 = x[, 2])
  fl <- lavaan::sem("y1 ~ x1\ny2 ~ x2 + y1", data = dat, missing = "ml", fixed.x = TRUE)
  ref <- lavaan::fitMeasures(fl, c("logl", "unrestricted.logl", "chisq", "df", "baseline.chisq", "baseline.df",
    "cfi", "rmsea"))
  expect_equal(unname(ours[c("logLik", "logLik_H1", "chisq", "df", "chisq_base", "df_base", "CFI", "RMSEA")]),
    unname(ref), tolerance = 1e-4)
})
