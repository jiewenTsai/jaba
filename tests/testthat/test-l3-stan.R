# jaba_stan()（tmbstan）的防呆。只跑幾十個 iteration：這裡測的是介面，不是後驗

test_that("jaba_stan() with laplace = TRUE and no inner layer falls back to FALSE", {
  skip_if_not_installed("tmbstan")
  skip_on_cran()
  y_cnt <- c(2, 5, 3, 0, 4, 6, 1, 3)
  code_pg <- quote({
    lambda ~ dgamma(2, 1)
    for (i in 1:N) {
      y[i] ~ dpois(lambda)
    }
  })
  md <- jaba(code_pg, data = list(y = y_cnt), constants = list(N = length(y_cnt)),
    inits = list(lambda = 3), fixed = "lambda", log_par = "lambda", bayes = TRUE)
  expect_message(
    fit <- suppressWarnings(jaba_stan(md, chains = 1, iter = 60, warmup = 30, laplace = TRUE, refresh = 0)),
    "same as FALSE"
  )
  expect_match(fit$method, "laplace = FALSE")
  expect_equal(nrow(fit$draws), 30)
})
