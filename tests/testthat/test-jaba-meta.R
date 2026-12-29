test_that("jaba meta-package attaches core family and runs ecm() out of the box", {
  tbl <- jaba_packages()
  expect_true(is.data.frame(tbl))
  expect_true(all(c("jaba", "jaba.graph", "jaba.rcpp", "jaba.torch", "jaba.nuts") %in% tbl$package))
  expect_true(all(tbl$installed[tbl$package %in% c("jaba", "jaba.graph", "jaba.rcpp", "jaba.torch")]))

  sr <- capture.output(res <- jaba_sitrep())
  expect_true(any(grepl("jaba ecosystem", sr)))
  expect_true(is.list(res))

  # End-to-end 1-line workflow with zero Python / Stan needed
  set.seed(1)
  N <- 40L; J <- 5L
  Y <- matrix(rbinom(N * J, 1L, plogis(outer(rnorm(N), seq(-1, 1, length.out = J), "-"))), N, J)
  d <- jaba_data(Y, quiet = TRUE)
  m <- jaba_model({
    b     ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y     ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  g <- jaba_graph(m, d)
  f <- suppressWarnings(suppressMessages(fit(g, ecm())))
  expect_true(f$converged)
  expect_length(coef(f), J)
})
