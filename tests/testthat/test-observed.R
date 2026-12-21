# 觀測資料的定義域檢查（該錯就錯）與截斷常數在遠尾的精度

m_bern <- jaba.ir::jaba_model({
  b ~ normal(0, 2, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
d_bern <- list(N = 3, J = 2, person = c(1, 1, 2, 2, 3, 3), item = c(1, 2, 1, 2, 1, 2), y = c(0, 1, 1, 1, 0, 1))

test_that("out-of-support observed data stop with a message", {
  expect_s3_class(cond_model(m_bern, d_bern), "jaba_cond")
  d <- d_bern; d$y[3] <- 2
  expect_error(cond_model(m_bern, d), "observed y has values above 1")
  d$y[3] <- 0.5
  expect_error(cond_model(m_bern, d), "non-integer")
  m_pois <- jaba.ir::jaba_model({
    s ~ gamma(2, 1)
    x ~ poisson(s, observed = TRUE)
  })
  expect_error(cond_model(m_pois, list(x = c(1, -2, 3))), "below 0")
  expect_error(cond_model(m_pois, list(x = c(1, 2.5, 3))), "non-integer")
  m_ln <- jaba.ir::jaba_model({
    s ~ gamma(2, 1)
    x ~ lognormal(0, s, observed = TRUE)
  })
  expect_error(cond_model(m_ln, list(x = c(1, 0, 3))), "not above 0")
})

test_that("truncation mass stays accurate far in either tail", {
  entry <- jaba.cond:::dist_entry("dnorm")
  a <- list(mean = 0, sd = 1)
  for (b in list(list(lower = 40, upper = 41), list(lower = -41, upper = -40), list(lower = -1, upper = 2))) {
    got <- jaba.cond:::log_trunc_mass(entry, b, a)
    ref <- if (b$lower > 0) {
      lu <- pnorm(b$lower, lower.tail = FALSE, log.p = TRUE)
      lu + log(-expm1(pnorm(b$upper, lower.tail = FALSE, log.p = TRUE) - lu))
    } else if (b$upper < 0) {
      lu <- pnorm(b$upper, log.p = TRUE)
      lu + log(-expm1(pnorm(b$lower, log.p = TRUE) - lu))
    } else log(pnorm(b$upper) - pnorm(b$lower))
    expect_true(is.finite(got))
    expect_equal(got, ref, tolerance = 1e-12)
  }
  # 直接相減會在這裡變成 log(0) = -Inf
  expect_equal(log(pnorm(41) - pnorm(40)), -Inf)
})
