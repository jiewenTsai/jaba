# 每個分配的翻譯對照 nimble 未編譯的 calculate()（獨立實作）：bayes = TRUE、沒有內層時 -fn 就是 nimble 的
# logProb 總和。nimble 的值事先存在 testdata/nimble_reference.rds（例子在 helper-ir-cases.R）
test_that("univariate densities match nimble's calculate()", {
  ref <- nimble_reference_data()$density
  for (nm in names(density_cases())) {
    cs <- density_cases()[[nm]]
    md <- jaba(cs$code, data = cs$data, inits = cs$inits, fixed = cs$fixed, bayes = TRUE)
    # -fn = logProb + log Jacobian（logit、log、單純形等轉換）；nimble 的 logProb 不含 Jacobian
    jac <- transform_values(md$ir, md$obj$par)$jac
    expect_equal(-md$obj$fn(md$obj$par) - jac, ref[[nm]], tolerance = 1e-8, label = nm)
  }
})

test_that("an sr grid outside the prior support is refused", {
  code <- quote({
    for (i in 1:N) {
      th[i] ~ dunif(0, 1)
      y[i] ~ dbin(th[i], 5)
    }
    mu ~ dnorm(0, 1)
  })
  expect_error(jaba(code, data = list(y = c(1, 3, 4)), constants = list(N = 3), inits = list(mu = 0),
    fixed = "mu", sr = "th"), "outside the support")
})
