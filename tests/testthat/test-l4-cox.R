test_that("Cox regression as a counting-process Poisson model equals coxph (Breslow ties)", {
  skip_if_not_installed("survival")
  set.seed(6)
  n <- 80
  x <- rnorm(n)
  w <- rbinom(n, 1, 0.5)
  t <- round(rexp(n, exp(0.5 * x - 0.4 * w)), 1) + 0.1
  event <- rbinom(n, 1, 0.8)
  tk <- sort(unique(t[event == 1]))
  long <- do.call(rbind, lapply(seq_len(n), \(i) {
    k <- which(tk <= t[i])
    if (length(k) == 0) return(NULL)
    data.frame(id = i, k = k, dn = as.integer(event[i] == 1 & tk[k] == t[i]))
  }))
  code <- nimbleCode({
    for (r in 1:R) {
      dn[r] ~ dpois(exp(b[1] * x[id[r]] + b[2] * w[id[r]] + lh[k[r]]))
    }
  })
  md <- jaba(code, constants = list(R = nrow(long), x = x, w = w, id = long$id, k = long$k),
    data = list(dn = long$dn), inits = list(b = c(0, 0), lh = rep(-3, length(tk))), fixed = c("b", "lh"))
  fit <- jaba_ml(md)
  cph <- survival::coxph(survival::Surv(t, event) ~ x + w, ties = "breslow")
  expect_equal(unname(fit$par[1:2]), unname(coef(cph)), tolerance = 1e-5)
  expect_equal(summary(fit)$se[1:2], unname(sqrt(diag(vcov(cph)))), tolerance = 1e-4)
  # 剖面：Poisson 的最大對數概似 = 部分對數概似 + sum(d_k log d_k) - D
  d_k <- tabulate(match(t[event == 1], tk), length(tk))
  expect_equal(-fit$nll, cph$loglik[2] + sum(d_k * log(d_k)) - sum(d_k), tolerance = 1e-6)
})
