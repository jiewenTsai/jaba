# 探索式 CDM（二元、加法主效果）：Q 不給，載荷用 SSVS，納入指標 g 就是估出來的 Q。
# 這是 Jimenez、Balamuta 與 Culpepper（2023）的簡化版：沒有交互作用項、單調下界、序列（ordinal）反應與
# Q 的可識別限制，所以屬性標籤可以對調，比對時先對齊欄

model_ecdm2 <- jaba.ir::jaba_model({
  b0 ~ normal(0, 2, dim = J)
  pg ~ beta(1, 1)
  g1 ~ bernoulli(pg, dim = J)
  g2 ~ bernoulli(pg, dim = J)
  l1 ~ normal(0, sqrt(g1 * v1 + (1 - g1) * v0), dim = J, lower = 0)
  l2 ~ normal(0, sqrt(g2 * v1 + (1 - g2) * v0), dim = J, lower = 0)
  pk ~ beta(1, 1, dim = K)
  alpha ~ bernoulli(p = pk, dim = c(N, K))
  y ~ bernoulli(logit = b0[item] + l1[item] * alpha[person, 1] + l2[item] * alpha[person, 2], observed = TRUE)
})

sim_ecdm2 <- function(N = 800, seed = 7) {
  set.seed(seed)
  K <- 2
  Q <- rbind(c(1, 0), c(1, 0), c(1, 0), c(0, 1), c(0, 1), c(0, 1), c(1, 1), c(1, 1))
  J <- nrow(Q)
  alpha <- matrix(stats::rbinom(N * K, 1, 0.5), N)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  eta <- -1.5 + rowSums((Q * 2.5)[item, ] * alpha[person, ])
  list(y = stats::rbinom(N * J, 1, stats::plogis(eta)), person = person, item = item, N = N, J = J, K = K,
    v0 = 0.01, v1 = 4, Q = Q)
}

test_that("exploratory CDM: exact conditionals for every block", {
  dd <- sim_ecdm2(N = 100)
  cm <- cond_model(model_ecdm2, dd)
  plan <- cond_plan(cm)
  expect_equal(plan$l1$update, "normal")
  expect_equal(plan$g1$update, "discrete")
  expect_equal(plan$alpha$update, "discrete_joint")
  expect_true(all(cond_check_conditionals(cm, plan) < 1e-8))
})

test_that("exploratory CDM: Gibbs recovers Q up to attribute labels", {
  skip_if(!identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  dd <- sim_ecdm2()
  cm <- cond_model(model_ecdm2, dd)
  set.seed(3)
  g <- cond_gibbs(cm, n_iter = 2000, n_burn = 1000, monitor = c("g1", "g2"))
  P <- cbind(colMeans(g$draws[, sprintf("g1[%d]", 1:dd$J)]), colMeans(g$draws[, sprintf("g2[%d]", 1:dd$J)]))
  Qhat <- (P > 0.5) * 1
  agree <- max(sum(Qhat == dd$Q), sum(Qhat[, 2:1] == dd$Q))
  expect_gte(agree, 15)
})
