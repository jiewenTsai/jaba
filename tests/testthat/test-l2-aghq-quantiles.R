# aghq_summary() 的分位數：u 尺度算好再轉回 x。只有上界時 x = upper − exp(u) 是遞減，轉回後要排序
# （jaba.torch 研究組 2026-12-07 回報：q025 和 q975 對調）。用一個偏態的假格點檢查兩種界限
test_that("quantiles keep their order for a parameter with only an upper bound", {
  gh <- gh_rule(5)
  u <- 0.3 + 0.5 * gh$nodes
  skew <- 1 + 0.3 * gh$nodes
  w <- gh$weights * skew / sum(gh$weights * skew)
  quad <- list(nodesandweights = data.frame(theta1 = u, weights = w, logpost_normalized = 0))
  optres <- list(mode = 0.3, hessian = matrix(4))
  s_up <- aghq_summary(quad, optres, outer_transform(-Inf, 0), "v", k = 5, quantiles = "skew")
  s_lo <- aghq_summary(quad, optres, outer_transform(0, Inf), "v", k = 5, quantiles = "skew")
  expect_true(s_up$q025 < s_up$q500 && s_up$q500 < s_up$q975)
  expect_true(s_lo$q025 < s_lo$q500 && s_lo$q500 < s_lo$q975)
  # x = −exp(u) 和 x = exp(u) 互為鏡像：上界版的分位數是下界版的負值，順序反過來
  expect_equal(c(s_up$q025, s_up$q500, s_up$q975), -c(s_lo$q975, s_lo$q500, s_lo$q025))
})
