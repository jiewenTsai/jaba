# 值空間變換（transform.R）：產生的目標函數、oracle、jaba_values() 共用同一組函數，
# 所以 oracle 比不到變換本身。這裡直接檢查每種變換：forward 與 backward 互逆，jac 等於數值 log|det J|

num_log_det <- function(f, th) {
  jac <- numDeriv::jacobian(f, th)
  as.numeric(determinant(jac, logarithm = TRUE)$modulus)
}

test_that("log transform: round trip and Jacobian", {
  tr <- value_tr$log
  info <- list(idx = c(1, 3))
  x0 <- c(2, 9, 0.5)
  th <- tr$forward(x0, info, "s")
  back <- tr$backward(th, x0 * 0 + 9, info)
  expect_equal(back$x[c(1, 3)], c(2, 0.5))
  expect_equal(back$jac, num_log_det(\(t) tr$backward(t, x0, info)$x[c(1, 3)], th), tolerance = 1e-7)
})

test_that("simplex transform: round trip and Jacobian of the first K - 1 coordinates", {
  tr <- value_tr$simplex
  # 兩個節點：一個 3 類、一個 4 類，放在同一個變數裡
  info <- list(blocks = list(1:3, 4:7))
  x0 <- c(0.2, 0.5, 0.3, 0.1, 0.4, 0.3, 0.2)
  th <- tr$forward(x0, info, "p")
  expect_length(th, 5)
  back <- tr$backward(th, numeric(7), info)
  expect_equal(back$x, x0)
  free_coords <- \(t) tr$backward(t, numeric(7), info)$x[c(1, 2, 4, 5, 6)]
  expect_equal(back$jac, num_log_det(free_coords, th), tolerance = 1e-7)
  expect_error(tr$forward(c(0, 0.5, 0.5), list(blocks = list(1:3)), "p"), "positive starting values")
})

test_that("log-Cholesky transform: round trip and Jacobian of the lower triangle", {
  tr <- value_tr$pd
  p <- 3
  lt <- which(lower.tri(diag(p), diag = TRUE))
  info <- list(blocks = list(list(pos = 1:9, p = p, lt = lt, dg = which(lt %in% ((seq_len(p) - 1) * (p + 1) + 1)))))
  sig <- matrix(c(2, 0.5, 0.3, 0.5, 1, 0.2, 0.3, 0.2, 1.5), 3)
  th <- tr$forward(as.vector(sig), info, "S")
  back <- tr$backward(th, numeric(9), info)
  expect_equal(matrix(back$x, 3), sig)
  vech <- \(t) tr$backward(t, numeric(9), info)$x[lt]
  expect_equal(back$jac, num_log_det(vech, th), tolerance = 1e-7)
})

test_that("ir_layer() picks the transform from the prior and the layers", {
  wish <- make_wish(TRUE)
  tr <- wish$ir$layer$transform
  kinds <- vapply(tr, `[[`, character(1), "kind")
  expect_true("pd" %in% kinds)
  conj <- make_conj(conj_data())
  kinds_c <- vapply(conj$ir$layer$transform, `[[`, character(1), "kind")
  expect_true(all(kinds_c %in% c("identity", "log")))
})
