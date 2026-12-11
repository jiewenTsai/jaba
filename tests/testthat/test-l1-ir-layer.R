# ir_layer()：層次是 IR 上的轉換，不經 codegen 就能檢查每一列的角色

glmm_code <- quote({
  beta ~ dnorm(0, sd = 10)
  sigma ~ dunif(0, 10)
  for (g in 1:G) u[g] ~ dnorm(0, sd = sigma)
  for (i in 1:N) {
    eta[i] <- beta + u[group[i]]
    y[i] ~ dbern(ilogit(eta[i]))
  }
  gap <- beta - sigma
})

glmm_ir <- function() {
  dat <- list(y = c(0, 1, 1, 0, 1, 1))
  consts <- list(N = 6, G = 2, group = c(1, 1, 1, 2, 2, 2))
  list(ir = parse_model(glmm_code, consts, dat, list(beta = 0, sigma = 1, u = c(0, 0)))$ir, data = dat)
}

layer_of <- function(ir, v) unique(ir$layer$row_layer[ir_var_rows(ir, v)])

test_that("ir_layer() gives each row its role: data, layers, deterministic, out", {
  g <- glmm_ir()
  ir_ml <- ir_layer(g$ir, g$data, fixed = c("beta", "sigma"), random = "u")
  expect_identical(layer_of(ir_ml, "y"), "data")
  expect_identical(layer_of(ir_ml, "u"), "random")
  expect_identical(layer_of(ir_ml, "eta"), "determ")
  # ML：fixed 的先驗不進目標函數；gap 是生成量
  expect_identical(layer_of(ir_ml, "beta"), "out")
  expect_identical(layer_of(ir_ml, "gap"), "out")
  ir_b <- ir_layer(g$ir, g$data, fixed = c("beta", "sigma"), sr = "u", bayes = TRUE)
  expect_identical(layer_of(ir_b, "beta"), "fixed")
  expect_identical(layer_of(ir_b, "u"), "sr")
  expect_identical(ir_b$layer$vars$sr, "u")
  expect_equal(ir_b$layer$idx$u, 1:2)
})

test_that("ir_layer() does not change the IR it is given", {
  g <- glmm_ir()
  ir1 <- ir_layer(g$ir, g$data, fixed = c("beta", "sigma"), random = "u")
  expect_null(g$ir$layer)
  expect_false(is.null(ir1$layer))
})

test_that("illegal layers are refused by ir_layer() before any code is generated", {
  g <- glmm_ir()
  expect_error(ir_layer(g$ir, g$data, fixed = c("beta", "sigma", "u"), random = "u"), "in both")
  expect_error(ir_layer(g$ir, g$data, fixed = "beta", random = "u"), "sigma has a prior")
})

test_that("the rows of a marginalized variable get the role marginalize", {
  lca <- make_lca(lca_data(n = 30))
  ir <- lca$ir
  z <- ir$layer$vars$marginalize
  expect_length(z, 1)
  expect_identical(layer_of(ir, z), "marginalize")
})
