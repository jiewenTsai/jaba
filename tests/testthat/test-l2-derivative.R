test_that("AD gradient matches numerical gradient (2PL, SR layer)", {
  mod <- make_2pl(lsat7_y())
  test_par <- mod$obj$par + 0.1
  grad_ad <- as.vector(mod$obj$gr(test_par))
  grad_num <- numDeriv::grad(mod$obj$fn, test_par)
  expect_equal(grad_ad, grad_num, tolerance = 1e-5)
})

test_that("AD gradient matches numerical gradient (LCA, marginalized index)", {
  mod <- make_lca(lca_data())
  test_par <- mod$obj$par + 0.05
  grad_ad <- as.vector(mod$obj$gr(test_par))
  grad_num <- numDeriv::grad(mod$obj$fn, test_par)
  expect_equal(grad_ad, grad_num, tolerance = 1e-5)
})
