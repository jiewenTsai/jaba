# 所有節點一次求值，和逐節點迴圈的結果相同；宣告層級的圖

test_that("all-node evaluation equals the per-node loop (objective, weights, normal CM step)", {
  cases <- list(list(model_hodina, sim_hodina(N = 40)), list(model_dina, sim_dina(N = 40)),
    list(model_sem_q, sim_sem()), list(model_lca, sim_lca()))
  for (cs in cases) {
    cm <- cond_model(cs[[1]], cs[[2]])
    plan <- cond_plan(cm)
    set.seed(1)
    v <- jitter_values(cm, cm$values)
    su <- ecm_setup(cm, plan, "map", NULL)
    su2 <- su
    su2$stacked <- node_stack(su, v)
    o1 <- ecm_objective(cm, su, v)
    o2 <- ecm_objective(cm, su2, v)
    expect_equal(o2$value, o1$value, tolerance = 1e-12)
    expect_equal(o2$weights, o1$weights, tolerance = 1e-12)
    for (b in plan[su$params]) {
      if (b$update != "normal") next
      expect_equal(cm_normal(cm, su2, b, v, o1$weights)[[b$var]], cm_normal(cm, su, b, v, o1$weights)[[b$var]],
        tolerance = 1e-12)
    }
  }
})

test_that("the declaration graph keeps deterministic nodes and parent-child links", {
  g <- cond_graph(cond_model(model_hodina, sim_hodina(N = 20)))
  n <- g$nodes
  expect_equal(n$type[n$target == "mastery"], "determ")
  expect_equal(n$parents[n$target == "alpha"], "lam, theta, bk")
  expect_equal(n$children[n$target == "alpha"], "mastery")
  expect_true(all(c("mastery", "one_minus_slip", "guess") %in% strsplit(n$parents[n$target == "y"], ", ")[[1]]))
  expect_output(print(g), "determ \\(inlined\\)")
})
