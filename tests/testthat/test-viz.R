test_that("a model is drawn from its graph plan, coloured by the update of each block", {
  d <- sim_2pl(N = 30, J = 4)
  cm <- cond_model(model_2pl, d)
  # 瘦身過的 IR 沒有宣告順序，圖要從計畫來；計畫也不能把整份 IR 帶回來
  expect_null(cm$graph_plan$ir)
  mm <- cond_mermaid(cm)
  expect_match(mm, "^flowchart TD")
  expect_match(mm, "n_theta((\"theta [30]<br/>normal (quadrature)\"))", fixed = TRUE)
  expect_match(mm, "n_a --> n_y", fixed = TRUE)
  expect_match(cond_mermaid(cm, direction = "LR"), "^flowchart LR")

  dag <- cond_dot(cm, view = "dag", rankdir = "LR")
  expect_match(dag, "rankdir=LR", fixed = TRUE)
  expect_no_match(dag, "style=dashed", fixed = TRUE)
  # a、b、theta 在 y 的宣告裡碰面：三條道德邊
  moral <- cond_dot(cm, view = "moral")
  expect_identical(lengths(regmatches(moral, gregexpr("dir=none", moral, fixed = TRUE))), 3L)

  tf <- tempfile(fileext = ".png")
  grDevices::png(tf, width = 640, height = 480)
  res <- tryCatch(plot(cm), finally = grDevices::dev.off())
  unlink(tf)
  expect_setequal(res$nodes$id, c("a", "b", "theta", "y"))
  expect_identical(res$nodes$role[match("theta", res$nodes$id)], "normal, quadrature")
})

test_that("a block without a closed form is marked", {
  d <- sim_2pl(N = 30, J = 4)
  m <- jaba.ir::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  cm <- cond_model(m, d)
  plan <- cond_plan(cm)
  gd <- jaba.cond:::model_graph_data(cm, "plan")
  i <- match("a", gd$nodes$id)
  expect_identical(gd$nodes$role[i], plan$a$update)
  open <- !plan$a$update %in% jaba.cond:::viz_closed_updates
  expect_identical(gd$nodes$fill[i], if (open) "#FFF5F5" else "#E6FFFA")
})
