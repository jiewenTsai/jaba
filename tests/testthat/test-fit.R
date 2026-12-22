# 仿 luz 的介面（R/fit.R）：步驟、ctx、回呼

model_rasch <- jaba.ir::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

# 自己寫的 b 的抽樣（Polya-Gamma）：正確的版本，以及把 y - 1/2 寫成 y 的錯誤版本
pg_step <- function(kappa_shift) {
  function(ctx) {
    v <- ctx$values
    person <- ctx$data$person
    item <- ctx$data$item
    omega <- cond_draw_pg(1, v$theta[person] - v$b[item])
    prec <- 1 / 1.5^2 + rowsum(omega, item)[, 1]
    num <- rowsum(omega * v$theta[person] - (v$y - kappa_shift), item)[, 1]
    ctx$values$b <- stats::rnorm(length(prec), num / prec, 1 / sqrt(prec))
  }
}

test_that("without own steps and callbacks cond_fit() is cond_gibbs() and cond_ecm()", {
  d <- sim_2pl(N = 80, J = 5, seed = 2)
  cm <- cond_model(model_2pl, d)
  set.seed(3)
  a <- cond_gibbs(cm, n_iter = 60, n_burn = 60, mh = "rw")
  set.seed(3)
  b <- cond_fit(cond_setup(cm, "gibbs", mh = "rw"), n_iter = 60, n_burn = 60)
  expect_identical(a$draws, b$draws)
  expect_null(b$records)
  e0 <- cond_ecm(cm, prior = "ml")
  e1 <- cond_fit(cond_setup(cm, "ecm", prior = "ml"))
  expect_identical(e0$values, e1$values)
  expect_identical(e0$objective, e1$objective)
})

test_that("callbacks that only look do not change the draws or the ECM path", {
  d <- sim_2pl(N = 80, J = 5, seed = 2)
  cm <- cond_model(model_2pl, d)
  seen <- cond_callback(
    on_step_end = function(ctx) ctx$log("step", ctx$step),
    on_iter_end = function(ctx) ctx$log("a1", ctx$values$a[1]))
  set.seed(3)
  a <- cond_gibbs(cm, n_iter = 40, n_burn = 40, mh = "rw")
  set.seed(3)
  b <- cond_fit(cond_setup(cm, "gibbs", mh = "rw"), n_iter = 40, n_burn = 40, callbacks = seen)
  expect_identical(a$draws, b$draws)
  # 每次掃描都走過每個步驟一次，順序和 cond_steps() 相同
  steps <- cond_steps(cond_setup(cm, "gibbs", mh = "rw"))$step
  expect_identical(unlist(b$records$step), rep(steps, 80))
  expect_equal(b$records$a1[41:80], unname(b$draws[, "a[1]"]))
  # newton = FALSE：每 25 次迭代的 ECME 跳躍不是一輪 ECM，回呼看不到它
  e0 <- cond_ecm(cm, prior = "ml", accelerate = FALSE, newton = FALSE)
  e1 <- cond_fit(cond_setup(cm, "ecm", prior = "ml", accelerate = FALSE, newton = FALSE),
    callbacks = cond_callback_history())
  expect_identical(e0$values, e1$values)
  # 每一輪記一次，目標函數就是 fit 的軌跡，而且不下降
  expect_equal(e1$records$objective, e1$objective[-1])
  expect_gt(min(diff(e1$records$objective)), -1e-8)
  expect_equal(dim(e1$records$b), c(e1$n_steps, d$J))
  expect_null(e1$setup$ctx)
})

test_that("the printed steps follow the plan", {
  d <- sim_2pl(N = 60, J = 4, seed = 2)
  cm <- cond_model(model_2pl, d)
  g <- cond_steps(cond_setup(cm, "gibbs"))
  expect_identical(g$step, c("(augment)", "a", "b", "theta", "(linked groups)", "(group moves)"))
  expect_true(all(nzchar(g$about)))
  e <- cond_steps(cond_setup(cm, "ecm"))
  expect_identical(e$step, c("(E)", "a", "b"))
  expect_identical(e$update, c("E", "normal", "normal"))
  expect_output(print(cond_setup(cm, "gibbs")), "one Gibbs sweep, 6 steps")
  # 同一題的斜率與截距在 ECM 合成一步
  p <- sim_poly(N = 120, J = 4, K = 3, type = "gpcm")
  ep <- cond_steps(cond_setup(cond_model(model_gpcm, p), "ecm"))
  expect_true("newton_group" %in% ep$update)
  # MH 區塊：先整組提議，再逐區塊
  gp <- cond_steps(cond_setup(cond_model(model_gpcm, p), "gibbs"))
  expect_identical(gp$update[1], "newton")
})

test_that("an own Gibbs step gives the same posterior and passes the Geweke test; a wrong one fails", {
  skip_if(!identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  d <- sim_2pl(N = 200, J = 5, seed = 4)
  d$log_t <- NULL
  cm <- cond_model(model_rasch, d)
  s <- set_step(cond_setup(cm, "gibbs"), "b", pg_step(0.5), about = "my Polya-Gamma draw")
  tab <- cond_steps(s)
  expect_identical(tab$update[tab$step == "b"], "custom")
  # 自己的步驟排在擴充變數之前
  expect_lt(which(tab$step == "b"), which(tab$step == "(augment)"))
  set.seed(5)
  own <- cond_fit(s, n_iter = 4000, n_burn = 500)
  set.seed(6)
  ref <- cond_gibbs(cm, n_iter = 4000, n_burn = 500)
  cols <- paste0("b[", 1:5, "]")
  z <- (colMeans(own$draws[, cols]) - colMeans(ref$draws[, cols])) /
    sqrt(apply(own$draws[, cols], 2, jaba.cond:::batch_mcse)^2 + apply(ref$draws[, cols], 2, jaba.cond:::batch_mcse)^2)
  expect_lt(max(abs(z)), z_max)

  small <- sim_2pl(N = 30, J = 4, seed = 7)
  small$log_t <- NULL
  cs <- cond_setup(cond_model(model_rasch, small), "gibbs")
  set.seed(8)
  ok <- cond_geweke(set_step(cs, "b", pg_step(0.5)), n_iter = 6000, n_forward = 6000, n_warmup = 300)
  expect_lt(max(abs(ok$z)), z_max)
  set.seed(8)
  wrong <- cond_geweke(set_step(cs, "b", pg_step(0)), n_iter = 6000, n_forward = 6000, n_warmup = 300)
  expect_gt(max(abs(wrong$z)), 8)
  # 用 cond_log_conditional() 寫的隨機漫步
  rw <- function(ctx) {
    old <- ctx$values
    new <- old
    new$b <- old$b + stats::rnorm(length(old$b), 0, 0.4)
    ok <- log(stats::runif(length(old$b))) < cond_log_conditional(ctx, "b", new) - cond_log_conditional(ctx, "b", old)
    ctx$values$b[ok] <- new$b[ok]
  }
  set.seed(9)
  mh <- cond_geweke(set_step(cs, "b", rw), n_iter = 6000, n_forward = 6000, n_warmup = 300)
  expect_lt(max(abs(mh$z)), z_max)
})

test_that("an own CM step reaches the same ML solution", {
  d <- sim_2pl(N = 300, J = 5, seed = 4)
  d$log_t <- NULL
  cm <- cond_model(model_rasch, d)
  newton_b <- function(ctx) {
    v <- ctx$values
    w <- ctx$weights
    z <- ctx$nodes[, 1]
    Y <- matrix(v$y, ncol = length(v$b))
    for (j in seq_along(v$b)) {
      p <- stats::plogis(z - v$b[j])
      grad <- -sum(Y[, j]) + sum(w %*% p)
      hess <- -sum(w %*% (p * (1 - p)))
      ctx$values$b[j] <- v$b[j] - grad / hess
    }
  }
  s <- set_step(cond_setup(cm, "ecm", prior = "ml", accelerate = FALSE, tol = 1e-10), "b", newton_b)
  expect_identical(cond_steps(s)$update, c("E", "custom"))
  own <- cond_fit(s)
  ref <- cond_ecm(cm, prior = "ml", tol = 1e-10)
  expect_true(own$converged)
  # 自己的步驟讀原始資料：不合併相同的人
  expect_null(own$n_patterns)
  expect_equal(nrow(own$weights), d$N)
  expect_lt(max(abs(own$values$b - ref$values$b)), 1e-4)
  expect_gt(min(diff(own$objective)), -1e-8)
  chk <- cond_check_ecm(own)
  expect_lt(chk$gradient, 1e-3)
})

test_that("a callback can stop the fit", {
  d <- sim_2pl(N = 80, J = 5, seed = 2)
  cm <- cond_model(model_2pl, d)
  stop_at <- function(k) cond_callback(on_iter_end = function(ctx) if (ctx$iter >= k) ctx$stop <- TRUE)
  g <- cond_fit(cond_setup(cm, "gibbs", mh = "rw"), n_iter = 50, n_burn = 20, callbacks = stop_at(30))
  expect_equal(nrow(g$draws), 10)
  e <- cond_fit(cond_setup(cm, "ecm", accelerate = FALSE), callbacks = stop_at(4))
  expect_equal(e$n_steps, 4)
  expect_false(e$converged)
})

test_that("mistakes in own steps are reported", {
  d <- sim_2pl(N = 40, J = 4, seed = 2)
  cm <- cond_model(model_2pl, d)
  s <- cond_setup(cm, "gibbs", mh = "rw")
  expect_error(set_step(s, "bb", function(ctx) NULL), "no block named bb")
  expect_error(set_step(s, "b", function() NULL), "function of `ctx`")
  expect_error(cond_setup(cm, "gibbs", prior = "ml"), "unknown setting")
  expect_error(cond_fit(s, callbacks = list(function(ctx) NULL)), "cond_callback")
  run <- function(f) cond_fit(set_step(s, "b", f), n_iter = 3, n_burn = 3)
  expect_error(run(function(ctx) ctx$values$b <- 1), "must keep length 4")
  expect_error(run(function(ctx) ctx$values$b[1] <- Inf), "not finite")
  expect_error(run(function(ctx) ctx$values$y[1] <- 1 - ctx$values$y[1]), "it is data")
  expect_error(cond_draw_pg(1, c(0, Inf)), "finite")
})

test_that("ECM moves when a probability reaches 0 or 1 at some nodes", {
  # 互補 log-log 連結寫成一般的式子：能力很高的節點上 1 - p 在數值上是 0，對數概似是 -Inf。
  # 以前這些節點的權重 0 乘上 -Inf 變成 NaN，CM 步不動，卻回報收斂
  set.seed(1)
  N <- 300
  J <- 5
  b0 <- seq(-1, 1, length.out = J)
  d <- list(N = N, J = J, person = rep(seq_len(N), J), item = rep(seq_len(J), each = N))
  d$y <- stats::rbinom(N * J, 1, 1 - exp(-exp(stats::rnorm(N)[d$person] - b0[d$item])))
  model <- jaba.ir::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(1 - exp(-exp(theta[person] - b[item])), observed = TRUE)
  })
  cm <- cond_model(model, d)
  fit <- cond_ecm(cm, prior = "ml")
  # 不合併、不加速的路徑要到同一個解
  plain <- cond_ecm(cm, prior = "ml", collapse = FALSE, accelerate = FALSE)
  expect_lt(max(abs(fit$values$b - plain$values$b)), 1e-3)
  expect_true(fit$converged)
  expect_gt(fit$iterations, 3)
  expect_lt(max(abs(fit$values$b - b0)), 0.4)
  expect_lt(cond_check_ecm(fit)$gradient, 1e-2)
})
