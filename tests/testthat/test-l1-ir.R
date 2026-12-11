# jaba 前端（R/ir.R、R/dist_spec.R）對 nimble 的剖析結果：節點名稱、決定性與隨機的分類、
# 每個節點的分配、標準化後的參數值都要相同。nimble 的結果事先存在 testdata/nimble_reference.rds
# （bench/golden/make_nimble_reference.R 產生；例子在 helper-ir-cases.R），測試不需要 nimble

# 在第 r 列迴圈格點上求一個參數式的值：變數取 nimble 模式裡的現值
ir_param_value <- function(values, d, expr, r) {
  eval(expr, c(as.list(as.data.frame(d$grid)[r, , drop = FALSE]), values), list2env(vec_fun, parent = baseenv()))
}

# nimble 的節點圖，收合成只連 IR 也有的節點：經過 lifted_* 等中間節點的邊接起來
nimble_edges <- function(graph, keep_names) {
  nm <- graph$node_name
  vf <- graph$from
  vt <- graph$to
  for (pass in 1:10) {
    mid <- unique(vf[!nm[vf] %in% keep_names])
    out <- vf %in% mid
    if (!any(out)) break
    into <- vt %in% mid
    parents <- split(vf[into], vt[into])
    new_from <- unlist(lapply(which(out), \(e) parents[[as.character(vf[e])]]))
    new_to <- unlist(lapply(which(out), \(e) rep(vt[e], length(parents[[as.character(vf[e])]]))))
    vf <- c(vf[!out], new_from)
    vt <- c(vt[!out], new_to)
  }
  keep <- nm[vt] %in% keep_names
  unique(paste(nm[vf[keep]], "->", nm[vt[keep]]))
}

expect_ir_matches_nimble <- function(case_name) {
  cs <- ir_cases()[[case_name]]
  ref <- nimble_reference_data()$ir[[case_name]]
  ir <- bugs_ir(cs$code, c(cs$data, cs$constants))
  stoch <- Filter(\(d) d$kind != "det", ir$decls)
  det <- Filter(\(d) d$kind == "det", ir$decls)
  stoch_nodes <- as.character(unlist(lapply(stoch, ir_node_names)))
  det_nodes <- as.character(unlist(lapply(det, ir_node_names)))
  expect_setequal(stoch_nodes, ref$stoch)
  # nimble 把分配參數裡的運算式抬升成隱藏的決定性節點（lifted_*）；IR 把運算式留在原處
  expect_setequal(det_nodes, grep("^lifted_", ref$det, value = TRUE, invert = TRUE))
  data_nodes <- as.character(unlist(lapply(Filter(\(d) d$kind == "lik", ir$decls), ir_node_names)))
  expect_setequal(data_nodes, ref$data)
  all_names <- as.character(unlist(lapply(ir$decls, ir_node_names)))
  ours <- paste(all_names[ir$edges$from], "->", all_names[ir$edges$to])
  expect_gt(length(ours), 0)
  expect_setequal(ours, nimble_edges(ref$graph, all_names))
  for (d in stoch) {
    nodes <- ir_node_names(d)
    expect_equal(unique(unname(ref$dist[nodes])), d$dist)
    # 標準化後的參數值（tau → sd、rate → scale 等）：逐列和 nimble 的 getParam 比
    args <- ir_dist_args(d)
    for (p in names(args)) {
      for (r in seq_along(nodes)) {
        ours <- ir_param_value(ref$values, d, args[[p]], r)
        expect_equal(as.numeric(ours), unname(ref$params[[nodes[r]]][[p]]), tolerance = 1e-12,
          label = sprintf("%s: %s of %s", deparse1(d$code), p, nodes[r]))
      }
    }
  }
  invisible(ir)
}

test_that("Seeds: left-hand logit, sd =, dunif", {
  ir <- expect_ir_matches_nimble("seeds")
  expect_identical(ir$decls[[5]]$rhs[[1]], as.name("ilogit"))
  expect_equal(ir$vars$b$dims, 5L)
})

test_that("alternative parameterizations follow nimble", {
  expect_ir_matches_nimble("parameterizations")
})

test_that("nested loops, matrix data and nested indexing", {
  ir <- expect_ir_matches_nimble("irt_wide")
  expect_equal(ir$vars$y$dims, c(6, 3))
  expect_ir_matches_nimble("irt_long")
})

test_that("an inner loop range may depend on the outer loop variable", {
  ir <- expect_ir_matches_nimble("triangle")
  expect_equal(ir$decls[[1]]$n_rows, 6L)
  expect_equal(ir$vars$L$dims, c(3L, 3L))
})

test_that("self-referencing declarations give edges between rows of one declaration", {
  ir <- expect_ir_matches_nimble("self_reference")
  x_rows <- ir$gid0[2] + 1:3
  expect_true(all(c(x_rows[1], x_rows[2]) %in% ir$edges$from[ir$edges$to %in% x_rows]))
})

test_that("statement order does not change the IR's computation order", {
  code <- quote({
    y ~ dnorm(mu, sd = 1)
    mu <- b0 + b1
    b1 ~ dnorm(0, 1)
    b0 ~ dnorm(0, 1)
  })
  ir <- bugs_ir(code, list(y = 1))
  expect_equal(ir$order[1], 2L)
  expect_equal(ir_summary(ir)$kind, c("lik", "det", "prior", "prior"))
})

test_that("registered distributions need no registration elsewhere", {
  old <- .jaba_reg$dist
  on.exit(.jaba_reg$dist <- old)
  jaba_register(dist = list(dmylaplace = function(x, location, scale) -log(2 * scale) - abs(x - location) / scale))
  ir <- bugs_ir(quote({
    y ~ dmylaplace(0, scale = 2)
  }), list(y = 1))
  expect_equal(names(ir_dist_args(ir$decls[[1]])), c("location", "scale"))
})

test_that("unsupported constructs give clear errors", {
  expect_error(bugs_ir(quote({
    x ~ dfoo(1)
  }), list()), "unknown distribution dfoo")
  expect_error(bugs_ir(quote({
    x ~ dnorm(0, 1, 2)
  }), list()), "too many arguments")
  expect_error(bugs_ir(quote({
    x ~ dnorm(0, prec = 1)
  }), list()), "no parameter `prec`")
  expect_error(bugs_ir(quote({
    for (i in 1:2) {
      x ~ dnorm(0, 1)
    }
  }), list()), "more than once")
})

test_that("multivariate distributions take the matrix itself", {
  ir <- bugs_ir(quote({
    for (j in 1:J) b[j, 1:2] ~ dmnorm(mu[1:2], prec = Om[1:2, 1:2])
    Om[1:2, 1:2] ~ dwish(R[1:2, 1:2], 3)
    mu[1:2] ~ dmnorm(z0[1:2], cov = S[1:2, 1:2])
    for (i in 1:N) x[i, 1:2] ~ dmnorm(m[g[i], 1:2], cov = V[g[i], 1:2, 1:2])
    for (k in 1:K) V[k, 1:2, 1:2] ~ dinvwish(S = S[1:2, 1:2], df = 4)
    for (k in 1:K) m[k, 1:2] ~ dmnorm(z0[1:2], cholesky = U[1:2, 1:2], prec_param = 0)
    W[1:2, 1:2] ~ dinvwish(R = S[1:2, 1:2], df = 5)
  }), list(J = 3, N = 4, K = 2, g = c(1, 2, 1, 2), R = diag(2), S = diag(2), z0 = c(0, 0), U = diag(2)))
  txt <- vapply(ir$decls, \(d) paste(deparse1(d$lhs), deparse1(d$rhs)), character(1))
  expect_true("b[j, 1:2] dmnorm(mean = mu[1:2], cov = inverse(Om[1:2, 1:2]))" %in% txt)
  expect_true("Om[1:2, 1:2] dwish(df = 3, scale = inverse(R[1:2, 1:2]))" %in% txt)
  expect_true("mu[1:2] dmnorm(mean = z0[1:2], cov = S[1:2, 1:2])" %in% txt)
  expect_true("x[i, 1:2] dmnorm(mean = m[g[i], 1:2], cov = V[g[i], 1:2, 1:2])" %in% txt)
  expect_true("V[k, 1:2, 1:2] dinvwish(df = 4, scale = S[1:2, 1:2])" %in% txt)
  expect_true("m[k, 1:2] dmnorm(mean = z0[1:2], cov = t(U[1:2, 1:2]) %*% U[1:2, 1:2])" %in% txt)
  expect_true("W[1:2, 1:2] dinvwish(df = 5, scale = inverse(S[1:2, 1:2]))" %in% txt)
  # 沒有額外的決定性宣告
  expect_false(any(vapply(ir$decls, \(d) d$type == "determ", logical(1))))
  expect_error(bugs_ir(quote({
    mu[1:2] ~ dmnorm(z0[1:2], cov = S[1:2, 1:2], prec = S[1:2, 1:2])
  }), list(z0 = c(0, 0), S = diag(2))), "exactly one of")
  expect_error(bugs_ir(quote({
    mu[1:2] ~ dmnorm(z0[1:2], cholesky = S[1:2, 1:2], prec_param = 2)
  }), list(z0 = c(0, 0), S = diag(2))), "must be 0 or 1")
})

test_that("multivariate densities match their definitions", {
  set.seed(5)
  a <- matrix(rnorm(9), 3)
  s_mat <- crossprod(a) + diag(3)
  w <- crossprod(matrix(rnorm(15), 5))
  x <- rnorm(3)
  m <- rnorm(3)
  # 多變量常態：直接寫的密度
  dev <- x - m
  ref_mvn <- -0.5 * (3 * log(2 * pi) + determinant(s_mat)$modulus + sum(dev * solve(s_mat, dev)))
  expect_equal(vec_dist$dmnorm(x, m, s_mat), as.numeric(ref_mvn), tolerance = 1e-10)
  # Wishart(df, scale)：log 密度和 E[x] = df * scale 的定義
  df <- 6
  lmg <- 3 * 2 / 4 * log(pi) + sum(lgamma(df / 2 + (1 - 1:3) / 2))
  ref_w <- (df - 4) / 2 * log(det(w)) - sum(diag(solve(s_mat, w))) / 2 - df * 3 / 2 * log(2) -
    df / 2 * log(det(s_mat)) - lmg
  expect_equal(vec_dist$dwish(w, df, s_mat), ref_w, tolerance = 1e-10)
  # 逆 Wishart：x ~ IW(df, Ψ) 等價於 x^{-1} ~ W(df, Ψ^{-1})，差 Jacobian |x|^{-(p+1)}
  expect_equal(vec_dist$dinvwish(w, df, s_mat), vec_dist$dwish(solve(w), df, solve(s_mat)) - 4 * log(det(w)),
    tolerance = 1e-10)
})

test_that("T() and dinterval() are standardized as in nimble", {
  ir <- bugs_ir(quote({
    for (i in 1:N) y[i] ~ T(dnorm(mu, sd = s), 0, )
    for (i in 1:N) w[i] ~ T(dgamma(2, rate = r), lo[i], hi)
    for (i in 1:N) {
      cc[i] ~ dinterval(t[i], cut[i, 1:2])
      t[i] ~ dweib(2, lambda)
    }
  }), list(N = 3, lo = c(0, 1, 2), hi = 9, cut = matrix(1:6, 3), y = c(1, 2, 3), cc = c(0, 1, 2)))
  value_of <- \(v) ir$decls[[match(v, vapply(ir$decls, `[[`, character(1), "target"))]]
  expect_true(value_of("y")$truncated)
  expect_identical(value_of("y")$rhs, quote(dnorm(mean = mu, sd = s, lower_ = 0, upper_ = Inf)))
  expect_identical(value_of("w")$rhs, quote(dgamma(shape = 2, scale = 1 / r, lower_ = lo[i], upper_ = hi)))
  expect_false(value_of("cc")$truncated)
  expect_identical(value_of("cc")$rhs, quote(dinterval(t = t[i], c = cut[i, 1:2])))
  # 截斷界裡的 lo[i] 是 w 的讀取：界是資料也要記在參考裡
  expect_true("lo" %in% vapply(value_of("w")$refs, `[[`, character(1), "var"))
})

test_that("a parameter without a prior gets its dimensions from inits", {
  ir <- bugs_ir(quote({
    for (i in 1:2) {
      y[i] ~ dnorm(beta[i], 1)
    }
  }), list(y = c(1, 2)), inits = list(beta = c(0, 0, 0)))
  expect_false(ir$vars$beta$defined)
  expect_equal(ir$vars$beta$dims, 3L)
  expect_setequal(ir$reads$elem[ir$reads$var == "beta"], 1:2)
})

test_that("generated quantities get role gen and stay out of the objective", {
  gq_code <- quote({
    mu ~ dnorm(0, sd = 10)
    s ~ dexp(1)
    for (i in 1:N) {
      m[i] <- mu + x[i]
      y[i] ~ dnorm(m[i], sd = s)
    }
    m_new <- mu + 5
    y_new ~ dnorm(m_new, sd = s)
    gap <- m_new - mu
  })
  dat <- list(y = c(0.3, 1.2, -0.4, 2.1), x = c(0, 1, 0, 1))
  ir <- parse_model(gq_code, list(N = 4), list(y = dat$y), list(mu = 0, s = 1))$ir
  role <- ir_row_role(ir)
  target_of <- vapply(ir$decls, `[[`, character(1), "target")[ir$row_decl]
  expect_true(all(role[target_of %in% c("m_new", "y_new", "gap")] == "gen"))
  expect_true(all(role[target_of == "m"] == "det"))
  expect_true(all(role[target_of %in% c("mu", "s")] == "latent"))
  expect_true(all(role[target_of == "y"] == "obs"))
  mod <- jaba(gq_code, data = list(y = dat$y), constants = list(N = 4, x = dat$x),
    inits = list(mu = 0, s = 1), fixed = c("mu", "s"), log_par = "s")
  code_txt <- paste(mod$code_text, collapse = "\n")
  expect_false(grepl("m_new <-", code_txt, fixed = TRUE))
  expect_false(grepl("gap <-", code_txt, fixed = TRUE))
  par <- c(mu = 0.5, s = log(1.3))
  nll_ref <- -sum(dnorm(dat$y, 0.5 + dat$x, 1.3, log = TRUE))
  expect_equal(mod$obj$fn(par), nll_ref, tolerance = 1e-12)
  # 生成量仍可在事後由 IR 算出
  fit <- jaba_ml(mod)
  vals <- jaba_values(fit)
  expect_equal(vals$gap, 5, tolerance = 1e-12)
})

test_that("marginalizing a Markov chain of classes is refused with the reason", {
  hmm <- quote({
    for (k in 1:2) {
      A[k, 1:2] ~ ddirch(alpha[1:2])
      mu[k] ~ dnorm(0, sd = 5)
    }
    for (i in 1:N) {
      z[i, 1] ~ dcat(delta[1:2])
      y[i, 1] ~ dnorm(mu[z[i, 1]], sd = 1)
      for (t in 2:T) {
        z[i, t] ~ dcat(A[z[i, t - 1], 1:2])
        y[i, t] ~ dnorm(mu[z[i, t]], sd = 1)
      }
    }
  })
  dat <- list(y = matrix(rnorm(12), 4, 3), N = 4, T = 3, alpha = c(1, 1), delta = c(0.5, 0.5))
  expect_error(jaba(hmm, data = dat, latent = list(sum = "z"), method = "ml"), "Markov chain")
})

test_that("a data matrix indexed by loop variables is read row by row, not as a cross product", {
  # compare-kits：beta[sid[i, k - 1]] 曾被當成 sid 的子矩陣（n_rows² 個元素），P 500 時建物件吃掉 40 GB 以上
  x <- matrix(1:6, 2, 3)
  expect_equal(ir_elementwise_bracket(x, c(1, 2, 2), c(1, 3, 2)), c(1L, 6L, 4L))
  expect_equal(ir_elementwise_bracket(x, 2, 1:3), c(2L, 4L, 6L))
  expect_equal(ir_elementwise_bracket(1:5, 2:3), 2:3)
  code <- quote({
    for (p in 1:P) {
      z[p] ~ dnorm(0, sd = 1)
      for (i in 1:J) {
        for (k in 1:2) {
          eta[p, i, k] <- z[p] - beta[sid[i, k]]
        }
        y[p, i] ~ dbern(ilogit(eta[p, i, 1] + eta[p, i, 2]))
      }
    }
    for (s in 1:S) {
      beta[s] ~ dnorm(0, sd = 3)
    }
  })
  set.seed(1)
  n_p <- 200
  sid <- matrix(c(1, 2, 3, 3, 4, 5), 3, 2)
  y <- matrix(rbinom(n_p * 3, 1, 0.5), n_p, 3)
  b <- jaba(code, constants = list(P = n_p, J = 3, S = 5, sid = sid), data = list(y = y),
    inits = list(beta = rep(0, 5)), fixed = "beta", sr = "z")
  rows <- b$ir$decls[[which(vapply(b$ir$decls, `[[`, character(1), "target") == "eta")]]$n_rows
  refs <- b$ir$decls[[which(vapply(b$ir$decls, `[[`, character(1), "target") == "eta")]]$refs
  beta_ref <- refs[[which(vapply(refs, `[[`, character(1), "var") == "beta")]]
  expect_equal(lengths(beta_ref$axes), rows)
  expect_true(is.finite(b$obj$fn(b$obj$par)))
})
