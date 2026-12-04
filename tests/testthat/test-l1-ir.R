# jaba 前端（R/ir.R、R/dist_spec.R）對 nimble 的剖析結果：
# 節點名稱、決定性與隨機的分類、每個節點的分配、標準化後的參數值都要相同

# nimble 建模式（不編譯），所有未知數給隨機起始值，算出決定性節點
nimble_reference <- function(code, data, constants, inits) {
  m <- suppressMessages(nimble::nimbleModel(code, constants = constants, data = data, inits = inits,
    check = FALSE, calculate = FALSE))
  suppressMessages(m$calculate())
  m
}

# 在第 r 列迴圈格點上求一個參數式的值：變數取 nimble 模式裡的現值
ir_param_value <- function(m, d, expr, r) {
  vals <- lapply(stats::setNames(m$getVarNames(), m$getVarNames()), \(v) m[[v]])
  eval(expr, c(as.list(as.data.frame(d$grid)[r, , drop = FALSE]), vals), list2env(vec_fun, parent = baseenv()))
}

# nimble 的節點圖，收合成只連 IR 也有的節點：經過 lifted_* 等中間節點的邊接起來
nimble_edges <- function(m, keep_names) {
  mp <- m$modelDef$maps
  nm <- mp$graphID_2_nodeName
  vf <- mp$edgesFrom
  vt <- mp$edgesTo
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

expect_ir_edges_match_nimble <- function(ir, m) {
  all_names <- as.character(unlist(lapply(ir$decls, ir_node_names)))
  ours <- paste(all_names[ir$edges$from], "->", all_names[ir$edges$to])
  expect_gt(length(ours), 0)
  expect_setequal(ours, nimble_edges(m, all_names))
}

expect_ir_matches_nimble <- function(code, data, constants = list(), inits = list()) {
  skip_if_not_installed("nimble")
  # nimble 建模式與查節點時會呼叫未加前綴的內部函數，要附加；只在這個函數裡
  withr::local_package("nimble")
  m <- nimble_reference(code, data, constants, inits)
  ir <- bugs_ir(code, c(data, constants))
  stoch <- Filter(\(d) d$kind != "det", ir$decls)
  det <- Filter(\(d) d$kind == "det", ir$decls)
  stoch_nodes <- as.character(unlist(lapply(stoch, ir_node_names)))
  det_nodes <- as.character(unlist(lapply(det, ir_node_names)))
  expect_setequal(stoch_nodes, m$getNodeNames(stochOnly = TRUE, includeData = TRUE))
  # nimble 把分配參數裡的運算式抬升成隱藏的決定性節點（lifted_*）；IR 把運算式留在原處
  nimble_det <- as.character(m$getNodeNames(determOnly = TRUE))
  expect_setequal(det_nodes, grep("^lifted_", nimble_det, value = TRUE, invert = TRUE))
  data_nodes <- as.character(unlist(lapply(Filter(\(d) d$kind == "lik", ir$decls), ir_node_names)))
  expect_setequal(data_nodes, as.character(m$getNodeNames(dataOnly = TRUE)))
  expect_ir_edges_match_nimble(ir, m)
  for (d in stoch) {
    nodes <- ir_node_names(d)
    expect_equal(unique(m$getDistribution(nodes)), d$distributionName)
    # 標準化後的參數值（tau → sd、rate → scale 等）：逐列和 nimble 的 getParam 比
    args <- ir_dist_args(d)
    for (p in names(args)) {
      for (r in seq_along(nodes)) {
        ours <- ir_param_value(m, d, args[[p]], r)
        expect_equal(as.numeric(ours), as.numeric(m$getParam(nodes[r], p)), tolerance = 1e-12,
          label = sprintf("%s: %s of %s", deparse1(d$code), p, nodes[r]))
      }
    }
  }
  invisible(ir)
}

test_that("Seeds: left-hand logit, sd =, dunif", {
  code <- quote({
    alpha0 ~ dnorm(0, sd = 10)
    alpha1 ~ dnorm(0, 1.0E-6)
    sigma ~ dunif(0, 10)
    for (i in 1:N) {
      b[i] ~ dnorm(0, sd = sigma)
      logit(p[i]) <- alpha0 + alpha1 * x1[i] + b[i]
      r[i] ~ dbin(p[i], n[i])
    }
  })
  ir <- expect_ir_matches_nimble(code,
    data = list(r = c(10, 23, 23, 26, 17), n = c(39, 62, 81, 51, 39)),
    constants = list(N = 5, x1 = c(0, 0, 1, 1, 1)),
    inits = list(alpha0 = 0.2, alpha1 = -0.3, sigma = 0.7, b = c(0.1, -0.2, 0.3, 0, 0.5)))
  expect_identical(ir$decls[[5]]$valueExpr[[1]], as.name("ilogit"))
  expect_equal(ir$vars$b$dims, 5L)
})

test_that("alternative parameterizations follow nimble", {
  code <- quote({
    g1 ~ dgamma(2, 0.5)
    g2 ~ dgamma(shape = 2, scale = 3)
    e1 ~ dexp(scale = 2)
    t1 ~ dt(1, 4, 3)
    w1 ~ dweib(2, 0.5)
    w2 ~ dweib(shape = 2, rate = 0.25)
    l1 ~ dlnorm(0, varlog = 4)
    l2 ~ dlogis(0, 2)
    ig ~ dinvgamma(3, 2)
    for (i in 1:N) {
      y[i] ~ dnorm(mu, var = s2)
    }
    mu ~ dnorm(0, 0.01)
    s2 ~ dgamma(1, 1)
  })
  inits <- list(g1 = 1, g2 = 2, e1 = 0.5, t1 = 0.3, w1 = 1.2, w2 = 0.8, l1 = 1.5, l2 = -0.4, ig = 0.9,
    mu = 0.4, s2 = 2.5)
  expect_ir_matches_nimble(code, data = list(y = c(1.2, -0.3, 0.8)), constants = list(N = 3), inits = inits)
})

test_that("nested loops, matrix data and nested indexing", {
  set.seed(3)
  n_person <- 6
  n_item <- 3
  y <- matrix(rbinom(n_person * n_item, 1, 0.5), n_person, n_item)
  wide <- quote({
    for (j in 1:J) {
      a[j] ~ dlnorm(0, sdlog = 1)
      b[j] ~ dnorm(0, sd = 2)
    }
    for (p in 1:P) {
      theta[p] ~ dnorm(0, 1)
      for (j in 1:J) {
        y[p, j] ~ dbern(ilogit(a[j] * (theta[p] - b[j])))
      }
    }
  })
  inits <- list(a = c(1.1, 0.8, 1.4), b = c(-0.5, 0, 0.7), theta = rnorm(n_person))
  ir <- expect_ir_matches_nimble(wide, list(y = y), list(P = n_person, J = n_item), inits)
  expect_equal(ir$vars$y$dims, c(n_person, n_item))
  long <- quote({
    for (j in 1:J) {
      a[j] ~ dlnorm(0, 1)
      b[j] ~ dnorm(0, 0.25)
    }
    for (p in 1:P) {
      theta[p] ~ dnorm(0, 1)
    }
    for (k in 1:K) {
      logit(pr[k]) <- a[item[k]] * (theta[person[k]] - b[item[k]])
      y[k] ~ dbern(pr[k])
    }
  })
  constants <- list(K = length(y), P = n_person, J = n_item, person = rep(seq_len(n_person), n_item),
    item = rep(seq_len(n_item), each = n_person))
  expect_ir_matches_nimble(long, list(y = as.vector(y)), constants, inits)
})

test_that("an inner loop range may depend on the outer loop variable", {
  code <- quote({
    for (i in 1:N) {
      for (j in 1:i) {
        L[i, j] ~ dnorm(0, sd = 1)
      }
    }
  })
  ir <- expect_ir_matches_nimble(code, list(), list(N = 3), list(L = matrix(0.1, 3, 3)))
  expect_equal(ir$decls[[1]]$n_rows, 6L)
  expect_equal(ir$vars$L$dims, c(3L, 3L))
})

test_that("self-referencing declarations give edges between rows of one declaration", {
  code <- quote({
    x[1] ~ dnorm(0, sd = 1)
    for (t in 2:T) {
      x[t] ~ dnorm(rho * x[t - 1], sd = s)
    }
    eta[1] <- 0
    for (k in 2:K) {
      eta[k] <- eta[k - 1] + d[k]
    }
    for (k in 1:K) {
      d[k] ~ dnorm(0, 1)
      y[k] ~ dpois(exp(eta[k] + x[k]))
    }
    rho ~ dunif(-1, 1)
    s ~ dexp(1)
  })
  ir <- expect_ir_matches_nimble(code, list(y = c(1, 0, 3, 2)), list(T = 4, K = 4),
    list(x = c(0.1, -0.2, 0.3, 0), d = c(0, 0.2, -0.1, 0.4), rho = 0.5, s = 0.8))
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

test_that("registered distributions need no nimble registration", {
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

test_that("multivariate distributions are standardized to Cholesky form as in nimble", {
  ir <- bugs_ir(quote({
    for (j in 1:J) b[j, 1:2] ~ dmnorm(mu[1:2], prec = Om[1:2, 1:2])
    Om[1:2, 1:2] ~ dwish(R[1:2, 1:2], 3)
    mu[1:2] ~ dmnorm(z0[1:2], cov = S[1:2, 1:2])
    for (i in 1:N) x[i, 1:2] ~ dmnorm(m[g[i], 1:2], cov = V[g[i], 1:2, 1:2])
    for (k in 1:K) V[k, 1:2, 1:2] ~ dinvwish(S = S[1:2, 1:2], df = 4)
    for (k in 1:K) m[k, 1:2] ~ dmnorm(z0[1:2], cholesky = U[1:2, 1:2], prec_param = 0)
  }), list(J = 3, N = 4, K = 2, g = c(1, 2, 1, 2), R = diag(2), S = diag(2), z0 = c(0, 0), U = diag(2)))
  txt <- vapply(ir$decls, \(d) paste(deparse1(d$targetExpr), deparse1(d$valueExpr)), character(1))
  expect_true("lifted_chol_1[1:2, 1:2] chol(Om[1:2, 1:2])" %in% txt)
  expect_true("b[j, 1:2] dmnorm(mean = mu[1:2], cholesky = lifted_chol_1[1:2, 1:2], prec_param = 1)" %in% txt)
  expect_true("Om[1:2, 1:2] dwish(cholesky = lifted_chol_2[1:2, 1:2], df = 3, scale_param = 0)" %in% txt)
  # 矩陣用到迴圈變數：提升的宣告逐列
  expect_true("lifted_chol_4[i, 1:2, 1:2] chol(V[g[i], 1:2, 1:2])" %in% txt)
  # 同一個矩陣式子共用一筆提升的宣告
  expect_true("V[k, 1:2, 1:2] dinvwish(cholesky = lifted_chol_3[1:2, 1:2], df = 4, scale_param = 1)" %in% txt)
  expect_equal(sum(startsWith(txt, "lifted_chol_3")), 1)
  expect_true("m[k, 1:2] dmnorm(mean = z0[1:2], cholesky = U[1:2, 1:2], prec_param = 0)" %in% txt)
  expect_equal(ir$vars$lifted_chol_4$dims, c(4L, 2L, 2L))
  expect_error(bugs_ir(quote({
    mu[1:2] ~ dmnorm(z0[1:2], cov = S)
  }), list(z0 = c(0, 0), S = diag(2))), "with its ranges")
  expect_error(bugs_ir(quote({
    mu[1:2] ~ dmnorm(z0[1:2], cov = S[1:2, 1:2], prec = S[1:2, 1:2])
  }), list(z0 = c(0, 0), S = diag(2))), "exactly one of")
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
  expect_identical(value_of("y")$valueExpr, quote(dnorm(mean = mu, sd = s, lower_ = 0, upper_ = Inf)))
  expect_identical(value_of("w")$valueExpr, quote(dgamma(shape = 2, scale = 1 / r, lower_ = lo[i], upper_ = hi)))
  expect_false(value_of("cc")$truncated)
  expect_identical(value_of("cc")$valueExpr, quote(dinterval(t = t[i], c = cut[i, 1:2])))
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
