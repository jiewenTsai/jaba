# R 內嵌語法（實驗中，未匯出）：PyMC／Stan 風格的向量化寫法 → BUGS 宣告 → bugs_ir()
#
#   model_2pl <- jaba_model({
#     a <- lognormal(0, 1, dim = n_item)
#     b <- normal(0, 2, dim = n_item)
#     theta <- normal(0, 1, dim = n_person) |> integrate("quadrature")
#     eta <- a[item] * (theta[person] - b[item])
#     y ~ bernoulli(logit = eta)
#   })
#   fit <- jaba(model_2pl, data = list(y = , item = , person = , n_item = , n_person = ))
#
# 四種敘述：
# - x <- 分配(..., dim = n)：未知數（dim 省略是純量）
# - x <- 分配(...) |> integrate("方法")：同上，並指定積分方式（quadrature、grid、laplace、sum）
# - x <- 式子：決定性
# - y ~ 分配(...)：觀測，y 在 data 裡
# 不能寫 for 迴圈：每個敘述是向量化的。長度 n 的敘述翻成 for (i in 1:n)，
# 式子裡長度 n 的名稱加上 [i]（a[item] 變成 a[item[i]]），長度 1 的不動
#
# R 剖析時就把 x |> f(m) 改寫成 f(x, m)，所以這裡看到的是 integrate(分配, "方法")

#' Build a model with the embedded R syntax (experimental)
#'
#' @param expr A `{ ... }` block of statements (see the top of R/dsl.R).
#' @return An object of class `jaba_dsl`, accepted by `jaba()`.
#' @noRd
jaba_model <- function(expr) {
  structure(list(expr = substitute(expr), env = parent.frame()), class = "jaba_dsl")
}

# 分配：引數名稱（PyMC／Stan 的名稱，依位置順序）與翻成 BUGS 的函數（引數是已翻好的式子）
dsl_dists <- list(
  normal = list(args = c("mu", "sigma"), bugs = \(a) call("dnorm", a$mu, sd = a$sigma)),
  lognormal = list(args = c("mu", "sigma"), bugs = \(a) call("dlnorm", a$mu, sdlog = a$sigma)),
  half_normal = list(args = "sigma", bugs = \(a) call("T", call("dnorm", 0, sd = a$sigma), 0, Inf)),
  student_t = list(args = c("nu", "mu", "sigma"), bugs = \(a) call("dt", mu = a$mu, sigma = a$sigma, df = a$nu)),
  exponential = list(args = "lam", bugs = \(a) call("dexp", a$lam)),
  gamma = list(args = c("alpha", "beta"), bugs = \(a) call("dgamma", a$alpha, a$beta)),
  beta = list(args = c("alpha", "beta"), bugs = \(a) call("dbeta", a$alpha, a$beta)),
  uniform = list(args = c("lower", "upper"), bugs = \(a) call("dunif", a$lower, a$upper)),
  bernoulli = list(args = c("p", "logit"), bugs = \(a) call("dbern", dsl_prob(a, "bernoulli"))),
  binomial = list(args = c("n", "p", "logit"), bugs = \(a) call("dbin", dsl_prob(a, "binomial"), a$n)),
  poisson = list(args = c("mu", "log"), bugs = \(a) {
    if (!xor(is.null(a$mu), is.null(a$log))) stop("jaba_model: poisson() needs exactly one of mu = and log =", call. = FALSE)
    call("dpois", if (is.null(a$log)) a$mu else call("exp", a$log))
  })
)

# 機率參數：p = 或 logit = 擇一（logit 寫成 ilogit()，jaba 會在 logit 尺度上計算）
dsl_prob <- function(a, dist) {
  if (!xor(is.null(a$p), is.null(a$logit))) stop(sprintf("jaba_model: %s() needs exactly one of p = and logit =", dist), call. = FALSE)
  if (is.null(a$p)) call("ilogit", a$logit) else a$p
}

# integrate() 的方法 → jaba() 的 latent 名稱（同 latent = list(...) 的別名）
dsl_methods <- c("quadrature", "grid", "laplace", "sum")

# 一個敘述 → list(kind = "unknown"／"determ"／"obs", name, dist（分配呼叫，已依名稱對好引數）, dim, method, value)
dsl_statement <- function(s) {
  if (!is.call(s) || !(identical(s[[1]], as.name("<-")) || identical(s[[1]], as.name("~")))) {
    stop("jaba_model: each statement is `x <- ...` or `y ~ ...`; for loops are not allowed (write the statement vectorized): ",
      deparse1(s), call. = FALSE)
  }
  lhs <- s[[2]]
  if (!is.name(lhs)) stop("jaba_model: the left side must be a plain name, not ", deparse1(lhs), call. = FALSE)
  name <- as.character(lhs)
  rhs <- s[[3]]
  method <- NULL
  if (is.call(rhs) && identical(rhs[[1]], as.name("integrate"))) {
    if (length(rhs) != 3 || !is.character(rhs[[3]]) || !rhs[[3]] %in% dsl_methods) {
      stop(sprintf("jaba_model: write `%s <- dist(...) |> integrate(\"method\")` with method one of %s", name,
        paste0("\"", dsl_methods, "\"", collapse = ", ")), call. = FALSE)
    }
    method <- rhs[[3]]
    rhs <- rhs[[2]]
  }
  is_dist <- is.call(rhs) && is.name(rhs[[1]]) && as.character(rhs[[1]]) %in% names(dsl_dists)
  if (identical(s[[1]], as.name("~"))) {
    if (!is_dist) stop("jaba_model: the right side of `~` must be a distribution: ", deparse1(s), call. = FALSE)
    if (!is.null(method)) stop("jaba_model: observed data cannot be integrated: ", deparse1(s), call. = FALSE)
    return(c(list(kind = "obs", name = name), dsl_match(rhs)))
  }
  if (is_dist) return(c(list(kind = "unknown", name = name, method = method), dsl_match(rhs)))
  if (!is.null(method)) stop("jaba_model: integrate() applies to a distribution: ", deparse1(s), call. = FALSE)
  list(kind = "determ", name = name, value = rhs)
}

# 分配呼叫的引數依名稱對好（位置引數依 dsl_dists 的順序），dim 另外取出
dsl_match <- function(rhs) {
  dist <- as.character(rhs[[1]])
  spec <- dsl_dists[[dist]]
  args <- as.list(rhs)[-1]
  nm <- names(args) %||% rep("", length(args))
  dim <- args[["dim"]]
  args <- args[nm != "dim"]
  nm <- nm[nm != "dim"]
  bad <- setdiff(nm[nm != ""], spec$args)
  if (length(bad) > 0) {
    stop(sprintf("jaba_model: %s() has no argument %s; its arguments are %s, dim", dist, paste(bad, collapse = ", "),
      paste(spec$args, collapse = ", ")), call. = FALSE)
  }
  free <- setdiff(spec$args, nm)
  pos <- which(nm == "")
  if (length(pos) > length(free)) stop(sprintf("jaba_model: too many arguments in %s()", dist), call. = FALSE)
  nm[pos] <- free[seq_along(pos)]
  names(args) <- nm
  list(dist = dist, args = args, dim = dim)
}

# 名稱 → 長度：資料與常數看值；未知數看 dim；決定性看式子
dsl_length <- function(e, len) {
  if (is.numeric(e) || is.logical(e)) return(length(e))
  if (is.name(e)) {
    v <- as.character(e)
    if (is.null(len[[v]])) stop(sprintf("jaba_model: `%s` is used before it is defined (and is not in `data`)", v), call. = FALSE)
    return(len[[v]])
  }
  if (!is.call(e)) return(1L)
  if (identical(e[[1]], as.name("["))) {
    if (length(e) != 3) stop("jaba_model: index with one vector, as in a[item]: ", deparse1(e), call. = FALSE)
    # 被索引的名稱也要已經定義
    dsl_length(e[[2]], len)
    return(dsl_length(e[[3]], len))
  }
  if (identical(e[[1]], as.name("("))) return(dsl_length(e[[2]], len))
  n <- vapply(as.list(e)[-1], dsl_length, integer(1), len = len)
  n_max <- max(c(1L, n))
  if (any(n != 1L & n != n_max)) {
    stop(sprintf("jaba_model: lengths %s do not match in %s", paste(unique(n), collapse = " and "), deparse1(e)), call. = FALSE)
  }
  n_max
}

# 長度 n 的敘述：長度 n 的名稱加上 [i]，索引式裡也一樣（a[item] → a[item[i]]）
dsl_index <- function(e, len, n, i) {
  if (n == 1L) return(e)
  if (is.name(e)) {
    v <- as.character(e)
    k <- len[[v]] %||% 1L
    if (k == n) return(call("[", e, i))
    if (k == 1L) return(e)
    stop(sprintf("jaba_model: `%s` has length %d where length %d is needed; index it, as in %s[index]", v, k, n, v), call. = FALSE)
  }
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("["))) {
    if (dsl_length(e[[3]], len) == 1L) return(e)
    e[[3]] <- dsl_index(e[[3]], len, n, i)
    return(e)
  }
  for (k in seq_along(e)[-1]) e[[k]] <- dsl_index(e[[k]], len, n, i)
  e
}

dsl_wrap_loop <- function(stmt, n, i) {
  if (n == 1L) return(stmt)
  call("for", i, call(":", 1L, as.integer(n)), stmt)
}

#' The embedded syntax to BUGS code
#'
#' @param model A `jaba_dsl` object.
#' @param data Named list of data and constants.
#' @return list(code = BUGS `{` call, latent = list(method = names) or NULL)
#' @noRd
dsl_to_bugs <- function(model, data) {
  body <- model$expr
  if (!is.call(body) || !identical(body[[1]], as.name("{"))) stop("jaba_model: write the model as a { ... } block", call. = FALSE)
  stmts <- lapply(as.list(body)[-1], dsl_statement)
  defined <- vapply(stmts, `[[`, character(1), "name")
  dup <- unique(defined[duplicated(defined)])
  if (length(dup) > 0) stop("jaba_model: defined more than once: ", paste(dup, collapse = ", "), call. = FALSE)
  # 迴圈變數：不和任何名稱重複
  taken <- c(all.names(body), names(data))
  i <- as.name(Find(\(v) !v %in% taken, c("i", "j", "k", paste0("i", 1:100))))
  len <- lapply(data, \(x) length(x))
  env <- list2env(data, parent = model$env)
  out <- list()
  latent <- list()
  for (s in stmts) {
    if (s$kind == "obs" && is.null(data[[s$name]])) {
      stop(sprintf("jaba_model: `%s ~ ...` is observed, so `%s` must be in `data`", s$name, s$name), call. = FALSE)
    }
    if (s$kind != "obs" && !is.null(data[[s$name]])) {
      stop(sprintf("jaba_model: `%s` is in `data`; observed variables are written `%s ~ ...`", s$name, s$name), call. = FALSE)
    }
    n <- switch(s$kind,
      obs = len[[s$name]],
      determ = dsl_length(s$value, len),
      unknown = if (is.null(s$dim)) 1L else as.integer(eval(s$dim, env)))
    if (length(n) != 1 || is.na(n) || n < 1) stop(sprintf("jaba_model: dim of `%s` must be one positive number", s$name), call. = FALSE)
    if (s$kind != "obs") len[[s$name]] <- n
    lhs <- if (n == 1L) as.name(s$name) else call("[", as.name(s$name), i)
    if (s$kind == "determ") {
      stmt <- call("<-", lhs, dsl_index(s$value, len, n, i))
    } else {
      # 先查名稱都有定義；長度不合時由 dsl_index() 指出是哪個名稱
      lapply(s$args, dsl_length, len = len)
      a <- lapply(s$args, dsl_index, len = len, n = n, i = i)
      stmt <- call("~", lhs, dsl_dists[[s$dist]]$bugs(a))
    }
    out <- c(out, list(dsl_wrap_loop(stmt, n, i)))
    if (!is.null(s$method)) latent[[s$method]] <- c(latent[[s$method]], s$name)
  }
  list(code = as.call(c(list(as.name("{")), out)), latent = if (length(latent) > 0) latent)
}
