# 階段 0 原型：中介表示 → 向量化 RTMB 函數
# 每個 v[i, j] 參考換成 v[.ix_k]：.ix_k 是在迴圈格點上算好的線性位置（行優先，和 R 陣列一致）

fun_table <- list(ilogit = quote(plogis), expit = quote(plogis), icloglog = quote(icloglog),
  phi = quote(pnorm), pow = quote(`^`))

icloglog <- function(x) 1 - exp(-exp(x))

# 對數密度：只用 RTMB 支援的運算；x 是向量，參數已經對齊成同長度或長度 1
log_density <- list(
  dnorm = function(x, mean, sd) dnorm(x, mean, sd, log = TRUE),
  dlnorm = function(x, meanlog, sdlog) dnorm(log(x), meanlog, sdlog, log = TRUE) - log(x),
  dlogis = function(x, location, scale) {
    z <- (x - location) / scale
    -z - log(scale) - 2 * log(1 + exp(-z))
  },
  dbin = function(x, prob, size) dbinom(x, size, prob, log = TRUE),
  dbinom = function(x, prob, size) dbinom(x, size, prob, log = TRUE),
  dbern = function(x, prob) dbinom(x, 1, prob, log = TRUE),
  dpois = function(x, lambda) dpois(x, lambda, log = TRUE),
  dunif = function(x, min, max) 0 * x - log(max - min),
  dgamma = function(x, shape, rate) dgamma(x, shape, 1 / rate, log = TRUE)
)

# 線性位置：各軸的索引向量 → 一個整數向量
linear_index <- function(cols, dims) {
  if (length(cols) == 0) return(NULL)
  lin <- cols[[1]]
  stride <- 1L
  for (a in seq_along(cols)[-1]) {
    stride <- stride * dims[a - 1]
    lin <- lin + (cols[[a]] - 1L) * stride
  }
  lin
}

# 把運算式裡的 v[...] 換成 v[.ix_k]，函數名稱換成 R／RTMB 的版本
rewrite_expr <- function(e, ref_names) {
  if (!is.call(e)) return(e)
  if (identical(e[[1]], as.name("["))) {
    key <- paste(deparse(e), collapse = "")
    return(call("[", e[[2]], as.name(ref_names[[key]])))
  }
  fn <- as.character(e[[1]])
  if (fn %in% names(fun_table)) e[[1]] <- fun_table[[fn]]
  for (k in seq_along(e)[-1]) e[[k]] <- rewrite_expr(e[[k]], ref_names)
  e
}

# 中介表示 → list(f = RTMB 函數, parameters = 起始值, code_text = 程式碼)
ir_to_rtmb <- function(ir, data, start = list()) {
  env <- new.env(parent = asNamespace("RTMB"))
  env$icloglog <- icloglog
  for (nm in names(data)) assign(nm, data[[nm]], envir = env)
  lines <- character()
  unknowns <- Filter(\(v) !v$data, ir$vars)
  det_vars <- unique(vapply(Filter(\(d) d$kind == "det", ir$decls), `[[`, character(1), "target"))
  par_vars <- setdiff(names(unknowns), det_vars)
  for (v in det_vars) lines <- c(lines, sprintf("%s <- RTMB::AD(numeric(%d))", v, prod(ir$vars[[v]]$dims)))
  for (v in par_vars) lines <- c(lines, sprintf("%s <- pars[[\"%s\"]]", v, v))
  n_ix <- 0
  for (id in ir$order) {
    d <- ir$decls[[id]]
    ref_names <- list()
    for (r in d$refs) {
      key <- paste(deparse(r$expr), collapse = "")
      if (!is.null(ref_names[[key]]) || length(r$cols) == 0) next
      n_ix <- n_ix + 1
      ix_name <- sprintf(".ix%d", n_ix)
      assign(ix_name, linear_index(r$cols, ir$vars[[r$var]]$dims), envir = env)
      ref_names[[key]] <- ix_name
    }
    target_key <- paste(deparse(d$refs[[1]]$expr), collapse = "")
    target <- if (length(d$refs[[1]]$cols) == 0) as.name(d$target) else
      call("[", as.name(d$target), as.name(ref_names[[target_key]]))
    if (d$kind == "det") {
      value <- rewrite_expr(d$args$value, ref_names)
      if (!is.na(d$link)) value <- call(link_table[[d$link]], value)
      lines <- c(lines, paste(deparse(call("<-", target, value), width.cutoff = 500), collapse = " "))
    } else {
      args <- lapply(d$args, rewrite_expr, ref_names = ref_names)
      dens <- as.call(c(list(call("$", as.name(".dens"), as.name(d$dist)), x = target), args))
      lines <- c(lines, sprintf(".ll <- .ll + sum(%s)", paste(deparse(dens, width.cutoff = 500), collapse = " ")))
    }
  }
  # 密度函數要在 RTMB 的環境下找 dnorm 等，才會用到 AD 版本（不是 stats::dnorm）
  env$.dens <- lapply(log_density, \(fn) {
    environment(fn) <- env
    fn
  })
  environment(env$icloglog) <- env
  code_text <- c("function(pars) {", "  .ll <- 0", paste0("  ", lines), "  -.ll", "}")
  f <- eval(parse(text = paste(code_text, collapse = "\n")), envir = env)
  parameters <- lapply(stats::setNames(par_vars, par_vars), \(v) {
    if (!is.null(start[[v]])) start[[v]] else numeric(prod(ir$vars[[v]]$dims))
  })
  list(f = f, parameters = parameters, code_text = code_text)
}
