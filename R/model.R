# 從 jaba.ir 的 IR 建立 jaba 的模型物件 ------------------------------------------

#' Compile a jaba.ir model for conditional updating
#'
#' Translates a [jaba.ir::jaba_model()] blueprint with the data, compiles the
#' IR and records, for every stochastic declaration, how its likelihood
#' depends on a linear predictor (its family). [cond_plan()] then reads this
#' object to decide how each block is updated.
#'
#' @param model A `jaba_dsl` object from [jaba.ir::jaba_model()].
#' @param data A named list of data and constants.
#' @param inits A named list of starting values (optional).
#' @param strict Passed to [jaba.ir::dsl_translate()].
#' @param cml Name of a person variable to condition out (conditional
#'   likelihood). The model must be of the Rasch family: the variable is read
#'   by one observed `partial_credit()` (no `disc`) or `bernoulli(logit = )`
#'   declaration, as `theta[person]` with slope 1. [cond_ecm()] then gives the
#'   conditional ML estimate (`prior = "ml"`) or the mode of the conditional
#'   likelihood times the prior (`"map"`), and [cond_gibbs()] samples the item
#'   parameters from that posterior (Bayesian CML). The person variable and
#'   its hyperparameters are not estimated. Fix one item parameter with
#'   `fix()`: the conditional likelihood only sets the differences.
#' @return An object of class `jaba_cond`.
#' @examples
#' # A Rasch model with an estimated SD of theta: 100 persons, 5 items
#' set.seed(1)
#' d <- list(person = rep(1:100, 5), item = rep(1:5, each = 100), N = 100, J = 5)
#' d$y <- rbinom(500, 1, plogis(rnorm(100)[d$person] - seq(-1, 1, length.out = 5)[d$item]))
#' m <- jaba.ir::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   sigma ~ half_normal(2)
#'   theta ~ normal(0, sigma, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(m, d)
#' cm
#' cond_plan(cm)                       # the update of each block
#' @export
cond_model <- function(model, data, inits = list(), strict = TRUE, cml = NULL) {
  keep_seed(cond_model_impl(model, data, inits, strict, cml))
}

cond_model_impl <- function(model, data, inits, strict, cml) {
  translated <- jaba.ir::dsl_translate(model, data, strict = strict)
  original_code <- translated$code
  translated$code <- inline_determ(translated$code)
  determ <- attr(translated$code, "determ")
  attr(translated$code, "determ") <- NULL
  ir_data <- utils::modifyList(data, c(translated$constants, translated$data))
  sw <- switch_links(translated$code, names(ir_data))
  translated$code <- sw$code
  ir <- jaba.ir::ir_compile(translated$code, ir_data, inits = inits)
  cm <- list(
    ir = ir,
    code = translated$code,
    latent = translated$latent,
    rules = translated$rules %||% list(),
    fun_env = cond_fun_env()
  )
  cm$input_env <- list2env(ir$inputs, parent = cm$fun_env)
  cm$decl_order <- decl_topo_order(ir)
  cm$families <- lapply(ir$decls, decl_family)
  cm$elem_of_row <- lapply(seq_along(ir$decls), \(k) decl_elems(ir, k))
  # 每個宣告的索引欄（eval_decl() 每次都要，先轉好，避免每次呼叫 as.data.frame()）
  cm$grid_cols <- lapply(ir$decls, \(d) as.list(as.data.frame(d$grid)))
  cm$row_elems <- lapply(seq_along(ir$decls), \(k) decl_row_elems(ir, k))
  cm$def_elems <- lapply(seq_along(ir$decls), \(k) decl_def_elems(ir, k))
  cm$est_vars <- estimated_vars(ir)
  if (length(translated$tie) > 0) {
    stop("jaba: tie() is not supported yet", call. = FALSE)
  }
  cm$fixed <- Filter(Negate(is.null), translated$fix[intersect(names(translated$fix), cm$est_vars)])
  ord_raw <- translated$ordered[intersect(names(translated$ordered), cm$est_vars)]
  cm$ordered <- ord_raw
  cm$graph_plan <- jaba.ir::ir_graph_plan(
    cm$ir,
    rules = cm$rules,
    fix = cm$fixed,
    ordered = ord_raw,
    prior = "map"
  )
  cm$values <- enforce_fixed(cm, initial_values(cm, ir$values, inits))
  for (v in names(cm$ordered)) cm$ordered[[v]] <- order_pairs(cm$values[[v]], cm$ordered[[v]])
  cm$values <- start_ordered(cm, cm$values, inits)
  cm$values <- enforce_fixed(cm, cm$values)
  # 整數的反應先轉成 double，C++ 核心就不必每次轉
  for (v in setdiff(vapply(ir$decls, `[[`, character(1), "target"), cm$est_vars)) {
    if (is.integer(cm$values[[v]])) storage.mode(cm$values[[v]]) <- "double"
  }
  cm$elem_same <- vapply(seq_along(ir$decls), \(k) {
    identical(as.integer(cm$elem_of_row[[k]]), seq_along(cm$values[[ir$decls[[k]]$target]]))
  }, logical(1))
  # 編譯過的式子（R/expr.R）
  cm$prog <- new.env(parent = emptyenv())
  # 和參數值無關、算一次就好的結果（R/collapse.R 的分類）
  cm$memo <- new.env(parent = emptyenv())
  cm$values <- enforce_fixed(cm, cm$values)
  cm$switches <- sw$switches
  cm$graph <- build_graph(cm, original_code, determ)
  check_switches(cm)
  check_observed(cm)
  cm$ir <- slim_ir(cm$ir, cm$est_vars)
  if (!is.null(cml)) cm$cml <- cml_setup(cm, cml)
  structure(cm, class = "jaba_cond")
}

# 建好模型之後只留規劃與估計要用的部分，大資料時省下大半的記憶體：
# - 列與列的邊、每個參考的逐列索引（refs）、定義表、觀測遮罩：只有建圖時要用
# - values、inputs：已經在 cm$values 與 cm$input_env 裡，整數反應轉成 double 之後會多存一份
# - reads：每個要估的變數一張表（列、元素，去掉重複），不必每列再存變數名稱
slim_ir <- function(ir, est_vars) {
  reads <- split(seq_along(ir$reads$row), factor(ir$reads$var, est_vars))
  ir$reads <- lapply(reads, \(i) {
    row <- ir$reads$row[i]
    elem <- ir$reads$elem[i]
    new <- !duplicated(row * (max(elem, 0) + 1) + elem)
    list2DF(list(row = row[new], elem = elem[new]))
  })
  ir$decls <- lapply(ir$decls, \(d) {
    d$refs <- NULL
    d
  })
  ir[c("edges", "def", "observed", "row_obs", "row_stoch", "order", "values", "inputs", "cache")] <- NULL
  ir
}

# 讀到變數 v 的列與元素（data.frame：row 是全域的列號，elem 是 v 的元素）
var_reads <- function(cm, v) cm$ir$reads[[v]]

# 觀測資料的定義域檢查：該錯就錯，不讓超出範圍的資料靜默變成 -Inf 或被當成別的值
# （例如 bernoulli 的 y = 2、poisson 的負數或小數、觀測值是 NA）
check_observed <- function(cm) {
  int_dists <- c("dbern", "dbin", "dpois", "dcat", "dcatlogit", ordinal_dists)
  for (k in seq_along(cm$ir$decls)) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch") next
    obs <- cm$ir$observed[[d$target]]
    if (is.null(obs)) next
    e <- cm$elem_of_row[[k]]
    rows <- which(as.logical(obs[e]))
    if (length(rows) == 0) next
    x <- decl_target(cm, k, cm$values)[rows]
    bad <- function(what, i) {
      stop(sprintf("jaba: observed %s has %s (first at element %d: %s)", d$target, what,
        e[rows][i[1]], format(x[i[1]])), call. = FALSE)
    }
    if (anyNA(x)) bad("missing values; drop those rows or leave them unobserved", which(is.na(x)))
    if (d$dist %in% int_dists && any(x != round(x))) bad("non-integer values", which(x != round(x)))
    lo <- switch(d$dist, dbern = 0, dbin = 0, dpois = 0, dexp = 0, dgamma = 0, dbeta = 0, NA)
    lo_open <- switch(d$dist, dlnorm = 0, dinvgamma = 0, NA)
    hi <- switch(d$dist, dbern = 1, dbeta = 1, NA)
    if (d$dist %in% c("dcat", "dcatlogit", ordinal_dists)) lo <- 1
    if (!is.na(lo) && any(x < lo)) bad(sprintf("values below %g", lo), which(x < lo))
    if (!is.na(lo_open) && any(x <= lo_open)) bad(sprintf("values not above %g", lo_open), which(x <= lo_open))
    if (!is.na(hi) && any(x > hi)) bad(sprintf("values above %g", hi), which(x > hi))
  }
  invisible(TRUE)
}

# 宣告 k 的每一列定義左邊變數的哪個元素
decl_elems <- function(ir, k) {
  d <- ir$decls[[k]]
  rows <- jaba.ir::ir_decl_rows(ir, k)
  match(rows, ir$def[[d$target]])
}

# 宣告 k 定義的所有元素（依列序）。一般宣告每列一個元素，等於 decl_elems()；
# 向量值的宣告（w[1:K] ~ ddirch(...)）一列定義好幾個元素
decl_def_elems <- function(ir, k) {
  d <- ir$decls[[k]]
  if (d$type == "stoch" && d$dist %in% vec_dists) return(unlist(decl_row_elems(ir, k)))
  match(jaba.ir::ir_decl_rows(ir, k), ir$def[[d$target]])
}

# 向量值宣告每一列定義的元素（一列一個向量）。其他宣告回傳 NULL
decl_row_elems <- function(ir, k) {
  d <- ir$decls[[k]]
  if (d$type != "stoch" || !d$dist %in% vec_dists) return(NULL)
  rows <- jaba.ir::ir_decl_rows(ir, k)
  def <- ir$def[[d$target]]
  lapply(rows, \(r) which(def == r))
}

# 要估計的變數：由隨機宣告定義、沒有觀測到的變數
estimated_vars <- function(ir) {
  stoch <- Filter(\(d) d$type == "stoch", ir$decls)
  targets <- unique(vapply(stoch, `[[`, character(1), "target"))
  observed <- vapply(targets, \(v) any(ir$observed[[v]]), logical(1))
  targets[!observed]
}

# 宣告層級的拓撲順序：一個宣告排在它讀到的變數的定義宣告之後
decl_topo_order <- function(ir) {
  n <- length(ir$decls)
  target <- vapply(ir$decls, `[[`, character(1), "target")
  reads_decl <- ir$row_decl[ir$reads$row]
  parents <- lapply(seq_len(n), \(k) {
    vars <- unique(ir$reads$var[reads_decl == k])
    setdiff(which(target %in% vars), k)
  })
  done <- logical(n)
  out <- integer()
  while (length(out) < n) {
    ready <- which(!done & vapply(parents, \(p) all(done[p]), logical(1)))
    if (length(ready) == 0) stop("jaba: the declarations have a cycle", call. = FALSE)
    out <- c(out, ready)
    done[ready] <- TRUE
  }
  out
}

# ---- 整欄求值 ----------------------------------------------------------------

# 宣告 k 的一個式子在所有列上的值（索引欄一次帶入，向量化）
eval_decl <- function(cm, k, expr, values) {
  out <- eval_decl_short(cm, k, expr, values)
  if (length(out) == 1) rep(out, cm$ir$decls[[k]]$n_rows) else out
}

# 同 eval_decl()，但各列相同時只給一個數（sqrt(s2)），接著的運算靠 R 的循環規則
eval_decl_short <- function(cm, k, expr, values) {
  d <- cm$ir$decls[[k]]
  out <- as.numeric(eval_rows(cm, k, expr, values, vector_eval(cm, k, expr)))
  if (length(out) == 1) return(out)
  if (length(out) != d$n_rows) {
    stop(sprintf("jaba: `%s` does not evaluate row by row in a vector", deparse1(expr)), call. = FALSE)
  }
  out
}

# 多維索引 x[i, j] 在向量化求值時要逐列配對：改寫成 x[cbind(i, j)]。
# 有切片（不含迴圈變數的範圍，例如 alpha[person[i], 1:3]）時改寫成 .jc_slice()，
# 每一列取整段，得到「列數 × 切片長度」的矩陣。sum()、prod() 這類化簡函數的引數含切片時，
# 改成逐列化簡（DINA 的 prod(alpha[person[i], ]^Q[item[i], ])）。
# 向量的切片 g[1:L] 和逐列的量相乘時，R 會沿著列循環，每列配到錯的元素。所以式子裡有迴圈變數時
# 改寫成 .jc_rows()：每一列都是整段 g[1:L]（row 是迴圈變數，用來取列數）
matrix_index <- function(e, idx = character(), row = intersect(idx, all.vars(e))) {
  if (!is.call(e)) return(e)
  # inprod(a, b)（X %*% b 也翻成它）是 sum(a * b)，要逐列加總
  if (identical(e[[1]], as.name("inprod")) && length(e) == 3) e <- call("sum", call("*", e[[2]], e[[3]]))
  if (length(row) > 0 && identical(e[[1]], as.name("[")) && length(e) == 3 && is_slice_arg(e[[3]], idx)) {
    return(call(".jc_rows", e, as.name(row[1])))
  }
  if (identical(e[[1]], as.name("[")) && length(e) > 3) {
    args <- as.list(e)[-(1:2)]
    if (!any(vapply(args, \(a) identical(a, quote(expr = )), logical(1)))) {
      args <- lapply(args, matrix_index, idx = idx, row = row)
      slice <- vapply(args, \(a) is_slice_arg(a, idx), logical(1))
      if (any(slice) && !all(slice)) return(as.call(c(as.name(".jc_slice"), e[[2]], list(slice), args)))
      if (!any(slice)) return(call("[", e[[2]], as.call(c(as.name("cbind"), args))))
    }
  }
  for (i in seq_along(e)[-1]) {
    if (!identical(e[[i]], quote(expr = ))) e[[i]] <- matrix_index(e[[i]], idx, row)
  }
  if (is.name(e[[1]]) && as.character(e[[1]]) %in% c("sum", "prod", "max", "min", "mean") && length(e) == 2 &&
    has_slice(e[[2]])) {
    return(call(".jc_rowreduce", e[[1]], e[[2]]))
  }
  e
}

is_slice_arg <- function(a, idx) {
  is.call(a) && identical(a[[1]], as.name(":")) && !any(all.vars(a) %in% idx)
}

has_slice <- function(e) {
  if (!is.call(e)) return(FALSE)
  if (identical(e[[1]], as.name(".jc_slice")) || identical(e[[1]], as.name(".jc_rows"))) return(TRUE)
  any(vapply(as.list(e)[-1], has_slice, logical(1)))
}

# 求值環境：jaba.ir 的函數，加上切片與逐列化簡
cond_fun_env <- function() {
  env <- new.env(parent = jaba.ir::ir_fun_env())
  env$.jc_rows <- function(x, row) matrix(x, length(row), length(x), byrow = TRUE)
  env$.jc_slice <- function(x, slice, ...) {
    a <- list(...)
    n <- max(lengths(a[!slice]))
    grid <- expand.grid(a[slice])
    L <- nrow(grid)
    cols <- vector("list", length(a))
    cols[!slice] <- lapply(a[!slice], \(v) rep(rep_len(v, n), times = L))
    cols[slice] <- lapply(seq_len(ncol(grid)), \(j) rep(grid[[j]], each = n))
    out <- x[do.call(cbind, cols)]
    dim(out) <- c(n, L)
    out
  }
  # 逐列化簡的結果是它讀到的變數的純函數：以這些變數的值為鍵快取（identical 比對，不會錯）。
  # DINA 的 mastery 只隨屬性剖面變，ECM 的節點與 affine_coef 的重複求值大多會命中
  cache <- new.env(parent = emptyenv())
  env$.jc_rowreduce <- function(f, x) {
    expr <- substitute(x)
    where <- parent.frame()
    vars <- all.vars(expr)
    key_vals <- mget(vars, envir = where, inherits = TRUE)
    site <- deparse1(expr)
    hits <- cache[[site]]
    for (h in hits) {
      if (identical(h$fun, f) && identical(h$key, key_vals)) return(h$value)
    }
    x <- eval(expr, where)
    out <- if (!is.matrix(x)) {
      f(x)
    } else if (identical(f, sum)) {
      rowSums(x)
    } else if (identical(f, prod)) {
      Reduce(`*`, lapply(seq_len(ncol(x)), \(j) x[, j]))
    } else {
      apply(x, 1, f)
    }
    cache[[site]] <- c(list(list(fun = f, key = key_vals, value = out)), utils::head(hits, 31))
    out
  }
  env
}

# 宣告 k 的分配引數，每個引數一個向量
decl_args <- function(cm, k, values) {
  args <- jaba.ir::ir_dist_args(cm$ir$decls[[k]])
  lapply(args, \(e) eval_decl(cm, k, e, values))
}

# 截斷界（沒有截斷時是 -Inf、Inf）
decl_bounds <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  rhs <- as.list(d$rhs)
  lower <- if (is.null(rhs$lower_)) -Inf else eval_decl(cm, k, rhs$lower_, values)
  upper <- if (is.null(rhs$upper_)) Inf else eval_decl(cm, k, rhs$upper_, values)
  list(lower = rep_len(lower, d$n_rows), upper = rep_len(upper, d$n_rows))
}

# 宣告 k 左邊變數在各列的值
decl_target <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  x <- values[[d$target]]
  # 多數宣告的第 i 列就是第 i 個元素，不必再取一次
  if (isTRUE(cm$elem_same[k])) return(if (is.null(attributes(x))) x else as.vector(x))
  x[cm$elem_of_row[[k]]]
}

# ---- 族：概似怎麼透過線性預測式依賴參數 ------------------------------------------

# logit：dbern／dbin 且 prob = ilogit(eta)，用 Pólya–Gamma 擴充
# probit：dbern 且 prob = phi(eta)，用 Albert–Chib 擴充
# gauss：dnorm(mean = eta, sd = s)，或 dlnorm（反應取 log）
# prob：dbern／dbin 沒有連結函數，prob 直接是機率
# general：其餘，只能用 MH
decl_family <- function(d) {
  if (d$type != "stoch") return(list(type = "det"))
  args <- jaba.ir::ir_dist_args(d)
  link_of <- function(e) {
    if (!is.call(e)) return(NULL)
    fn <- as.character(e[[1]])
    if (fn %in% c("ilogit", "expit")) return(list(link = "logit", eta = e[[2]]))
    if (fn %in% c("phi", "iprobit")) return(list(link = "probit", eta = e[[2]]))
    NULL
  }
  if (d$dist %in% c("dbern", "dbin") && !d$truncated) {
    link <- link_of(args$prob)
    size <- if (d$dist == "dbin") args$size else 1
    # 沒有連結函數：prob 直接是機率（Beta 共軛的候選）
    if (is.null(link)) return(list(type = "prob", prob = args$prob, size = size))
    if (link$link == "probit" && d$dist == "dbin") return(list(type = "general"))
    return(list(type = link$link, eta = link$eta, size = size))
  }
  if (d$dist == "dnorm" && !d$truncated) {
    return(list(type = "gauss", eta = args$mean, scale = args$sd, log_response = FALSE))
  }
  if (d$dist == "dlnorm" && !d$truncated) {
    return(list(type = "gauss", eta = args$meanlog, scale = args$sdlog, log_response = TRUE))
  }
  # 非對稱 Laplace：Gibbs 用常態的混合（Kozumi & Kobayashi, 2011），所以平均是仿射時區塊可以共軛
  if (d$dist == "dald" && !d$truncated) {
    return(list(type = "ald", eta = args$mu, scale = args$sigma, tau = args$tau))
  }
  list(type = "general")
}

# ---- 對數密度與抽樣（向量化）----------------------------------------------------

dist_table <- list(
  dnorm = list(
    logd = \(x, a) stats::dnorm(x, a$mean, a$sd, log = TRUE),
    cdf = \(x, a) stats::pnorm(x, a$mean, a$sd),
    cdf_log = \(x, a, lower) stats::pnorm(x, a$mean, a$sd, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rnorm(n, a$mean, a$sd),
    support = c(-Inf, Inf),
    center = \(a) a$mean
  ),
  dlnorm = list(
    logd = \(x, a) stats::dlnorm(x, a$meanlog, a$sdlog, log = TRUE),
    cdf = \(x, a) stats::plnorm(x, a$meanlog, a$sdlog),
    cdf_log = \(x, a, lower) stats::plnorm(x, a$meanlog, a$sdlog, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rlnorm(n, a$meanlog, a$sdlog),
    support = c(0, Inf),
    center = \(a) exp(a$meanlog)
  ),
  dgamma = list(
    logd = \(x, a) stats::dgamma(x, shape = a$shape, scale = a$scale, log = TRUE),
    cdf = \(x, a) stats::pgamma(x, shape = a$shape, scale = a$scale),
    cdf_log = \(x, a, lower) stats::pgamma(x, shape = a$shape, scale = a$scale, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rgamma(n, shape = a$shape, scale = a$scale),
    support = c(0, Inf),
    center = \(a) a$shape * a$scale
  ),
  # 逆 Gamma：IR 的 dinvgamma(shape, rate)，密度裡的尺度是 1 / rate（同 jaba 的 vec_dist），
  # 也就是 1 / x ~ Gamma(shape, rate = 1 / rate)。中心用眾數，shape <= 1 時平均不存在
  dinvgamma = list(
    logd = \(x, a) {
      xp <- ifelse(x > 0, x, 1)
      ifelse(x > 0, stats::dgamma(1 / xp, shape = a$shape, rate = 1 / a$rate, log = TRUE) - 2 * log(xp), -Inf)
    },
    cdf = \(x, a) {
      xp <- ifelse(x > 0, x, 1)
      ifelse(x > 0, stats::pgamma(1 / xp, shape = a$shape, rate = 1 / a$rate, lower.tail = FALSE), 0)
    },
    cdf_log = \(x, a, lower) {
      xp <- ifelse(x > 0, x, 1)
      ifelse(x > 0, stats::pgamma(1 / xp, shape = a$shape, rate = 1 / a$rate, lower.tail = !lower, log.p = TRUE),
        if (lower) -Inf else 0)
    },
    rand = \(n, a) 1 / stats::rgamma(n, shape = a$shape, rate = 1 / a$rate),
    support = c(0, Inf),
    center = \(a) (1 / a$rate) / (a$shape + 1)
  ),
  # 非對稱 Laplace（IR 的 dald(mu, sigma, tau)，同 jaba.ir 的 Stan 程式）：
  # log tau (1 - tau) / sigma - rho_tau(u)，u = (x - mu) / sigma，rho_tau(u) = (|u| + (2 tau - 1) u) / 2。
  # tau = 0.5 是 Laplace(mu, 2 sigma)，double_exponential() 就是這個
  dald = list(
    logd = \(x, a) {
      u <- (x - a$mu) / a$sigma
      log(a$tau) + log1p(-a$tau) - log(a$sigma) - 0.5 * (abs(u) + (2 * a$tau - 1) * u)
    },
    cdf = \(x, a) {
      u <- (x - a$mu) / a$sigma
      ifelse(u <= 0, a$tau * exp((1 - a$tau) * u), 1 - (1 - a$tau) * exp(-a$tau * u))
    },
    rand = \(n, a) {
      p <- stats::runif(n)
      u <- ifelse(p <= a$tau, log(p / a$tau) / (1 - a$tau), -log((1 - p) / (1 - a$tau)) / a$tau)
      a$mu + a$sigma * u
    },
    support = c(-Inf, Inf),
    center = \(a) a$mu
  ),
  dexp = list(
    logd = \(x, a) stats::dexp(x, a$rate, log = TRUE),
    cdf = \(x, a) stats::pexp(x, a$rate),
    cdf_log = \(x, a, lower) stats::pexp(x, a$rate, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rexp(n, a$rate),
    support = c(0, Inf),
    center = \(a) 1 / a$rate
  ),
  dbeta = list(
    logd = \(x, a) stats::dbeta(x, a$shape1, a$shape2, log = TRUE),
    cdf = \(x, a) stats::pbeta(x, a$shape1, a$shape2),
    cdf_log = \(x, a, lower) stats::pbeta(x, a$shape1, a$shape2, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rbeta(n, a$shape1, a$shape2),
    support = c(0, 1),
    center = \(a) a$shape1 / (a$shape1 + a$shape2)
  ),
  dunif = list(
    logd = \(x, a) stats::dunif(x, a$min, a$max, log = TRUE),
    cdf = \(x, a) stats::punif(x, a$min, a$max),
    rand = \(n, a) stats::runif(n, a$min, a$max),
    support = c(NA, NA),
    center = \(a) (a$min + a$max) / 2
  ),
  dt = list(
    logd = \(x, a) stats::dt((x - a$mu) / a$sigma, a$df, log = TRUE) - log(a$sigma),
    cdf = \(x, a) stats::pt((x - a$mu) / a$sigma, a$df),
    cdf_log = \(x, a, lower) stats::pt((x - a$mu) / a$sigma, a$df, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) a$mu + a$sigma * stats::rt(n, a$df),
    support = c(-Inf, Inf),
    center = \(a) a$mu
  ),
  dlogis = list(
    logd = \(x, a) stats::dlogis(x, a$location, a$scale, log = TRUE),
    cdf = \(x, a) stats::plogis(x, a$location, a$scale),
    cdf_log = \(x, a, lower) stats::plogis(x, a$location, a$scale, lower.tail = lower, log.p = TRUE),
    rand = \(n, a) stats::rlogis(n, a$location, a$scale),
    support = c(-Inf, Inf),
    center = \(a) a$location
  ),
  dbern = list(
    logd = \(x, a) stats::dbinom(x, 1, clamp_prob(a$prob), log = TRUE),
    rand = \(n, a) stats::rbinom(n, 1, a$prob),
    support = c(0, 1)
  ),
  dbin = list(
    logd = \(x, a) stats::dbinom(x, a$size, clamp_prob(a$prob), log = TRUE),
    rand = \(n, a) stats::rbinom(n, a$size, a$prob),
    support = c(0, Inf)
  ),
  dpois = list(
    logd = \(x, a) stats::dpois(x, a$lambda, log = TRUE),
    rand = \(n, a) stats::rpois(n, a$lambda),
    support = c(0, Inf)
  ),
  dflat = list(
    logd = \(x, a) rep(0, length(x)),
    support = c(-Inf, Inf),
    center = \(a) 0
  ),
  dhalfflat = list(
    logd = \(x, a) ifelse(x > 0, 0, -Inf),
    support = c(0, Inf),
    center = \(a) 1
  )
)

# 寫成一般式子的機率（不是 logit = 或 probit =）在數值上會正好到 0 或 1，例如 1 - exp(-exp(eta))。
# 那時對數概似是 -Inf，數值微分得到 NaN，ECM 的牛頓步與 MH 的提議就停在原地。
# 把 [0, 1] 內的機率收進 [eps, 1 - eps]（eps 是 2.2e-16，同 GDINA、mirt 的做法）；超出 [0, 1] 的照舊是錯誤
clamp_prob <- function(p) {
  eps <- .Machine$double.eps
  # 幾乎每次都不必收：先用最小與最大值判斷（有 NA 時走下面）
  if (length(p) > 0L && !anyNA(p) && min(p) >= eps && max(p) <= 1 - eps) return(p)
  low <- !is.na(p) & p >= 0 & p < eps
  high <- !is.na(p) & p <= 1 & p > 1 - eps
  if (any(low)) p[low] <- eps
  if (any(high)) p[high] <- 1 - eps
  p
}

dist_entry <- function(dist) {
  entry <- dist_table[[dist]] %||% custom_dists[[dist]]
  if (is.null(entry)) stop(sprintf("jaba: distribution %s is not supported yet", dist), call. = FALSE)
  entry
}

# 宣告 k 每一列的對數密度。logit／probit 族從 eta 直接算，數值上比 prob 穩定。
# 截斷宣告扣掉截斷區間的機率（參數可能是估計的量，所以這一項不能省）
decl_loglik <- function(cm, k, values) {
  vec <- vec_decl_loglik(cm, k, values)
  if (!is.null(vec)) return(vec)
  d <- cm$ir$decls[[k]]
  fam <- cm$families[[k]]
  x <- decl_target(cm, k, values)
  if (fam$type == "logit") {
    eta <- eval_decl(cm, k, fam$eta, values)
    size <- eval_decl(cm, k, fam$size, values)
    softplus <- pmax(eta, 0) + log1p(exp(-abs(eta)))
    return(lchoose(size, x) + x * eta - size * softplus)
  }
  if (fam$type == "probit") {
    eta <- eval_decl(cm, k, fam$eta, values)
    return(stats::pnorm(ifelse(x > 0.5, eta, -eta), log.p = TRUE))
  }
  args <- decl_args(cm, k, values)
  entry <- dist_entry(d$dist)
  out <- entry$logd(x, args)
  if (d$truncated) {
    b <- decl_bounds(cm, k, values)
    inside <- x >= b$lower & x <= b$upper
    out <- ifelse(inside, out - log_trunc_mass(entry, b, args), -Inf)
  }
  out
}

# 宣告 k 的各列從分配抽樣（截斷時用反函數或拒絕法）
decl_simulate <- function(cm, k, values) {
  vec <- vec_decl_simulate(cm, k, values)
  if (!is.null(vec)) return(vec)
  d <- cm$ir$decls[[k]]
  args <- decl_args(cm, k, values)
  n <- d$n_rows
  if (!d$truncated) return(dist_entry(d$dist)$rand(n, args))
  b <- decl_bounds(cm, k, values)
  if (d$dist == "dnorm") {
    return(.draw_tgauss(1 / args$sd^2, args$mean / args$sd^2, b$lower, b$upper))
  }
  out <- rep(NA_real_, n)
  for (tries in 1:10000) {
    todo <- which(is.na(out))
    if (length(todo) == 0) break
    sub_args <- lapply(args, \(a) a[todo])
    x <- dist_entry(d$dist)$rand(length(todo), sub_args)
    ok <- x >= b$lower[todo] & x <= b$upper[todo]
    out[todo[ok]] <- x[ok]
  }
  out
}

# 寫回變數：宣告 k 各列的值放進左邊變數
put_decl <- function(cm, k, values, x) {
  target <- cm$ir$decls[[k]]$target
  values[[target]][cm$def_elems[[k]]] <- x
  values
}

# 起始值：依宣告順序，用先驗的中心（截斷時推進截斷區間內），沒有中心時從先驗抽一次
initial_values <- function(cm, values, inits) {
  for (k in cm$decl_order) {
    d <- cm$ir$decls[[k]]
    if (d$type != "stoch" || !d$target %in% cm$est_vars) next
    if (!is.null(inits[[d$target]])) next
    # Dirichlet 從先驗平均開始，類別變數從先驗抽一次
    if (d$dist == "ddirch") {
      a <- ddirch_alpha(cm, k, values)
      values <- put_decl(cm, k, values, a / sum(a))
      next
    }
    if (d$dist %in% c("dmnorm", mat_dists)) {
      values <- put_decl(cm, k, values, mvn_initial(cm, k, values))
      next
    }
    if (is_cat_dist(d$dist)) {
      values <- put_decl(cm, k, values, decl_simulate(cm, k, values))
      next
    }
    args <- decl_args(cm, k, values)
    entry <- dist_entry(d$dist)
    x <- if (is.null(entry$center)) decl_simulate(cm, k, values) else rep_len(entry$center(args), d$n_rows)
    if (d$truncated) {
      b <- decl_bounds(cm, k, values)
      width <- pmin(b$upper - b$lower, 2)
      x <- ifelse(x <= b$lower, b$lower + width / 2, x)
      x <- ifelse(x >= b$upper, b$upper - width / 2, x)
    }
    values <- put_decl(cm, k, values, x)
  }
  values
}


# ---- 確定性宣告代入 ------------------------------------------------------------------

# 把 `for (i ...) for (j ...) x[i, j] <- rhs` 這類確定性宣告從程式碼拿掉，代入後面讀它的式子：
# x[e1, e2] 換成 rhs（i、j 換成 e1、e2）。之後規劃器只看到隨機宣告，例如 DINA 的
# mastery <- prod(alpha[person, ]^Q[item, ]) 代入 y 之後，y 的一列直接讀同一個人的好幾個屬性
inline_determ <- function(code) {
  stmts <- as.list(code)[-1]
  defs <- list()
  replace_vars <- function(e, env) {
    if (is.name(e)) {
      nm <- as.character(e)
      return(if (nm %in% names(env)) env[[nm]] else e)
    }
    if (!is.call(e)) return(e)
    for (i in seq_along(e)[-1]) {
      if (!identical(e[[i]], quote(expr = ))) e[[i]] <- replace_vars(e[[i]], env)
    }
    e
  }
  subst_expr <- function(e) {
    if (is.name(e)) {
      nm <- as.character(e)
      if (!is.null(defs[[nm]]) && length(defs[[nm]]$idx) == 0) return(defs[[nm]]$rhs)
      return(e)
    }
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && !is.null(defs[[as.character(e[[2]])]])) {
      d <- defs[[as.character(e[[2]])]]
      args <- lapply(as.list(e)[-(1:2)], subst_expr)
      if (any(vapply(args, \(a) identical(a, quote(expr = )), logical(1)))) {
        stop(sprintf("jaba: empty slice on deterministic declaration `%s` is not supported", as.character(e[[2]])),
          call. = FALSE)
      }
      if (length(args) != length(d$idx)) {
        stop(sprintf("jaba: `%s` is a deterministic declaration read with a different number of indices",
          as.character(e[[2]])), call. = FALSE)
      }
      env <- stats::setNames(args, d$idx)
      return(replace_vars(d$rhs, env))
    }
    for (i in seq_along(e)[-1]) {
      if (!identical(e[[i]], quote(expr = ))) e[[i]] <- subst_expr(e[[i]])
    }
    e
  }
  out <- list()
  for (st in stmts) {
    body <- st
    loops <- character()
    repeat {
      while (is.call(body) && identical(body[[1]], as.name("{")) && length(body) == 2) body <- body[[2]]
      if (is.call(body) && identical(body[[1]], as.name("for"))) {
        loops <- c(loops, as.character(body[[2]]))
        body <- body[[4]]
      } else {
        break
      }
    }
    if (is.call(body) && identical(body[[1]], as.name("<-"))) {
      lhs <- body[[2]]
      if (is.name(lhs)) {
        defs[[as.character(lhs)]] <- list(idx = character(), rhs = subst_expr(body[[3]]), orig = body[[3]])
        next
      }
      idx <- as.list(lhs)[-(1:2)]
      if (identical(lhs[[1]], as.name("[")) && all(vapply(idx, is.name, logical(1))) &&
        setequal(vapply(idx, as.character, ""), loops) && length(idx) == length(loops)) {
        defs[[as.character(lhs[[2]])]] <- list(idx = vapply(idx, as.character, ""), rhs = subst_expr(body[[3]]),
          orig = body[[3]])
        next
      }
      stop(sprintf("jaba: deterministic declaration of `%s` must index its loop variables directly",
        deparse1(lhs)), call. = FALSE)
    }
    out[[length(out) + 1]] <- subst_expr(st)
  }
  code <- as.call(c(as.name("{"), out))
  attr(code, "determ") <- lapply(names(defs), \(nm) list(name = nm, idx = defs[[nm]]$idx, rhs = defs[[nm]]$orig))
  code
}


# ---- 依類別切換的連結函數 -------------------------------------------------------------

# 伯努利或二項的 prob = m * ilogit(a) + (1 - m) * ilogit(b)，m 只由離散變數與資料構成時
# 改寫成 ilogit(m * a + (1 - m) * b)。m 是 0 或 1 時兩者完全相等（DINA、DINO、混合 Rasch），
# 改寫後 a、b 在給定類別下是 logit 仿射，常態區塊可以用 Pólya–Gamma 共軛。
# m 是不是真的只取 0 或 1，check_switches() 在編譯後用數值檢查
switch_links <- function(code, data_names) {
  stmts <- as.list(code)[-1]
  discrete <- character()
  for (st in stmts) {
    body <- st
    while (is.call(body) && identical(body[[1]], as.name("for"))) body <- body[[4]]
    if (is.call(body) && identical(body[[1]], as.name("~")) && is.call(body[[3]]) &&
      as.character(body[[3]][[1]]) %in% c("dbern", "dcat", "dcatlogit")) {
      lhs <- body[[2]]
      discrete <- c(discrete, as.character(if (is.name(lhs)) lhs else lhs[[2]]))
    }
  }
  strip <- function(e) {
    while (is.call(e) && identical(e[[1]], as.name("("))) e <- e[[2]]
    e
  }
  link_name <- function(e) {
    e <- strip(e)
    if (is.call(e) && as.character(e[[1]]) %in% c("ilogit", "expit", "phi", "iprobit")) as.character(e[[1]]) else NULL
  }
  # 一項 w * L(x)：回傳 list(w, link, x)
  term <- function(e) {
    e <- strip(e)
    if (!is.call(e) || !identical(e[[1]], as.name("*"))) return(NULL)
    for (o in list(c(2, 3), c(3, 2))) {
      ln <- link_name(e[[o[2]]])
      if (!is.null(ln)) return(list(w = strip(e[[o[1]]]), link = ln, x = strip(e[[o[2]]])[[2]]))
    }
    NULL
  }
  one_minus <- function(e, w) {
    e <- strip(e)
    is.call(e) && identical(e[[1]], as.name("-")) && length(e) == 3 && identical(e[[2]], 1) &&
      identical(strip(e[[3]]), w)
  }
  switches <- list()
  rewrite <- function(st, loops = character()) {
    if (!is.call(st)) return(st)
    if (identical(st[[1]], as.name("for"))) {
      st[[4]] <- rewrite(st[[4]], c(loops, as.character(st[[2]])))
      return(st)
    }
    if (!identical(st[[1]], as.name("~")) || !is.call(st[[3]]) ||
      !as.character(st[[3]][[1]]) %in% c("dbern", "dbin")) {
      return(st)
    }
    dist <- st[[3]]
    pr <- strip(dist$prob)
    if (is.null(pr) || !is.call(pr) || !identical(pr[[1]], as.name("+")) || length(pr) != 3) return(st)
    t1 <- term(pr[[2]])
    t2 <- term(pr[[3]])
    if (is.null(t1) || is.null(t2) || t1$link != t2$link) return(st)
    if (one_minus(t2$w, t1$w)) {
      w <- t1$w; a <- t1$x; b <- t2$x
    } else if (one_minus(t1$w, t2$w)) {
      w <- t2$w; a <- t2$x; b <- t1$x
    } else {
      return(st)
    }
    if (length(setdiff(all.vars(w), c(data_names, discrete, loops))) > 0) return(st)
    # 切換權重至少要讀到一個離散變數或 0/1 資料變數（常數權重 0.3 * ilogit(a) + (1 - 0.3) * ilogit(b) 不改寫）
    if (length(intersect(all.vars(w), c(data_names, discrete))) == 0) return(st)
    dist$prob <- call(t1$link, call("+", call("*", w, a), call("*", call("-", 1, w), b)))
    st[[3]] <- dist
    lhs <- st[[2]]
    switches[[length(switches) + 1]] <<- list(target = as.character(if (is.name(lhs)) lhs else lhs[[2]]), w = w)
    st
  }
  out <- lapply(stmts, rewrite)
  list(code = as.call(c(as.name("{"), out)), switches = switches)
}

# 切換權重 m 在起始值與幾組隨機的離散值下都要是 0 或 1，否則改寫不成立
check_switches <- function(cm) {
  if (length(cm$switches) == 0) return(invisible())
  disc <- Filter(\(k) cm$ir$decls[[k]]$type == "stoch" && cm$ir$decls[[k]]$dist %in% c("dbern", "dcat", "dcatlogit"),
    seq_along(cm$ir$decls))
  states <- list(cm$values)
  for (r in 1:3) {
    v <- cm$values
    for (k in disc) {
      d <- cm$ir$decls[[k]]
      x <- v[[d$target]]
      n_lv <- if (d$dist == "dbern") 2L else ncol(cat_prob_matrix(cm, k, cm$values))
      x[] <- if (d$dist == "dbern") stats::rbinom(length(x), 1, 0.5) else sample.int(max(2L, n_lv), length(x), TRUE)
      v[[d$target]] <- x
    }
    states[[length(states) + 1]] <- v
  }
  for (sw in cm$switches) {
    k <- which(vapply(cm$ir$decls, \(d) d$target == sw$target && d$type == "stoch", logical(1)))
    for (v in states) {
      m <- eval_decl(cm, k, sw$w, v)
      if (any(abs(m) > 1e-12 & abs(m - 1) > 1e-12)) {
        stop(sprintf("jaba: the mixing weight `%s` in `%s` is not always 0 or 1", deparse1(sw$w), sw$target),
          call. = FALSE)
      }
    }
  }
  invisible()
}


# 求值環境：參數值放在子環境，資料放在建模時建好的父環境（不必每次複製資料）
eval_env <- function(cm, values) {
  list2env(values, parent = cm$input_env)
}


# ---- 宣告層級的圖 ------------------------------------------------------------------

# 節點是宣告（隨機宣告和代入前的確定性宣告），邊是「讀到」：父變數 -> 宣告 -> 它定義的變數。
# 規劃器、Gibbs 與 ECM 都沿著這張圖找一個變數的子宣告（馬可夫毯）；
# 確定性節點代入後仍記在圖上，cond_graph() 印出時能指回使用者原本寫的中間變數
build_graph <- function(cm, original_code, determ) {
  ir <- cm$ir
  vars_known <- unique(c(vapply(ir$decls, `[[`, "", "target"), vapply(determ, `[[`, "", "name")))
  stmt_reads <- function(st) {
    while (is.call(st) && identical(st[[1]], as.name("for"))) st <- st[[4]]
    list(target = as.character(if (is.name(st[[2]])) st[[2]] else st[[2]][[2]]),
      reads = intersect(all.vars(st[[3]]), vars_known), op = as.character(st[[1]]))
  }
  stmts <- lapply(as.list(original_code)[-1], stmt_reads)
  nodes <- do.call(rbind, lapply(stmts, \(x) data.frame(target = x$target,
    type = if (x$op == "~") "stoch" else "determ", parents = paste(x$reads, collapse = ", "),
    stringsAsFactors = FALSE)))
  nodes$children <- vapply(nodes$target, \(v) paste(nodes$target[vapply(stmts, \(x) v %in% x$reads, logical(1))],
    collapse = ", "), "")
  nodes$estimated <- nodes$target %in% cm$est_vars
  structure(list(nodes = nodes, determ = determ), class = "jaba_cond_graph")
}

#' The declaration graph of a model
#'
#' One node per declaration of the model as written (stochastic and
#' deterministic), with the variables it reads (parents) and the declarations
#' that read the variable it defines (children). Deterministic declarations are
#' substituted into their readers before planning; the graph keeps them so the
#' model can be read as it was written.
#'
#' @param cm A `jaba_cond` object from [cond_model()].
#' @return An object of class `jaba_cond_graph`.
#' @export
cond_graph <- function(cm) cm$graph

#' @export
print.jaba_cond <- function(x, ...) {
  n <- lengths(x$values[x$est_vars])
  cat(sprintf("jaba model: %d unknown variables (%d elements)\n", length(n), sum(n)))
  if (length(n) > 0) cat(paste0("  ", names(n), ": ", n, collapse = "\n"), "\n", sep = "")
  if (!is.null(x$cml)) cat(sprintf("  conditioned out: %s\n", paste(x$cml$excluded, collapse = ", ")))
  print(x$graph)
  cat("Not fitted yet: pass it to cond_ecm() or cond_gibbs(); cond_plan() shows the update of each block.\n")
  invisible(x)
}

#' @export
print.jaba_cond_graph <- function(x, ...) {
  cat("jaba graph: one node per declaration\n")
  n <- x$nodes
  n$type <- ifelse(n$type == "determ", "determ (inlined)", ifelse(n$estimated, "stoch", "stoch (data)"))
  print(n[, c("target", "type", "parents", "children")], row.names = FALSE, right = FALSE)
  invisible(x)
}


# ---- fix() 與 ordered() ----------------------------------------------------------------

# fix()：jaba.ir 把固定的元素放在 translated$fix（NA 是自由的）。固定元素一直保持原值，
# MH 不提議、CM 步不動，精確抽樣之後放回去（只允許元素彼此條件獨立的區塊）
enforce_fixed <- function(cm, values) {
  for (v in names(cm$fixed)) {
    fx <- cm$fixed[[v]]
    hit <- !is.na(fx)
    values[[v]][hit] <- fx[hit]
  }
  values
}

free_mask <- function(cm, v, n) {
  fx <- cm$fixed[[v]]
  if (is.null(fx)) return(rep(TRUE, n))
  is.na(as.vector(fx))
}

# ordered()：沿 axis 嚴格遞增。支援 1D 向量、有界（正值）先驗與 fix() 錨點
start_ordered <- function(cm, values, inits) {
  for (v in names(cm$ordered)) {
    if (!is.null(inits[[v]])) next
    x <- values[[v]]
    ord <- cm$ordered[[v]]
    k <- defining_decl(cm, v)
    s <- block_support(cm, k)
    fx <- cm$fixed[[v]]
    slices <- split(seq_along(x), ord$slice)
    for (idx in slices) {
      sv <- x[idx]
      in_sup <- all(sv > s[1] & sv < s[2])
      if (in_sup && (length(sv) <= 1 || all(diff(sv) > 0))) next
      L <- length(sv)
      fslice <- if (is.null(fx)) rep(NA_real_, L) else as.vector(fx)[idx]
      base_grid <- if (is.finite(s[1]) && is.finite(s[2])) {
        s[1] + (s[2] - s[1]) * seq_len(L) / (L + 1)
      } else if (is.finite(s[1])) {
        s[1] + seq(0.5, by = 0.5, length.out = L)
      } else if (is.finite(s[2])) {
        s[2] - rev(seq(0.5, by = 0.5, length.out = L))
      } else {
        seq(-1, 1, length.out = L)
      }
      anch <- which(!is.na(fslice))
      if (length(anch) == 1) {
        pos <- anch[1]
        step <- 0.5
        cand <- fslice[pos] + (seq_len(L) - pos) * step
        if (all(cand > s[1] & cand < s[2])) base_grid <- cand
      } else if (length(anch) > 1) {
        base_grid[anch] <- fslice[anch]
        if (anch[1] > 1) base_grid[seq_len(anch[1] - 1)] <- fslice[anch[1]] - rev(seq_len(anch[1] - 1)) * 0.5
        if (anch[length(anch)] < L) {
          tail_n <- L - anch[length(anch)]
          base_grid[(anch[length(anch)] + 1):L] <- fslice[anch[length(anch)]] + seq_len(tail_n) * 0.5
        }
        for (m in seq_len(length(anch) - 1)) {
          i1 <- anch[m]; i2 <- anch[m + 1]
          if (i2 > i1 + 1) base_grid[(i1 + 1):(i2 - 1)] <- seq(fslice[i1], fslice[i2], length.out = i2 - i1 + 1)[-c(1, i2 - i1 + 1)]
        }
      }
      x[idx] <- base_grid
    }
    values[[v]] <- x
  }
  values
}

# 每個單位是否違反 ordered()：違反的單位目標為 -Inf
order_penalty <- function(cm, b, x) {
  ord <- cm$ordered[[b$var]]
  out <- numeric(b$n_unit %||% b$n_elem)
  if (is.null(ord)) return(out)
  bad <- !(x[ord$hi] > x[ord$lo])
  bad[is.na(bad)] <- TRUE
  if (any(bad)) {
    e <- which(ord$slice %in% ord$slice[ord$lo[bad]])
    out[if (is.null(b$unit)) e else unique(b$unit[e])] <- -Inf
  }
  out
}

# ordered() 沿 axis 相鄰的元素對（lo < hi）與每個元素屬於哪一段，只算一次
order_pairs <- function(x, ord) {
  dims <- dim(x) %||% length(x)
  axis <- ord$axis %||% length(dims)
  at <- arrayInd(seq_along(x), dims)
  key <- if (length(dims) == 1) rep("", length(x)) else apply(at[, -axis, drop = FALSE], 1, paste, collapse = ",")
  slice <- match(key, unique(key))
  step <- prod(dims[seq_len(axis - 1)])
  lo <- which(at[, axis] < dims[axis])
  utils::modifyList(as.list(ord), list(lo = lo, hi = lo + step, slice = slice))
}

# log(F(upper) - F(lower))，在兩尾都不會下溢：區間在中位數以上時改用上尾 1 - F 相減
# （cdf 支援 lower.tail／log.p 時用，否則退回直接相減）
log_trunc_mass <- function(entry, b, args) {
  if (is.null(entry$cdf) && is.null(entry$cdf_log)) {
    stop("jaba: truncation (lower / upper) is not supported for custom distributions without a CDF", call. = FALSE)
  }
  direct <- function() log(entry$cdf(b$upper, args) - entry$cdf(b$lower, args))
  if (is.null(entry$cdf_log)) return(direct())
  lu <- entry$cdf_log(b$upper, args, TRUE)
  ll <- entry$cdf_log(b$lower, args, TRUE)
  uu <- entry$cdf_log(b$lower, args, FALSE)
  ul <- entry$cdf_log(b$upper, args, FALSE)
  # 下尾：log(F(u) - F(l)) = lu + log1mexp(lu - ll)；上尾：log(S(l) - S(u)) = uu + log1mexp(uu - ul)
  log1mexp <- function(a) ifelse(a > -0.693, log(-expm1(a)), log1p(-exp(a)))
  low <- lu + log1mexp(ll - lu)
  up <- uu + log1mexp(ul - uu)
  ifelse(lu < uu, low, up)
}


# ---- 使用者登記的分配 ------------------------------------------------------------

custom_dists <- new.env(parent = emptyenv())

#' Register a distribution for the model language
#'
#' After `cond_distribution("gumbel", c("mu", "beta"), logd = ...)` a model can
#' say `y ~ gumbel(mu, beta, observed = TRUE)` or `b ~ gumbel(0, 1, dim = J)`.
#' The distribution is for one number per row with scalar arguments. Nothing is
#' known about its form, so a variable with this prior, and every parameter
#' inside its arguments, is updated by Metropolis-Hastings in Gibbs and by a
#' numerical Newton step in ECM.
#'
#' The registration lasts for the R session. It sets the option
#' `jaba.ir.custom_dists`, which is how `jaba.ir::jaba_model()` learns the name.
#'
#' @param name The name used in the model (letters, digits and `_`).
#' @param args Names of the arguments, in order.
#' @param logd `function(x, ...)` with the arguments in `args`: the log density,
#'   vectorized over `x` and the arguments. Normalizing terms that involve the
#'   arguments must be included.
#' @param rand `function(n, ...)`: `n` draws. Needed for [cond_simulate()] and
#'   [cond_geweke()], and for starting values when `center` is not given.
#' @param support `c(lower, upper)` of `x`.
#' @param center `function(...)`: a typical value, used as the starting value.
#' @return The name, invisibly.
#' @examples
#' cond_distribution("gumbel", c("mu", "beta"),
#'   logd = function(x, mu, beta) {
#'     z <- (x - mu) / beta
#'     -z - exp(-z) - log(beta)
#'   },
#'   rand = function(n, mu, beta) mu - beta * log(-log(stats::runif(n))),
#'   center = function(mu, beta) mu)
#' @export
cond_distribution <- function(name, args, logd, rand = NULL, support = c(-Inf, Inf), center = NULL) {
  if (!is.character(name) || length(name) != 1 || !grepl("^[A-Za-z][A-Za-z0-9_]*$", name)) {
    stop("jaba: `name` must be one name made of letters, digits and _", call. = FALSE)
  }
  args <- as.character(args)
  if (!is.function(logd) || !all(args %in% names(formals(logd)))) {
    stop(sprintf("jaba: `logd` must be function(x, %s)", paste(args, collapse = ", ")), call. = FALSE)
  }
  if (!is.numeric(support) || length(support) != 2 || !(support[1] < support[2])) {
    stop("jaba: `support` must be c(lower, upper)", call. = FALSE)
  }
  pick <- function(a) {
    miss <- setdiff(args, names(a))
    if (length(miss) > 0) stop(sprintf("jaba: %s() needs the argument %s", name, miss[1]), call. = FALSE)
    a[args]
  }
  call_with_args <- function(fn, first, a) {
    pa <- pick(a)
    if (!all(args %in% names(formals(fn)))) pa <- unname(pa)
    do.call(fn, c(first, pa))
  }
  entry <- list(
    logd = function(x, a) {
      out <- call_with_args(logd, list(x), a)
      if (length(out) != length(x)) {
        stop(sprintf("jaba: the log density of %s() returned %d values for %d rows", name, length(out), length(x)), call. = FALSE)
      }
      out
    },
    rand = function(n, a) {
      if (is.null(rand)) stop(sprintf("jaba: %s() was registered without `rand`, so it cannot be simulated", name), call. = FALSE)
      call_with_args(rand, list(n), a)
    },
    support = support,
    center = if (!is.null(center)) function(a) call_with_args(center, list(), a) else if (is.null(rand)) function(a) {
      if (all(is.finite(support))) mean(support) else if (is.finite(support[1])) support[1] + 1 else if (is.finite(support[2])) support[2] - 1 else 0
    }
  )
  assign(paste0("d_", name), entry, envir = custom_dists)
  known <- getOption("jaba.ir.custom_dists", list())
  known[[name]] <- args
  options(jaba.ir.custom_dists = known)
  known_sup <- getOption("jaba.ir.custom_dists_support", list())
  known_sup[[name]] <- as.numeric(support)
  options(jaba.ir.custom_dists_support = known_sup)
  invisible(name)
}

# 每一列的 log-sum-exp（整列皆為 -Inf 時回傳 -Inf 而非 NaN）
row_logsumexp <- function(M) {
  top <- apply(M, 1, max)
  ok <- is.finite(top)
  out <- rep(-Inf, nrow(M))
  if (any(ok)) out[ok] <- top[ok] + log(rowSums(exp(M[ok, , drop = FALSE] - top[ok])))
  out
}
