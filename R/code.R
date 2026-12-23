# cond_code()：從計畫產生可以執行的程式 -------------------------------------------------------
#
# 產生的是一個 R 函數的原始碼：資料進去，抽樣值出來，裡面沒有 jaba.cond 的模型物件。每個區塊的
# 更新式已經代入這個模型（線性預測式、分組的索引、先驗的數字）。只有 R 沒有的抽樣器
# （Polya-Gamma、截斷常態）呼叫 jaba.cond 的 cond_draw_pg()、cond_draw_tnorm()。
# 和 cond_gibbs(rng = "r", moves = FALSE) 用同一個種子時，抽到的值相同（差在浮點加總的順序）。
# 目前支援的區塊：normal（子宣告是 logit、probit、常態）、gamma、invgamma。其他區塊會說明是哪一個。

code_stop <- function(...) stop("jaba.cond: cond_code() cannot write this model yet: ", sprintf(...), call. = FALSE)

# 式子裡的 x[i]（i 是宣告的列索引、x 是和列一樣長的資料）改寫成 x。改不掉時回報
code_strip <- function(cm, k, e) {
  d <- cm$ir$decls[[k]]
  idx <- d$index_names
  identity_grid <- length(idx) == 1 && identical(as.integer(d$grid[, 1]), seq_len(d$n_rows))
  walk <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("[")) && length(e) == 3 && is.name(e[[3]]) && as.character(e[[3]]) %in% idx &&
      is.name(e[[2]]) && identity_grid) {
      x <- cm$values[[as.character(e[[2]])]]
      if (length(x) == d$n_rows) return(e[[2]])
    }
    for (i in seq_along(e)[-1]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- walk(e[[i]])
    e
  }
  out <- walk(e)
  if (any(all.vars(out) %in% idx)) code_stop("`%s` uses the row index in a way that is not a plain data lookup", deparse1(e))
  out
}

# 小的化簡：x - 0、0 + x、1 * x、0 * x、多餘的括號
code_simplify <- function(e) {
  if (!is.call(e)) return(e)
  for (i in seq_along(e)[-1]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- code_simplify(e[[i]])
  f <- as.character(e[[1]])[1]
  is0 <- function(x) is.numeric(x) && length(x) == 1 && x == 0
  is1 <- function(x) is.numeric(x) && length(x) == 1 && x == 1
  atom <- function(x) !is.call(x) || as.character(x[[1]])[1] %in% c("[", "(") || (is.call(x) && length(x) > 1 && is.name(x[[1]]) &&
    !as.character(x[[1]]) %in% c("+", "-", "*", "/", "^"))
  if (f == "(" && atom(e[[2]])) return(e[[2]])
  if (length(e) == 3) {
    a <- e[[2]]
    b <- e[[3]]
    if (f == "+" && is0(a)) return(b)
    if (f == "+" && is0(b)) return(a)
    if (f == "-" && is0(b)) return(a)
    if (f == "-" && is0(a)) return(code_simplify(call("-", b)))
    if (f == "*" && (is0(a) || is0(b))) return(0)
    if (f == "*" && is1(a)) return(b)
    if (f == "*" && is1(b)) return(a)
    if (f == "/" && is1(b)) return(a)
    if (f == "/" && is0(a)) return(0)
    if (f == "*" && is.numeric(a) && is.numeric(b)) return(a * b)
  }
  if (length(e) == 2 && f == "-") {
    a <- e[[2]]
    if (is.numeric(a)) return(-a)
    if (is.call(a) && identical(a[[1]], as.name("-")) && length(a) == 2) return(a[[2]])
    if (is.call(a) && identical(a[[1]], as.name("(")) && is.call(a[[2]]) && identical(a[[2]][[1]], as.name("-")) && length(a[[2]]) == 2) {
      return(a[[2]][[2]])
    }
  }
  e
}

# 式子對區塊變數是一次式：eta = c0 + c1 * v[索引]。回傳 c0、c1（代入模型的式子）與索引
code_affine <- function(e, v) {
  index <- NULL
  find <- function(e) {
    if (is.name(e) && as.character(e) == v) return(".x")
    if (!is.call(e)) return(NULL)
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) == v) {
      index <<- c(index, list(as.list(e)[-(1:2)]))
      return(".x")
    }
    NULL
  }
  # 其他有索引的項先換成暫時的名字，D() 才認得
  temps <- list()
  walk <- function(e) {
    hit <- find(e)
    if (!is.null(hit)) return(as.name(hit))
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("["))) {
      key <- deparse1(e)
      if (is.null(temps[[key]])) temps[[key]] <<- list(name = sprintf(".t%d", length(temps) + 1), expr = e)
      return(as.name(temps[[key]]$name))
    }
    for (i in seq_along(e)[-1]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- walk(e[[i]])
    e
  }
  flat <- walk(e)
  if (length(unique(lapply(index, \(a) vapply(a, deparse1, "")))) > 1) return(NULL)
  c1 <- tryCatch(stats::D(flat, ".x"), error = function(err) NULL)
  if (is.null(c1) || ".x" %in% all.vars(c1)) return(NULL)
  back <- function(e) {
    if (is.name(e)) {
      for (t in temps) if (identical(as.character(e), t$name)) return(t$expr)
      if (identical(as.character(e), ".x")) return(0)
      return(e)
    }
    if (!is.call(e)) return(e)
    for (i in seq_along(e)[-1]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- back(e[[i]])
    e
  }
  list(c0 = code_simplify(back(flat)), c1 = code_simplify(back(c1)), index = if (length(index) > 0) index[[1]])
}

# 區塊元素的編號（給加總分組用）：一維索引就是它自己，矩陣是 (欄 - 1) * 列數 + 列
code_group <- function(cm, k, v, index, elem) {
  x <- cm$values[[v]]
  if (is.null(index)) {
    g <- 1
  } else if (length(index) == 1) {
    g <- index[[1]]
  } else if (length(index) == 2 && is.matrix(x)) {
    g <- code_simplify(bquote((.(index[[2]]) - 1) * .(nrow(x)) + .(index[[1]])))
  } else {
    return(NULL)
  }
  got <- tryCatch(rep_len(as.integer(eval(g, eval_env(cm, cm$values))), length(elem)), error = function(e) NULL)
  if (is.null(got) || anyNA(elem) || !identical(got, as.integer(elem))) return(NULL)
  g
}

code_text <- function(e) paste(deparse(e, width.cutoff = 500L), collapse = " ")

# 要放進乘除或次方裡的式子：不是單一項就加括號
code_par <- function(e) {
  single <- !is.call(e) || (is.name(e[[1]]) && !as.character(e[[1]]) %in% c("+", "-", "*", "/", "^"))
  if (single && !(is.numeric(e) && e < 0)) code_text(e) else sprintf("(%s)", code_text(e))
}

# ---- 訊息 --------------------------------------------------------------------------------------
# 圖的一條邊：子宣告（因子節點）送給區塊（變數節點）的訊息。Gibbs 和 ECM 的程式都從同一個訊息寫出來：
# Gibbs 用抽到的擴充變數算訊息，ECM 把訊息對節點權重取期望。
#   normal：對區塊是二次式，訊息是 (prec, num)。列的線性預測式 eta = c0 + c1 * x[group]
#   gamma ：對精確度或變異數是 Gamma 形，訊息是 (shape, rate)
# expr(k, e)：宣告 k 的式子 e 換成程式用的式子（ECM 會把積分變數換成節點）
code_message <- function(cm, b, child, expr = \(k, e) code_strip(cm, k, e)) {
  v <- b$var
  if (isTRUE(child$dynamic)) code_stop("the rows of `%s` that read `%s` change with a discrete variable", child$target, v)
  kc <- child$decl
  fam <- cm$families[[kc]]
  m <- list(from = child$target, to = v, decl = kc, family = fam$type, rows = cm$ir$decls[[kc]]$n_rows, n = b$n_elem)
  if (b$update == "normal") {
    if (!fam$type %in% c("logit", "probit", "gauss")) code_stop("the %s rows of `%s` under the normal block `%s`", fam$type, child$target, v)
    af <- code_affine(expr(kc, fam$eta), v)
    g <- if (!is.null(af)) code_group(cm, kc, v, af$index, child$elem)
    if (is.null(af) || is.null(g)) code_stop("the linear predictor of `%s` as a function of `%s`", child$target, v)
    m$kind <- "normal"
    m$c1 <- code_simplify(call("(", af$c1))
    m$c0 <- af$c0
    m$group <- g
    if (fam$type == "logit") m$size <- code_strip(cm, kc, fam$size)
    if (fam$type == "gauss") m$scale <- expr(kc, fam$scale)
    return(m)
  }
  if (fam$type != "gauss") code_stop("the %s rows of `%s` under the %s block `%s`", fam$type, child$target, b$update, v)
  sc <- code_strip(cm, kc, fam$scale)
  ix <- code_indices(list(sc), v)
  g <- code_group(cm, kc, v, if (length(ix) > 0 && length(ix[[length(ix)]]) > 0) ix[[length(ix)]], child$elem)
  if (is.null(g)) code_stop("the scale of `%s` as a function of `%s`", child$target, v)
  # 尺度在 v = 1 的值：列的精確度是 v（或 1 / v）乘上 1 / scale1^2
  one <- function(e) {
    if (is.name(e) && as.character(e) == v) return(1)
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) == v) return(1)
    for (i in seq_along(e)[-1]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- one(e[[i]])
    e
  }
  m$kind <- "gamma"
  m$scale1 <- one(sc)
  m$eta <- expr(kc, fam$eta)
  m$group <- g
  m
}

# 訊息寫成程式（不含縮排）。y、resp：子宣告的資料與反應（對數常態是 log(y)）。
# aug：Gibbs 的擴充變數名字。w：ECM 的節點權重名字（有給就是取期望）
code_render <- function(m, note, y, resp, aug = NULL, w = NULL) {
  W <- if (is.null(w)) "" else paste0(w, " * ")
  g <- note(m$group)
  n <- m$n
  if (m$kind == "gamma") {
    c1 <- if (length(all.vars(m$scale1)) == 0) code_text(1 / eval(m$scale1, baseenv())^2) else sprintf("(1 / %s^2)", note(m$scale1, TRUE))
    return(c(sprintf("resid <- rep_len(%s - %s, %d)", resp, note(m$eta, TRUE), m$rows),
      sprintf("shape <- shape + sum_by(rep_len(%s / 2, %d), %s, %d)", w %||% "1", m$rows, g, n),
      sprintf("rate <- rate + sum_by(%s%s * resid^2 / 2, %s, %d)", W, c1, g, n)))
  }
  out <- c(sprintf("c1 <- %s", note(m$c1)), sprintf("c0 <- %s", note(m$c0)))
  if (m$family == "logit") {
    if (is.null(aug)) {
      x_row <- if (identical(m$group, 1)) m$to else sprintf("%s[%s]", m$to, g)
      out <- c(out, sprintf("omega <- pg_mean(%s, c0 + c1 * %s)   # the mean of the Polya-Gamma variable", note(m$size), x_row))
      aug <- "omega"
    }
    return(c(out, sprintf("prec <- prec + sum_by(%s%s * (c1 * c1), %s, %d)", W, aug, g, n),
      sprintf("num <- num + sum_by(%sc1 * ((%s - %s / 2) - %s * c0), %s, %d)", W, y, note(m$size, TRUE), aug, g, n)))
  }
  if (m$family == "probit") {
    return(c(out, sprintf("prec <- prec + sum_by(rep_len(c1 * c1, %d), %s, %d)", m$rows, g, n),
      sprintf("num <- num + sum_by(c1 * (%s - c0), %s, %d)", aug, g, n)))
  }
  s2 <- sprintf("%s^2", note(m$scale, TRUE))
  c(out, sprintf("prec <- prec + sum_by(rep_len(%s(c1 * c1) / %s, %d), %s, %d)", W, s2, m$rows, g, n),
    sprintf("num <- num + sum_by(rep_len(%sc1 * (%s - c0) / %s, %d), %s, %d)", W, resp, s2, m$rows, g, n))
}

# 圖物件 g（cond_messages()）裡這條邊的訊息；沒有圖或那條邊沒有閉式訊息時，從模型建
code_lookup <- function(cm, g) {
  force(g)
  function(b, child) {
    for (m in g$messages) {
      if (identical(m$to, b$var) && identical(m$decl, child$decl) && m$kind %in% c("normal", "gamma")) return(m)
    }
    code_message(cm, b, child)
  }
}

# 圖裡被刪掉的邊（drop_message()）、加上去的邊（add_message()）、改過的密度訊息
code_dropped <- function(g, v, decl) {
  any(vapply(g$messages %||% list(), \(m) isTRUE(m$dropped) && identical(m$to, v) && identical(m$decl, decl), logical(1)))
}
code_added <- function(g, v) Filter(\(m) isTRUE(m$added) && identical(m$to, v), g$messages %||% list())
code_density <- function(g, v, decl) {
  Find(\(m) identical(m$kind, "density") && isTRUE(m$changed) && identical(m$to, v) && identical(m$decl, decl), g$messages %||% list())
}
# 加上去的邊代表的因子的對數密度（寫進目標函數）。update：收訊息的節點的種類
code_added_density <- function(m, update, note) {
  if (m$kind == "density") return(sprintf("sum(rep_len(%s, %d))", note(m$density), m$rows))
  x <- if (identical(m$group, 1)) m$to else sprintf("%s[%s]", m$to, note(m$group))
  if (m$kind == "normal") {
    return(sprintf("sum(rep_len(dnorm(%s, %s + %s * %s, %s, log = TRUE), %d))", note(m$y), note(m$c0, TRUE), note(m$c1, TRUE), x, note(m$scale), m$rows))
  }
  sprintf("sum(rep_len(dnorm(%s, %s, %s %s sqrt(%s), log = TRUE), %d))", note(m$y), note(m$eta), note(m$scale1, TRUE),
    if (update == "gamma") "/" else "*", x, m$rows)
}
# 圖的訊息改過或刪過：模型宣告的目標函數就不是程式在最大化的東西
code_graph_changed <- function(g) {
  length(g$custom$gibbs) + length(g$custom$ecm) > 0 || any(vapply(g$messages %||% list(), \(m) isTRUE(m$changed) || isTRUE(m$dropped), logical(1)))
}

# 使用者自己寫的步驟（change_node()、add_node()）：加上說明，並回報讀到的名字
code_custom <- function(v, lines, what) c(sprintf("# %s: %s", v, what), lines, "")

code_start <- function(v, x, fixed = NULL) {
  start <- if (length(unique(as.vector(x))) == 1) code_text(as.vector(x)[1]) else code_text(as.vector(x))
  shape <- if (is.matrix(x)) sprintf("matrix(%s, %d, %d)", start, nrow(x), ncol(x)) else sprintf("rep_len(%s, %d)", start, length(x))
  out <- sprintf("  %s <- if (is.null(init$%s)) %s else init$%s", v, v, shape, v)
  if (!is.null(fixed)) {
    hit <- which(!is.na(fixed))
    if (length(hit) > 0) out <- c(out, sprintf("  %s[%s] <- %s", v, code_text(hit), code_text(as.numeric(fixed[hit]))))
  }
  out
}

code_edge_label <- function(m) sprintf("# message %s -> %s (%s rows)", m$from, m$to, m$family)

# 這段程式裡的名字不能和模型、資料的名字相同
code_reserved <- c("prec", "num", "c0", "c1", "shape", "rate", "draws", "it", "data", "init", "n_iter", "n_burn", "sum_by",
  "resid", "kept", "u", "u_new", "log_ratio", "accept", "ok", "cur", "new", "sel", "h", "out", "mh_new", "mh_count", "mh_adapt",
  "logit_loglik", "pcm_loglik", "ordered_loglik", "climb")

# 一輪裡節點的預設順序：沒有閉式的節點、擴充變數、常態、精確度與變異數、其他、使用者加的節點
code_order <- function(plan, g = NULL) {
  upd <- vapply(plan, \(b) b$update, "")
  c(names(plan)[upd == "mh"], if (length(augmented_decls(plan)) > 0) "(augment)", names(plan)[upd == "normal"],
    names(plan)[upd %in% c("gamma", "invgamma")], names(plan)[!upd %in% c("mh", "normal", "gamma", "invgamma")], names(g$added))
}

# 式子裡 v[...] 的索引（每次出現一組）；v 不帶索引出現時是 list()
code_indices <- function(exprs, v) {
  found <- list()
  walk <- function(e) {
    if (is.name(e) && as.character(e) == v) found[[length(found) + 1]] <<- list()
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) == v) {
      found[[length(found) + 1]] <<- as.list(e)[-(1:2)]
      for (i in seq_along(e)[-(1:2)]) if (!identical(e[[i]], quote(expr = ))) walk(e[[i]])
      return(invisible())
    }
    for (i in seq_along(e)[-1]) if (!identical(e[[i]], quote(expr = ))) walk(e[[i]])
  }
  for (e in exprs) walk(e)
  found
}

# 無界尺度的轉換（R/gibbs.R 的 to_free()、from_free()、log_jacobian()）寫成程式文字
code_free <- function(s) {
  num <- function(x) code_par(x)
  if (is.finite(s[1]) && is.finite(s[2])) {
    return(list(scale = "logit", to = \(x) sprintf("qlogis((%s - %s) / %s)", x, num(s[1]), num(s[2] - s[1])),
      from = \(u) sprintf("%s + %s * plogis(%s)", num(s[1]), num(s[2] - s[1]), u),
      jac = \(u) sprintf("(plogis(%s, log.p = TRUE) + plogis(-%s, log.p = TRUE))", u, u)))
  }
  if (is.finite(s[1])) {
    lo <- if (s[1] == 0) "" else sprintf(" - %s", num(s[1]))
    return(list(scale = "log", to = \(x) if (lo == "") sprintf("log(%s)", x) else sprintf("log(%s%s)", x, lo),
      from = \(u) if (lo == "") sprintf("exp(%s)", u) else sprintf("%s + exp(%s)", num(s[1]), u), jac = \(u) u))
  }
  if (is.finite(s[2])) {
    return(list(scale = "log", to = \(x) sprintf("log(%s - %s)", num(s[2]), x), from = \(u) sprintf("%s - exp(%s)", num(s[2]), u),
      jac = \(u) u))
  }
  list(scale = NULL, to = \(x) x, from = \(u) u, jac = NULL)
}

#' Write the sampler of a model as R code
#'
#' Returns the source of an R function that runs the Gibbs sampler of this
#' model: data in, draws out. The update of every block is written out for
#' this model (its linear predictor, the index it is summed over, the numbers
#' of its prior), so the code can be read, changed and run without the model
#' object. Only the samplers R does not have (Pólya–Gamma, truncated normal)
#' are calls to [cond_draw_pg()] and [cond_draw_tnorm()].
#'
#' With the same seed the function draws the same values as
#' `cond_gibbs(cm, rng = "r", mh = "rw", moves = FALSE)`, up to the order of
#' floating point sums.
#'
#' Blocks that can be written so far: normal blocks whose children are logit,
#' probit or normal rows, gamma and inverse gamma blocks, and Metropolis
#' blocks (random walk, with the step sizes tuned during burn-in) whose
#' children are logit, probit, normal, lognormal, partial credit or ordered
#' rows. For any other block the error names it. With Metropolis blocks the
#' function also returns `accept`, the acceptance rate of each.
#'
#' @param cm A model from [cond_model()], or a graph from [cond_messages()]
#'   (changed with [set_message()], [change_node()] or [add_node()]).
#' @param method `"gibbs"` for the sampler, `"ecm"` for the ECM algorithm
#'   that finds the posterior mode with the `quadrature()` variable summed
#'   out on a grid. The ECM function takes `data`, `max_iter`, `tol` and
#'   `init` and returns `values`, `objective` (one value per iteration),
#'   `weights` (persons by nodes) and `eap`. It is the plain algorithm: the
#'   same iterations as `cond_ecm(cm, accelerate = FALSE, newton = FALSE,
#'   collapse = FALSE)`, without the jump that [cond_ecm()] tries every 25
#'   iterations, so it reaches the same mode in more iterations. So far for
#'   one `quadrature()` variable with a fixed normal prior. The sizes of the
#'   data are written into the code: it runs on data of the same shape.
#' @param plan A plan from [cond_plan()].
#' @param file If given, the code is also written to this file.
#' @param name The name of the function in the code.
#' @param n_nodes For `"ecm"`: the number of nodes, as in [cond_ecm()].
#' @return The code, a character vector of class `jaba_cond_code` (one line
#'   per element). `eval(parse(text = code))` defines the function, which
#'   takes `data`, `n_iter`, `n_burn` and `init` (a list of start values) and
#'   returns a list with `draws` and `values`.
#' @export
cond_code <- function(cm, method = c("gibbs", "ecm"), plan = NULL, file = NULL, name = NULL, n_nodes = NULL) {
  method <- match.arg(method)
  g <- NULL
  rules <- NULL
  if (inherits(cm, "jaba_cond_rules")) {
    rules <- cm
    cm <- rules$graph
    rules_check(rules)
    method <- if (any(rules$nodes$act == "sum out")) "ecm" else "gibbs"
  }
  if (inherits(cm, "jaba_cond_messages")) {
    g <- cm
    cm <- g$cm
    plan <- plan %||% g$plan
  }
  plan <- plan %||% cond_plan(cm)
  if (!is.null(cm$cml)) code_stop("conditional likelihood models")
  if (method == "ecm") {
    out <- unname(code_ecm(cm, plan, name, n_nodes, g, rules = rules))
    if (!is.null(file)) writeLines(out, file)
    return(structure(out, class = "jaba_cond_code"))
  }
  est <- cm$est_vars
  data_names <- ls(cm$input_env)
  msg_of <- code_lookup(cm, g)
  # 規則（cond_rules()）：節點是抽樣還是取眾數，擴充變數是抽樣還是取平均。沒有規則就是 Gibbs
  act_of <- function(v) if (is.null(rules)) "draw" else rules$nodes$act[match(v, rules$nodes$node)]
  aug_mean <- identical(act_of("(augment)"), "mean")
  all_mode <- !is.null(rules) && all(rules$nodes$act %in% c("mode", "mean", "own step"))
  name <- name %||% if (all_mode) "em_fit" else "gibbs_sampler"
  # 自己寫的步驟有兩份：抽樣的程式用 gibbs 那份，全部取眾數的程式（EM）用 ecm 那份
  own <- if (all_mode) "ecm" else "gibbs"
  custom <- g$custom[[own]] %||% list()
  added <- lapply(Filter(\(a) !is.null(a[[own]]), g$added %||% list()), \(a) {
    a$gibbs <- a[[own]]
    a
  })
  clash <- intersect(code_reserved, c(est, data_names, names(added)))
  if (all_mode) clash <- c(clash, intersect(c("log_posterior", "objective", "converged", "max_iter", "tol", "before"), c(est, data_names, names(added))))
  if (length(clash) > 0) code_stop("the name `%s` is used by the generated code", clash[1])
  used_data <- character()
  note <- function(e, par = FALSE) {
    used_data <<- union(used_data, intersect(all.vars(e), data_names))
    if (par) code_par(e) else code_text(e)
  }
  n_of <- function(v) length(cm$values[[v]])
  target_text <- function(k) {
    d <- cm$ir$decls[[k]]
    if (!identical(as.integer(cm$elem_of_row[[k]]), seq_len(d$n_rows)) || length(cm$values[[d$target]]) != d$n_rows) {
      code_stop("the rows of `%s` are not its elements in order", d$target)
    }
    used_data <<- union(used_data, intersect(d$target, data_names))
    d$target
  }
  aug <- augmented_decls(plan)
  aug_name <- function(k) sprintf("%s_%s", if (cm$families[[k]]$type == "logit") "omega" else "z", cm$ir$decls[[k]]$target)
  # 每個節點一段程式，最後照順序接起來（規則的列順序就是一輪裡的順序）
  chunks <- list()
  cur <- "(augment)"
  put <- function(x) chunks[[cur]] <<- c(chunks[[cur]], x)
  line <- function(...) put(paste0("    ", sprintf(...)))
  blank <- function() put("")
  # ---- 擴充變數 ----
  for (k in aug) {
    fam <- cm$families[[k]]
    y <- target_text(k)
    eta <- note(code_strip(cm, k, fam$eta))
    if (fam$type == "logit") {
      if (!aug_mean) line("# %s | rest ~ Polya-Gamma(size, eta), one for every row of %s", aug_name(k), y)
      if (aug_mean) {
        line("# rule: %s is replaced by its mean given the rest, E[Polya-Gamma(size, eta)]", aug_name(k))
        line("%s <- pg_mean(%s, %s)", aug_name(k), note(code_strip(cm, k, fam$size)), eta)
      } else {
        line("%s <- cond_draw_pg(%s, %s)", aug_name(k), note(code_strip(cm, k, fam$size)), eta)
      }
    } else if (fam$type == "probit") {
      if (!aug_mean) line("# %s | rest ~ N(eta, 1), positive when %s is 1 and negative when it is 0", aug_name(k), y)
      if (aug_mean) {
        line("# rule: %s is replaced by its mean given the rest, the mean of N(eta, 1) cut at 0", aug_name(k))
        line("%s <- local({", aug_name(k))
        line("  eta <- %s", eta)
        line("  side <- ifelse(%s > 0.5, 1, -1)", y)
        line("  eta + side * exp(dnorm(eta, log = TRUE) - pnorm(side * eta, log.p = TRUE))")
        line("})")
      } else {
        line("%s <- cond_draw_tnorm(%s, 1, ifelse(%s > 0.5, 0, -Inf), ifelse(%s > 0.5, Inf, 0))", aug_name(k), eta, y, y)
      }
    } else {
      code_stop("the asymmetric Laplace rows of `%s`", y)
    }
    blank()
  }
  fixed_lines <- function() {
    for (v in names(cm$fixed)) {
      hit <- which(!is.na(cm$fixed[[v]]))
      if (length(hit) > 0) line("%s[%s] <- %s", v, code_text(hit), code_text(as.numeric(cm$fixed[[v]][hit])))
    }
  }
  prior_ok <- function(b) {
    k <- b$prior_decl
    if (!identical(as.integer(cm$elem_of_row[[k]]), seq_len(b$n_elem))) code_stop("the prior of `%s` does not cover its elements in order", b$var)
    k
  }
  # ---- MH 區塊（隨機漫步，和 cond_gibbs(mh = "rw") 相同）----
  mh_blocks <- Filter(\(b) b$update == "mh" && !b$var %in% names(custom) && act_of(b$var) != "mode", plan)
  need_climb <- FALSE
  note_lines <- function(lines) used_data <<- union(used_data, intersect(all.vars(parse(text = lines)), data_names))
  own_step <- "your own step (change_node())"
  mh_setup <- character()
  helpers <- character()
  setup <- function(...) mh_setup <<- c(mh_setup, paste0("  ", sprintf(...)))
  mline <- line
  # 一個宣告每一列的對數密度（程式文字）
  row_loglik <- function(kc, who) {
    d <- cm$ir$decls[[kc]]
    fam <- cm$families[[kc]]
    if (d$truncated) code_stop("the truncated rows of `%s` under the mh block `%s`", d$target, who)
    y <- if (d$target %in% est) {
      if (!identical(as.integer(cm$elem_of_row[[kc]]), seq_len(d$n_rows))) code_stop("the rows of `%s` are not its elements in order", d$target)
      d$target
    } else {
      target_text(kc)
    }
    arg <- function(e, par = FALSE) note(code_strip(cm, kc, e), par)
    if (fam$type == "logit") {
      helpers <<- union(helpers, "logit")
      return(sprintf("logit_loglik(%s, %s, %s)", y, arg(fam$size), arg(fam$eta)))
    }
    if (fam$type == "probit") return(sprintf("pnorm(ifelse(%s > 0.5, 1, -1) * %s, log.p = TRUE)", y, arg(fam$eta, TRUE)))
    if (fam$type == "gauss") {
      if (fam$log_response) return(sprintf("dlnorm(%s, %s, %s, log = TRUE)", y, arg(fam$eta), arg(fam$scale)))
      return(sprintf("dnorm(%s, %s, %s, log = TRUE)", y, arg(fam$eta), arg(fam$scale)))
    }
    a <- jaba.ir::ir_dist_args(d)
    if (is_ordinal_dist(d$dist)) {
      # 切點要是「列 × 步驟」的矩陣
      cut <- code_strip(cm, kc, a$cut)
      val <- tryCatch(eval(cut, cm$values, cm$input_env), error = function(e) NULL)
      cut_text <- if (is.matrix(val) && nrow(val) == d$n_rows) {
        note(cut)
      } else if (!is.null(val) && !is.matrix(val) && length(code_indices(list(a$cut), d$index_names[1])) == 0) {
        sprintf("matrix(%s, %d, %d, byrow = TRUE)", note(cut), d$n_rows, length(val))
      } else {
        code_stop("the cutpoints of `%s`", d$target)
      }
      L <- if (is.matrix(val)) ncol(val) else length(val)
      if (d$dist %in% c("dpcm", "dtppcm")) {
        disc <- if (is.null(a$disc)) 1 else code_strip(cm, kc, a$disc)
        dv <- tryCatch(eval(disc, cm$values, cm$input_env), error = function(e) NULL)
        if (is.null(dv) || !(length(dv) %in% c(1, d$n_rows) || (is.matrix(dv) && identical(dim(dv), c(d$n_rows, L))))) {
          code_stop("the discrimination of `%s`", d$target)
        }
        helpers <<- union(helpers, "pcm")
        return(sprintf("pcm_loglik(%s, %s, %s, %s)", y, arg(a$eta), cut_text, note(disc)))
      }
      helpers <<- union(helpers, "ordered")
      return(sprintf("ordered_loglik(%s, %s, %s, %s)", y, arg(a$eta), cut_text, if (d$dist == "dordlogit") "plogis" else "pnorm"))
    }
    code_stop("the %s rows of `%s` under the mh block `%s`", d$dist, d$target, who)
  }
  # 區塊自己的先驗，每個元素一個值。截斷常態的正規化常數在接受比裡消掉，不寫
  prior_text <- function(b) {
    k <- b$prior_decl
    d <- cm$ir$decls[[k]]
    v <- b$var
    args <- lapply(jaba.ir::ir_dist_args(d), \(e) code_strip(cm, k, e))
    # 元素的順序和宣告的列不同（矩陣）時，先驗的參數要每個元素都一樣
    in_order <- identical(as.integer(cm$elem_of_row[[k]]), seq_len(b$n_elem))
    same <- all(vapply(args, \(e) length(tryCatch(eval(e, cm$values, cm$input_env), error = function(err) 1:2)) == 1, logical(1)))
    if (!in_order && !(same && identical(sort(as.integer(cm$elem_of_row[[k]])), seq_len(b$n_elem)))) {
      code_stop("the prior of `%s` does not cover its elements in order", v)
    }
    a <- lapply(args, note)
    if (d$truncated && (d$dist != "dnorm" || any(all.vars(d$rhs) %in% est))) code_stop("the truncated %s prior of `%s`", d$dist, v)
    switch(d$dist,
      dnorm = sprintf("dnorm(%s, %s, %s, log = TRUE)", v, a$mean, a$sd),
      dlnorm = sprintf("dlnorm(%s, %s, %s, log = TRUE)", v, a$meanlog, a$sdlog),
      dgamma = sprintf("dgamma(%s, shape = %s, scale = %s, log = TRUE)", v, a$shape, a$scale),
      dinvgamma = sprintf("(dgamma(1 / %s, shape = %s, scale = %s, log = TRUE) - 2 * log(%s))", v, a$shape, a$rate, v),
      code_stop("the %s prior of the mh block `%s`", d$dist, v))
  }
  for (b in Filter(\(b) b$update == "mh", plan)) {
    v <- b$var
    n <- b$n_elem
    cur <- v
    if (v %in% names(custom)) {
      note_lines(custom[[v]])
      put(paste0("    ", code_custom(v, custom[[v]], own_step)))
      next
    }
    own_names <- c(sprintf("%s_new", v), sprintf("mh_%s", v), sprintf("log_target_%s", v), sprintf("unit_%s", v), sprintf("pos_%s", v))
    if (any(own_names %in% c(est, data_names))) code_stop("a name like `%s_new` is used by the generated code", v)
    if (!is.null(b$free)) code_stop("the mh block `%s` has fixed elements", v)
    unit <- !is.null(b$unit)
    n_out <- if (unit) b$n_unit else n
    x <- cm$values[[v]]
    if (unit) {
      unit_text <- if (is.matrix(x) && identical(as.integer(b$unit), as.integer(row(x)))) {
        sprintf("row(%s)", v)
      } else if (is.matrix(x) && identical(as.integer(b$unit), as.integer(col(x)))) {
        sprintf("col(%s)", v)
      } else {
        code_text(as.integer(b$unit))
      }
      pos_text <- if (is.matrix(x) && identical(as.integer(b$pos), as.integer(col(x)))) {
        sprintf("col(%s)", v)
      } else if (is.matrix(x) && identical(as.integer(b$pos), as.integer(row(x)))) {
        sprintf("row(%s)", v)
      } else {
        code_text(as.integer(b$pos))
      }
      setup("# %s is updated one unit at a time: unit_%s says which unit an element belongs to, pos_%s its place in the unit", v, v, v)
      setup("unit_%s <- as.vector(%s)", v, unit_text)
      setup("pos_%s <- as.vector(%s)", v, pos_text)
    }
    what <- if (unit) sprintf("every unit of %s", v) else if (n == 1) v else sprintf("every element of %s", v)
    setup("# log conditional density of %s, up to a constant: its prior plus the rows that read it", what)
    setup("log_target_%s <- function(%s) {", v, v)
    prior <- prior_text(b)
    if (unit) setup("  out <- sum_by(rep_len(%s, %d), unit_%s, %d)", prior, n, v, n_out) else setup("  out <- rep_len(%s, %d)", prior, n)
    ord <- cm$ordered[[v]]
    if (!is.null(ord)) {
      grp <- if (unit) b$unit else ord$slice
      one_to_one <- all(tapply(grp, ord$slice, \(g) length(unique(g))) == 1) && length(unique(grp)) == length(unique(ord$slice))
      if (!unit || !one_to_one) code_stop("the ordered() constraint of the mh block `%s`", v)
      setup("  # ordered(): a unit whose elements are not increasing has density 0")
      setup("  out <- out + sum_by(ifelse(%s[%s] > %s[%s], 0, -Inf), %s, %d)", v, code_text(as.integer(ord$hi)), v, code_text(as.integer(ord$lo)),
        code_text(as.integer(b$unit[ord$lo])), n_out)
    }
    for (child in b$children) {
      if (code_dropped(g, v, child$decl)) {
        setup("  # message %s -> %s: dropped (drop_message())", child$target, v)
        next
      }
      if (isTRUE(child$dynamic)) code_stop("the rows of `%s` that read `%s` change with a discrete variable", child$target, v)
      kc <- child$decl
      d <- cm$ir$decls[[kc]]
      want <- if (unit) child$unit_row else child$elem
      if (is.null(want) || anyNA(want) || length(want) != d$n_rows) code_stop("which rows of `%s` read `%s`", child$target, v)
      exprs <- lapply(c(jaba.ir::ir_dist_args(d), list(cm$families[[kc]]$eta, cm$families[[kc]]$scale)), \(e) if (is.null(e)) NULL else
        tryCatch(code_strip(cm, kc, e), error = function(err) NULL))
      cand <- list(1)
      for (ix in code_indices(Filter(Negate(is.null), exprs), v)) {
        cand <- c(cand, Filter(\(e) !identical(e, quote(expr = )), ix))
        if (!unit && length(ix) > 0) cand <- c(list(code_group(cm, kc, v, ix, child$elem)), cand)
      }
      by <- NULL
      for (e in Filter(Negate(is.null), cand)) {
        got <- tryCatch(rep_len(as.integer(eval(e, cm$values, cm$input_env)), d$n_rows), error = function(err) NULL)
        if (!is.null(got) && identical(got, as.integer(want))) {
          by <- e
          break
        }
      }
      mm <- code_density(g, v, kc)
      if (!is.null(mm$group)) by <- mm$group
      if (is.null(by)) code_stop("which rows of `%s` read `%s`", child$target, v)
      if (!is.null(mm)) setup("  # message %s -> %s: changed with set_message()", child$target, v)
      setup("  out <- out + sum_by(rep_len(%s, %d), %s, %d)", if (is.null(mm$density)) row_loglik(kc, v) else note(mm$density), d$n_rows,
        note(by), n_out)
    }
    for (m in code_added(g, v)) {
      setup("  # message %s -> %s: added with add_message()", m$from, v)
      setup("  out <- out + sum_by(rep_len(%s, %d), %s, %d)", note(m$density), m$rows, note(m$group), n_out)
    }
    setup("  out")
    setup("}")
    f <- code_free(b$support)
    if (act_of(v) == "mode") {
      # 沒有閉式的節點取眾數：在無界尺度上用差分的牛頓步往上走，密度不下降才接受
      need_climb <- TRUE
      free <- if (is.null(f$scale)) "" else sprintf(" on the %s scale", f$scale)
      fns <- sprintf("function(x) %s, function(u) %s", f$to("x"), f$from("u"))
      if (!unit) {
        mline("# rule: %s takes the mode of its conditional density. No closed form: one Newton step uphill%s,", v, free)
        mline("# every element on its own")
        mline("%s <- climb(log_target_%s, %s, %s)", v, v, v, fns)
      } else {
        mline("# rule: %s takes the mode of its conditional density. No closed form: one Newton step uphill%s,", v, free)
        mline("# all units at once, one element of each unit at a time")
        mline("for (h in seq_len(%d)) %s <- climb(log_target_%s, %s, %s, pos_%s == h, unit_%s)", max(b$pos), v, v, v, fns, v, v)
      }
      blank()
      mh_setup <- c(mh_setup, "")
      next
    }
    setup("mh_%s <- mh_new(%d)", v, n)
    on <- if (is.null(f$scale)) "" else sprintf(" on the %s scale (u = %s; the change of variable adds %s to the log density)", f$scale,
      f$to(v), if (f$scale == "log") "u" else "log(p) + log(1 - p)")
    if (!unit) {
      mline("# %s | rest: random-walk Metropolis%s, every element on its own", v, on)
      mline("u <- %s", f$to(v))
      mline("u_new <- u + mh_%s$step * rnorm(%d)", v, n)
      mline("%s_new <- %s", v, v)
      mline("%s_new[] <- %s", v, f$from("u_new"))
      if (is.null(f$jac)) {
        mline("log_ratio <- log_target_%s(%s_new) - log_target_%s(%s)", v, v, v, v)
      } else {
        mline("log_ratio <- log_target_%s(%s_new) + %s - log_target_%s(%s) - %s", v, v, f$jac("u_new"), v, v, f$jac("u"))
      }
      mline("accept <- log(runif(%d)) < log_ratio", n)
      mline("accept[is.na(accept)] <- FALSE")
      mline("%s[accept] <- %s_new[accept]", v, v)
      mline("mh_%s <- mh_count(mh_%s, accept, 1)", v, v)
    } else {
      mline("# %s | rest: random-walk Metropolis%s. Units do not share rows, so all units move at once,", v, on)
      mline("# one element of each unit at a time")
      mline("cur <- log_target_%s(%s)", v, v)
      mline("for (h in seq_len(%d)) {", max(b$pos))
      mline("  sel <- pos_%s == h", v)
      mline("  u <- %s", f$to(v))
      mline("  u_new <- u")
      mline("  u_new[sel] <- u[sel] + mh_%s$step[sel] * rnorm(sum(sel))", v)
      mline("  %s_new <- %s", v, v)
      mline("  %s_new[] <- %s", v, f$from("u_new"))
      mline("  new <- log_target_%s(%s_new)", v, v)
      if (is.null(f$jac)) {
        mline("  log_ratio <- new - cur")
      } else {
        mline("  log_ratio <- new - cur + sum_by(%s - %s, unit_%s[sel], %d)", f$jac("u_new[sel]"), f$jac("u[sel]"), v, b$n_unit)
      }
      mline("  ok <- log(runif(%d)) < log_ratio", b$n_unit)
      mline("  ok[is.na(ok)] <- FALSE")
      mline("  cur[ok] <- new[ok]")
      mline("  accept <- sel & ok[unit_%s]", v)
      mline("  %s[accept] <- %s_new[accept]", v, v)
      mline("  mh_%s <- mh_count(mh_%s, accept, sel)", v, v)
      mline("}")
    }
    blank()
    mh_setup <- c(mh_setup, "")
  }
  # ---- 常態區塊 ----
  for (b in plan) {
    if (b$update != "normal") next
    v <- b$var
    cur <- v
    if (v %in% names(custom)) {
      note_lines(custom[[v]])
      for (l in code_custom(v, custom[[v]], own_step)) line("%s", l)
      next
    }
    if (length(b$mvn_children) > 0) code_stop("the normal block `%s` has a multi_normal child", v)
    k <- prior_ok(b)
    a <- lapply(jaba.ir::ir_dist_args(cm$ir$decls[[k]]), \(e) code_strip(cm, k, e))
    line("# %s | rest ~ N(num / prec, 1 / prec): prior N(%s, %s), then one term per row that reads %s", v, code_text(a$mean), code_text(a$sd), v)
    line("prec <- rep_len(1 / %s^2, %d)", note(a$sd, TRUE), b$n_elem)
    line("num <- rep_len(%s / %s^2, %d)", note(a$mean, TRUE), note(a$sd, TRUE), b$n_elem)
    for (child in b$children) {
      if (code_dropped(g, v, child$decl)) {
        line("# message %s -> %s: dropped (drop_message())", child$target, v)
        next
      }
      m <- msg_of(b, child)
      y <- target_text(m$decl)
      line("%s", code_edge_label(m))
      for (l in code_render(m, note, y, if (cm$families[[m$decl]]$log_response) sprintf("log(%s)", y) else y,
        aug = if (m$family != "gauss") aug_name(m$decl))) line("%s", l)
    }
    for (m in code_added(g, v)) {
      line("# message %s -> %s: added with add_message()", m$from, v)
      for (l in code_render(m, note, note(m$y, TRUE), note(m$y, TRUE))) line("%s", l)
    }
    d <- cm$ir$decls[[k]]
    if (d$truncated) {
      rhs <- as.list(d$rhs)
      lo <- if (is.null(rhs$lower_)) -Inf else code_strip(cm, k, rhs$lower_)
      up <- if (is.null(rhs$upper_)) Inf else code_strip(cm, k, rhs$upper_)
      if (act_of(v) == "mode") {
        line("# rule: %s takes the mode of the product of its messages, inside its bounds", v)
        line("%s[] <- pmin(pmax(num / prec, %s), %s)", v, note(lo), note(up))
      } else {
        line("%s[] <- cond_draw_tnorm(num / prec, 1 / sqrt(prec), %s, %s)", v, note(lo), note(up))
      }
    } else if (act_of(v) == "mode") {
      line("# rule: %s takes the mode of the product of its messages", v)
      line("%s[] <- num / prec", v)
    } else {
      line("%s[] <- num / prec + rnorm(%d) / sqrt(prec)", v, b$n_elem)
    }
    fixed_lines()
    blank()
  }
  # ---- 精確度與變異數 ----
  for (b in plan) {
    if (!b$update %in% c("gamma", "invgamma")) next
    v <- b$var
    cur <- v
    if (v %in% names(custom)) {
      note_lines(custom[[v]])
      for (l in code_custom(v, custom[[v]], own_step)) line("%s", l)
      next
    }
    k <- prior_ok(b)
    a <- lapply(jaba.ir::ir_dist_args(cm$ir$decls[[k]]), \(e) code_strip(cm, k, e))
    what <- if (b$update == "gamma") v else sprintf("1 / %s", v)
    line("# %s | rest ~ Gamma(shape, rate): prior, then 1/2 and squared residual / 2 per row", what)
    line("shape <- rep_len(%s, %d)", note(a$shape), b$n_elem)
    line("rate <- rep_len(1 / %s, %d)", note(if (b$update == "gamma") a$scale else a$rate, TRUE), b$n_elem)
    for (child in b$children) {
      if (code_dropped(g, v, child$decl)) {
        line("# message %s -> %s: dropped (drop_message())", child$target, v)
        next
      }
      m <- msg_of(b, child)
      y <- target_text(m$decl)
      line("%s", code_edge_label(m))
      for (l in code_render(m, note, y, if (cm$families[[m$decl]]$log_response) sprintf("log(%s)", y) else y)) line("%s", l)
    }
    for (m in code_added(g, v)) {
      line("# message %s -> %s: added with add_message()", m$from, v)
      for (l in code_render(m, note, note(m$y, TRUE), note(m$y, TRUE))) line("%s", l)
    }
    if (act_of(v) == "mode") {
      line("# rule: %s takes the mode of the product of its messages", v)
      line("%s[] <- %s", v, if (b$update == "gamma") "(shape - 1) / rate" else "rate / (shape + 1)")
    } else {
      line("%s[] <- %srgamma(%d, shape = shape, rate = rate)", v, if (b$update == "gamma") "" else "1 / ", b$n_elem)
    }
    blank()
  }
  other <- Filter(\(b) !b$update %in% c("normal", "gamma", "invgamma", "mh"), plan)
  for (b in other) {
    if (!b$var %in% names(custom)) code_stop("the %s block `%s`", b$update, b$var)
    cur <- b$var
    note_lines(custom[[b$var]])
    for (l in code_custom(b$var, custom[[b$var]], own_step)) line("%s", l)
  }
  # ---- 使用者加的節點 ----
  for (a in added) {
    cur <- a$name
    note_lines(a$gibbs)
    for (l in code_custom(a$name, a$gibbs, "a node you added (add_node())")) line("%s", l)
  }
  # ---- 目標函數（每個節點都取眾數時）：所有宣告的對數密度加起來，擴充變數已經加總掉 ----
  objective_lines <- character()
  if (all_mode) {
    dens_of <- function(k) {
      d <- cm$ir$decls[[k]]
      type <- cm$families[[k]]$type %||% ""
      owner <- Find(\(b) isTRUE(b$prior_decl == k), plan)
      if (!d$truncated && (type %in% c("logit", "probit", "gauss") || is_ordinal_dist(d$dist)) && !(isTRUE(owner$update == "mh"))) {
        return(sprintf("sum(rep_len(%s, %d))", row_loglik(k, "the objective"), d$n_rows))
      }
      a <- lapply(jaba.ir::ir_dist_args(d), \(e) note(code_strip(cm, k, e)))
      if (isTRUE(owner$update == "mh")) {
        dens <- prior_text(owner)
      } else {
        x <- if (d$target %in% cm$est_vars) {
          if (!identical(as.integer(cm$elem_of_row[[k]]), seq_len(d$n_rows))) code_stop("the rows of `%s` are not its elements in order", d$target)
          d$target
        } else {
          target_text(k)
        }
        dens <- switch(d$dist,
          dnorm = sprintf("dnorm(%s, %s, %s, log = TRUE)", x, a$mean, a$sd),
          dlnorm = sprintf("dlnorm(%s, %s, %s, log = TRUE)", x, a$meanlog, a$sdlog),
          dgamma = sprintf("dgamma(%s, shape = %s, scale = %s, log = TRUE)", x, a$shape, a$scale),
          dinvgamma = sprintf("(dgamma(1 / %s, shape = %s, scale = %s, log = TRUE) - 2 * log(%s))", x, a$shape, a$rate, x),
          code_stop("the density %s of `%s` in the objective", d$dist, d$target))
      }
      if (d$truncated) {
        if (d$dist != "dnorm") code_stop("the truncated %s rows of `%s`", d$dist, d$target)
        helpers <<- union(helpers, "trunc_norm")
        rhs <- as.list(d$rhs)
        lo <- if (is.null(rhs$lower_)) -Inf else code_strip(cm, k, rhs$lower_)
        up <- if (is.null(rhs$upper_)) Inf else code_strip(cm, k, rhs$upper_)
        dens <- sprintf("%s - trunc_norm_logz(%s, %s, %s, %s)", dens, note(lo), note(up), a$mean, a$sd)
      }
      sprintf("sum(rep_len(%s, %d))", dens, d$n_rows)
    }
    terms <- vapply(seq_along(cm$ir$decls), dens_of, "")
    for (ov in names(cm$ordered)) {
      ord <- cm$ordered[[ov]]
      terms <- c(terms, sprintf("sum(ifelse(%s[%s] > %s[%s], 0, -Inf))", ov, code_text(as.integer(ord$hi)), ov, code_text(as.integer(ord$lo))))
    }
    # 加上去的邊：每個因子（from）算一次
    extra <- Filter(\(m) isTRUE(m$added), g$messages %||% list())
    extra <- extra[!duplicated(vapply(extra, \(m) m$from, ""))]
    terms <- c(terms, vapply(extra, \(m) code_added_density(m, plan[[m$to]]$update, note), ""))
    objective_lines <- c(
      "  # the objective: the log posterior density of all nodes (the augmentation variables are summed out)",
      "  log_posterior <- function() {",
      paste0(c("    ", rep("      ", length(terms) - 1)), terms, c(rep(" +", length(terms) - 1), "")),
      "  }")
  }
  # ---- 組起來 ----
  model_lines <- deparse(cm$code %||% quote(NULL))
  head <- c(
    sprintf("# Gibbs sampler written by jaba.cond::cond_code() (jaba.cond %s).", utils::packageVersion("jaba.cond")),
    if (length(mh_blocks) > 0) "# One sweep: the Metropolis blocks, augmentation variables, then every other block from its full conditional." else
      "# One sweep: augmentation variables, then every block from its full conditional.",
    "# cond_draw_pg() and cond_draw_tnorm() are the two samplers R does not have.",
    sprintf("%s <- function(data, n_iter = 2000, n_burn = 1000, init = list()) {", name),
    "  cond_draw_pg <- jaba.cond::cond_draw_pg",
    "  cond_draw_tnorm <- jaba.cond::cond_draw_tnorm",
    "  # sum x by group g into a vector of length n",
    "  sum_by <- function(x, g, n) {",
    "    s <- rowsum(x, rep_len(g, length(x)))",
    "    replace(numeric(n), as.integer(rownames(s)), s[, 1])",
    "  }")
  if (length(mh_blocks) > 0) head <- c(head,
    "  # Metropolis bookkeeping for one block: step sizes, and how often each element was proposed and accepted",
    "  mh_new <- function(n) list(step = rep(0.5, n), accepted = numeric(n), tries = numeric(n), batch_accepted = numeric(n), batch_tries = numeric(n))",
    "  mh_count <- function(m, accept, tried) {",
    "    m$accepted <- m$accepted + accept",
    "    m$tries <- m$tries + tried",
    "    m$batch_accepted <- m$batch_accepted + accept",
    "    m$batch_tries <- m$batch_tries + tried",
    "    m",
    "  }",
    "  # tune the steps: larger where more than 44% of the proposals were accepted, smaller where fewer",
    "  mh_adapt <- function(m) {",
    "    ready <- m$batch_tries >= 20",
    "    m$step[ready] <- m$step[ready] * exp(m$batch_accepted[ready] / m$batch_tries[ready] - 0.44)",
    "    m$batch_accepted[ready] <- 0",
    "    m$batch_tries[ready] <- 0",
    "    m",
    "  }")
  if (aug_mean) head <- c(head,
    "  # the mean of a Polya-Gamma(size, eta) variable",
    "  pg_mean <- function(size, eta) ifelse(abs(eta) < 1e-6, size / 4, size * tanh(eta / 2) / (2 * eta))")
  if (!is.null(rules) && (all_mode || length(rules$changed) > 0)) head[2] <- if (all_mode) {
    "# Rules from cond_rules(): every node takes the mode of the product of its messages (no draws)."
  } else {
    sprintf("# Rules from cond_rules(): %s.", paste(sprintf("%s = %s", rules$nodes$node, rules$nodes$act), collapse = ", "))
  }
  mixed <- !is.null(rules) && !all_mode && any(rules$nodes$act %in% c("mode", "mean"))
  if (mixed) head <- append(head, rules_note, 2)
  if (all_mode) {
    # 沒有抽樣：不需要兩個抽樣器，函數的外形換成 EM（跑到目標函數不再變）
    head <- c(
      sprintf("# EM algorithm written by jaba.cond::cond_code() (jaba.cond %s).", utils::packageVersion("jaba.cond")),
      "# Rules from cond_rules(): the augmentation variables are replaced by their mean and every node takes the mode",
      "# of the product of its messages. One iteration is one pass over the nodes; it does not lower the objective.",
      sprintf("%s <- function(data, max_iter = 5000, tol = 1e-8, init = list()) {", name),
      head[-(1:6)])
  }
  if ("trunc_norm" %in% helpers) head <- c(head,
    "  trunc_norm_logz <- function(lo, hi, m, s) {",
    "    a <- rep_len((lo - m) / s, max(length(lo), length(hi), length(m), length(s)))",
    "    b <- rep_len((hi - m) / s, length(a))",
    "    right <- a > 0",
    "    lp1 <- ifelse(right, pnorm(a, lower.tail = FALSE, log.p = TRUE), pnorm(b, log.p = TRUE))",
    "    lp2 <- ifelse(right, pnorm(b, lower.tail = FALSE, log.p = TRUE), pnorm(a, log.p = TRUE))",
    "    ifelse(b <= a, -Inf, lp1 + log1p(-exp(pmin(lp2 - lp1, 0))))",
    "  }")
  if ("logit" %in% helpers) head <- c(head,
    "  # log density of a binomial row with log-odds eta",
    "  logit_loglik <- function(y, size, eta) lchoose(size, y) + y * eta - size * (pmax(eta, 0) + log1p(exp(-abs(eta))))")
  if ("pcm" %in% helpers) head <- c(head,
    "  # log P(y) in the partial credit model. cut is rows by steps; going from category h to h + 1 adds disc * (eta - cut[, h])",
    "  pcm_loglik <- function(y, eta, cut, disc) {",
    "    steps <- disc * (eta - cut)",
    "    lp <- cbind(0, steps)",
    "    for (h in seq_len(ncol(steps))[-1]) lp[, h + 1] <- lp[, h] + steps[, h]",
    "    top <- apply(lp, 1, max)",
    "    lp[cbind(seq_along(y), y)] - (top + log(rowSums(exp(lp - top))))",
    "  }")
  if ("ordered" %in% helpers) head <- c(head,
    "  # log P(y) in the cumulative model: P(y <= h) = cdf(cut[, h] - eta). cut is rows by steps",
    "  ordered_loglik <- function(y, eta, cut, cdf) {",
    "    z <- cbind(-Inf, cut - eta, Inf)",
    "    a <- z[cbind(seq_along(y), y)]",
    "    b <- z[cbind(seq_along(y), y + 1)]",
    "    right <- a > 0 & b > a   # both ends in the right tail: subtract upper tail probabilities",
    "    lower <- function(q) cdf(q, log.p = TRUE)",
    "    upper <- function(q) cdf(q, lower.tail = FALSE, log.p = TRUE)",
    "    out <- numeric(length(y))",
    "    out[right] <- upper(a[right]) + log1p(-exp(upper(b[right]) - upper(a[right])))",
    "    left <- !right & b > a",
    "    out[left] <- lower(b[left]) + log1p(-exp(lower(a[left]) - lower(b[left])))",
    "    out[!(b > a)] <- -Inf   # cutpoints out of order",
    "    out",
    "  }")
  if (need_climb) head <- c(head,
    "  # one Newton step uphill on a log density, for every element at once (sel: the elements that move, unit: which value",
    "  # of log_target an element belongs to). Slope and curvature come from differences on the free scale u = to_free(x);",
    "  # the step is halved until the density does not go down",
    "  climb <- function(log_target, x, to_free, from_free, sel = rep(TRUE, length(x)), unit = seq_along(x)) {",
    "    u <- to_free(x)",
    "    at <- function(d) {",
    "      u_new <- u",
    "      u_new[sel] <- u[sel] + d",
    "      x_new <- x",
    "      x_new[] <- from_free(u_new)",
    "      log_target(x_new)[unit[sel]]",
    "    }",
    "    h <- 1e-4",
    "    f0 <- at(0)",
    "    up <- at(h)",
    "    down <- at(-h)",
    "    slope <- (up - down) / (2 * h)",
    "    curv <- (up - 2 * f0 + down) / h^2",
    "    d <- ifelse(curv < 0, -slope / curv, sign(slope))",
    "    d[!is.finite(d)] <- 0",
    "    d <- pmax(pmin(d, 2), -2)",
    "    for (half in seq_len(40)) {",
    "      bad <- !(at(d) >= f0)",
    "      bad[is.na(bad)] <- TRUE",
    "      if (!any(bad)) break",
    "      d[bad] <- if (half < 40) d[bad] / 2 else 0",
    "    }",
    "    u[sel] <- u[sel] + d",
    "    x[] <- from_free(u)",
    "    x",
    "  }")
  order <- if (is.null(rules)) code_order(plan, g) else rules$nodes$node
  order <- c(intersect(order, names(chunks)), setdiff(names(chunks), order))
  body <- unlist(chunks[order], use.names = FALSE)
  # 擴充變數排在讀它的節點後面時，第一輪之前先算一次當起始值
  aug_first <- character()
  before_aug <- order[seq_len(max(match("(augment)", order), 1, na.rm = TRUE) - 1)]
  if (any(vapply(before_aug, \(v) v %in% names(plan) && plan[[v]]$update %in% c("normal", "gamma", "invgamma"), logical(1)))) {
    aug_first <- c("", "  # start values of the augmentation variables", sub("^  ", "", chunks[["(augment)"]][chunks[["(augment)"]] != ""]))
  }
  if (length(mh_blocks) > 0) body <- c(body,
    "    # during burn-in, tune the Metropolis steps every 50 sweeps",
    "    if (it <= n_burn && it %% 50 == 0) {",
    sprintf("      mh_%s <- mh_adapt(mh_%s)", names(mh_blocks), names(mh_blocks)),
    "    }", "")
  used_data <- union(used_data, character())
  out <- c(head, "", "  # data", vapply(sort(used_data), \(x) sprintf("  %s <- data$%s", x, x), ""), "", "  # start values")
  for (v in est) out <- c(out, code_start(v, cm$values[[v]], cm$fixed[[v]]))
  for (a in added) out <- c(out, code_start(a$name, a$start))
  n_of <- function(v) length(if (v %in% names(added)) added[[v]]$start else cm$values[[v]])
  est <- c(est, names(added))
  if (length(mh_setup) > 0) out <- c(out, "", mh_setup[-length(mh_setup)])
  out <- c(out, aug_first)
  accept_text <- if (length(mh_blocks) == 0) "" else sprintf(", accept = c(%s)",
    paste(sprintf("%s = sum(mh_%s$accepted) / sum(mh_%s$tries)", names(mh_blocks), names(mh_blocks), names(mh_blocks)), collapse = ", "))
  cols <- unlist(lapply(est, \(v) elem_names(v, n_of(v))))
  names_code <- paste(vapply(est, \(v) if (n_of(v) == 1) sprintf("\"%s\"", v) else sprintf("sprintf(\"%s[%%d]\", seq_len(%d))", v, n_of(v)), ""), collapse = ", ")
  out <- c(out, "",
    sprintf("  draws <- matrix(NA_real_, n_iter, %d, dimnames = list(NULL, c(%s)))", length(cols), names_code),
    "  for (it in seq_len(n_burn + n_iter)) {", body,
    sprintf("    if (it > n_burn) draws[it - n_burn, ] <- c(%s)", paste(est, collapse = ", ")),
    "  }",
    sprintf("  list(draws = draws, values = list(%s)%s)", paste(sprintf("%s = %s", est, est), collapse = ", "), accept_text),
    "}")
  if (all_mode) {
    loop <- which(startsWith(out, "  draws <- matrix("))
    out <- c(out[seq_len(loop - 1)], objective_lines, "",
      "  objective <- log_posterior()",
      "  converged <- FALSE",
      "  for (it in seq_len(max_iter)) {",
      if (code_graph_changed(g)) sprintf("    before <- c(%s)", paste(est, collapse = ", ")), body,
      "    objective <- c(objective, log_posterior())",
      if (code_graph_changed(g)) c(
        "    # the graph was changed, so the objective (of the model as declared) is not what a pass maximises:",
        "    # stop when no value moves by more than tol",
        sprintf("    if (max(abs(c(%s) - before)) < tol) {", paste(est, collapse = ", "))) else c(
        "    # stop when one iteration changes the objective by less than tol",
        "    if (abs(objective[it + 1] - objective[it]) < tol) {"),
      "      converged <- TRUE",
      "      break",
      "    }",
      "  }",
      sprintf("  list(values = list(%s), objective = objective, iterations = it, converged = converged)",
        paste(sprintf("%s = %s", est, est), collapse = ", ")),
      "}")
  }
  out <- unname(out)
  if (!is.null(file)) writeLines(out, file)
  structure(out, class = "jaba_cond_code")
}

#' @export
print.jaba_cond_code <- function(x, ...) {
  cat(x, sep = "\n")
  invisible(x)
}

#' Draw from a truncated normal distribution
#'
#' The sampler the Gibbs steps use for truncated normal conditionals and for
#' the latent response of a probit row. Code written by [cond_code()] calls it.
#'
#' @param mean,sd Mean and standard deviation before truncation.
#' @param lower,upper Bounds (`-Inf` and `Inf` for none).
#' @return A vector as long as `mean`.
#' @export
cond_draw_tnorm <- function(mean, sd = 1, lower = -Inf, upper = Inf) {
  n <- length(mean)
  as.vector(.draw_tnorm(as.numeric(mean), rep_len(as.numeric(sd), n), rep_len(as.numeric(lower), n), rep_len(as.numeric(upper), n)))
}


# ---- ECM ------------------------------------------------------------------------------------
# 一輪：E 步（每個人在每個節點的事後權重），再依序對每個參數區塊做 CM 步（權重固定）。
# 和 cond_ecm(prior = "map", accelerate = FALSE, newton = FALSE, collapse = FALSE) 同樣的步驟

code_ecm <- function(cm, plan, name, n_nodes, g = NULL, rules = NULL) {
  order <- rules$nodes$node
  # 規則：節點取眾數（CM 步），或在邊際事後上抽樣（Metropolis）
  act_of <- function(v) if (is.null(rules)) "mode" else rules$nodes$act[match(v, rules$nodes$node)]
  msg_of <- code_lookup(cm, g)
  custom <- g$custom$ecm %||% list()
  added <- Filter(\(a) !is.null(a$ecm), g$added %||% list())
  setup <- keep_seed(ecm_setup(cm, plan, "map", n_nodes))
  latent <- setup$latent
  if (is.null(latent) || isTRUE(setup$joint) || !is.null(setup$bifactor) || isTRUE(setup$discrete) || isTRUE(setup$prior_varies) ||
    !is.null(setup$unit_elems) || ncol(setup$nodes) != 1 || is.matrix(setup$log_prior_nodes) || is.null(setup$log_prior_nodes)) {
    code_stop("ECM code needs one quadrature() variable with a fixed normal prior")
  }
  est <- setup$params
  if (!is.null(order)) est <- c(intersect(order, est), setdiff(est, order))
  blocks <- plan[est]
  sampler <- any(vapply(est, act_of, "") %in% c("draw", "metropolis"))
  name <- name %||% if (sampler) "marginal_sampler" else "ecm_fit"
  data_names <- ls(cm$input_env)
  reserved <- c(code_reserved, "nodes", "log_w", "W", "q", "w", "omega", "joint", "objective", "e_step", "pg_mean", "max_iter", "tol",
    "top", "log_marginal", "old", "new", "eta", "state", "x", "converged", "mh_one", "i", "eap_sum", "before")
  clash <- intersect(reserved, c(cm$est_vars, data_names, names(added)))
  if (length(clash) > 0) code_stop("the name `%s` is used by the generated code", clash[1])
  used_data <- character()
  note <- function(e, par = FALSE) {
    used_data <<- union(used_data, intersect(all.vars(e), data_names))
    if (par) code_par(e) else code_text(e)
  }
  n_person <- length(cm$values[[latent]])
  Q <- nrow(setup$nodes)
  # 積分變數換成第 q 個節點；回傳式子與每列是哪個人
  at_node <- function(k, e) {
    who <- NULL
    walk <- function(e) {
      if (is.name(e) && as.character(e) == latent) code_stop("`%s` is read without an index", latent)
      if (!is.call(e)) return(e)
      if (identical(e[[1]], as.name("[")) && is.name(e[[2]]) && as.character(e[[2]]) == latent) {
        if (length(e) != 3) code_stop("`%s` is read with more than one index", latent)
        who <<- c(who, list(e[[3]]))
        return(quote(nodes[q]))
      }
      for (i in seq_along(e)[-1]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- walk(e[[i]])
      e
    }
    out <- walk(code_strip(cm, k, e))
    if (length(unique(vapply(who, deparse1, ""))) > 1) code_stop("a row of `%s` reads two elements of `%s`", cm$ir$decls[[k]]$target, latent)
    list(expr = out, who = if (length(who) > 0) who[[1]])
  }
  person_of <- function(k) {
    d <- cm$ir$decls[[k]]
    who <- NULL
    for (e in c(jaba.ir::ir_dist_args(d), list(cm$families[[k]]$eta))) {
      if (is.null(e)) next
      r <- at_node(k, e)
      if (!is.null(r$who)) who <- r$who
    }
    elem <- latent_elem(setup, k)
    got <- tryCatch(rep_len(as.integer(eval(who, eval_env(cm, cm$values))), length(elem)), error = function(e) NULL)
    if (is.null(who) || is.null(got) || anyNA(elem) || !identical(got, as.integer(elem))) {
      code_stop("which element of `%s` a row of `%s` reads", latent, d$target)
    }
    who
  }
  target_text <- function(k) {
    d <- cm$ir$decls[[k]]
    if (!identical(as.integer(cm$elem_of_row[[k]]), seq_len(d$n_rows)) || length(cm$values[[d$target]]) != d$n_rows) {
      code_stop("the rows of `%s` are not its elements in order", d$target)
    }
    used_data <<- union(used_data, intersect(d$target, data_names))
    d$target
  }
  resp_text <- function(k) if (isTRUE(cm$families[[k]]$log_response)) sprintf("log(%s)", target_text(k)) else target_text(k)
  on_latent <- function(k) k %in% setup$weighted_decls
  # 讀到積分變數的宣告，式子裡的積分變數換成第 q 個節點
  ecm_expr <- function(k, e) if (on_latent(k)) at_node(k, e)$expr else code_strip(cm, k, e)
  fn <- character()
  fline <- function(indent, ...) fn <<- c(fn, paste0(strrep(" ", indent), sprintf(...)))
  # ---- E 步與目標函數 ----
  fline(2, "# E step: the log-likelihood of every person at every node, then the posterior weights")
  fline(2, "e_step <- function() {")
  fline(4, "joint <- matrix(log_w, %d, %d, byrow = TRUE)", n_person, Q)
  fline(4, "for (q in seq_len(%d)) {", Q)
  for (ch in setup$latent_children) {
    k <- ch$decl
    fam <- cm$families[[k]]
    y <- target_text(k)
    who <- note(person_of(k))
    if (fam$type == "logit") {
      size <- code_strip(cm, k, fam$size)
      fline(6, "eta <- %s", note(at_node(k, fam$eta)$expr))
      choose <- if (identical(size, 1)) "" else sprintf("lchoose(%s, %s) + ", note(size), y)
      fline(6, "joint[, q] <- joint[, q] + sum_by(%s%s * eta - %s * (pmax(eta, 0) + log1p(exp(-abs(eta)))), %s, %d)", choose, y,
        note(size, TRUE), who, n_person)
    } else if (fam$type == "probit") {
      fline(6, "eta <- %s", note(at_node(k, fam$eta)$expr))
      fline(6, "joint[, q] <- joint[, q] + sum_by(pnorm(ifelse(%s > 0.5, eta, -eta), log.p = TRUE), %s, %d)", y, who, n_person)
    } else if (fam$type == "gauss") {
      extra <- if (fam$log_response) sprintf(" - log(%s)", y) else ""
      fline(6, "joint[, q] <- joint[, q] + sum_by(rep_len(dnorm(%s, %s, %s, log = TRUE)%s, %d), %s, %d)", resp_text(k),
        note(at_node(k, fam$eta)$expr), note(at_node(k, fam$scale)$expr), extra, cm$ir$decls[[k]]$n_rows, who, n_person)
    } else {
      code_stop("the %s rows of `%s` in the E step", fam$type, y)
    }
  }
  fline(4, "}")
  fline(4, "top <- apply(joint, 1, max)")
  fline(4, "log_marginal <- top + log(rowSums(exp(joint - top)))")
  fline(4, "# the objective: marginal log-likelihood plus the log prior of the parameters")
  fline(4, "objective <- sum(log_marginal)")
  need_trunc_norm <- FALSE
  for (k in setup$other_decls) {
    d <- cm$ir$decls[[k]]
    fam <- cm$families[[k]]
    a <- lapply(jaba.ir::ir_dist_args(d), \(e) note(code_strip(cm, k, e)))
    x <- if (d$target %in% cm$est_vars) d$target else target_text(k)
    dens <- switch(d$dist,
      dnorm = sprintf("dnorm(%s, %s, %s, log = TRUE)", x, a$mean, a$sd),
      dgamma = sprintf("dgamma(%s, shape = %s, scale = %s, log = TRUE)", x, a$shape, a$scale),
      dinvgamma = sprintf("(dgamma(1 / %s, shape = %s, scale = %s, log = TRUE) - 2 * log(%s))", x, a$shape, a$rate, x),
      code_stop("the density %s of `%s` in the objective", d$dist, d$target))
    if (d$truncated) {
      if (d$dist != "dnorm") code_stop("the truncated %s prior of `%s`", d$dist, d$target)
      need_trunc_norm <- TRUE
      rhs <- as.list(d$rhs)
      lo <- if (is.null(rhs$lower_)) -Inf else code_strip(cm, k, rhs$lower_)
      up <- if (is.null(rhs$upper_)) Inf else code_strip(cm, k, rhs$upper_)
      dens <- sprintf("%s - trunc_norm_logz(%s, %s, %s, %s)", dens, note(lo), note(up), a$mean, a$sd)
    }
    fline(4, "objective <- objective + sum(rep_len(%s, %d))", dens, d$n_rows)
  }
  for (ov in intersect(names(cm$ordered), est)) {
    ord <- cm$ordered[[ov]]
    fline(4, "objective <- objective + sum(ifelse(%s[%s] > %s[%s], 0, -Inf))", ov, code_text(as.integer(ord$hi)), ov, code_text(as.integer(ord$lo)))
  }
  extra <- Filter(\(m) isTRUE(m$added), g$messages %||% list())
  extra <- extra[!duplicated(vapply(extra, \(m) m$from, ""))]
  for (m in extra) fline(4, "objective <- objective + %s   # added with add_message()", code_added_density(m, plan[[m$to]]$update, note))
  fline(4, "list(objective = objective, weights = exp(joint - log_marginal))")
  fline(2, "}")
  # ---- CM 步 ----
  body <- character()
  line <- function(indent, ...) body <<- c(body, paste0(strrep(" ", 4 + indent), sprintf(...)))
  note_lines <- function(lines) used_data <<- union(used_data, intersect(all.vars(parse(text = lines)), data_names))
  pending <- FALSE
  refresh <- function() {
    # 抽樣的程式裡，取眾數的節點動過以後要重算權重和邊際密度
    if (pending) body <<- c(body[-length(body)], "    state <- e_step()", "")
    pending <<- FALSE
  }
  mh_vars <- character()
  for (b in blocks) {
    v <- b$var
    n <- b$n_elem
    k <- b$prior_decl
    refresh()
    if (v %in% names(custom)) {
      note_lines(custom[[v]])
      if (sampler) line(0, "W <- state$weights")
      for (l in code_custom(v, custom[[v]], "your own step (change_node())")) line(0, "%s", l)
      pending <- sampler
      next
    }
    if (act_of(v) %in% c("draw", "metropolis")) {
      # 加總掉積分變數以後，節點的條件密度就是邊際事後（目標函數）看成這個節點的函數：沒有閉式，用 Metropolis
      mh_vars <- c(mh_vars, v)
      f <- code_free(b$support)
      free <- which(is.na(cm$fixed[[v]] %||% rep(NA, n)))
      line(0, "# %s | rest, with %s summed out: random-walk Metropolis on the marginal posterior%s, one element at a time", v, latent,
        if (is.null(f$scale)) "" else sprintf(" (on the %s scale)", f$scale))
      line(0, "for (i in %s) {", if (length(free) == n) sprintf("seq_len(%d)", n) else code_text(free))
      line(2, "old <- %s[i]", v)
      line(2, "u <- %s", f$to("old"))
      line(2, "u_new <- u + mh_%s$step[i] * rnorm(1)", v)
      line(2, "%s[i] <- %s", v, f$from("u_new"))
      line(2, "new <- e_step()")
      line(2, "ok <- isTRUE(log(runif(1)) < new$objective - state$objective%s)", if (is.null(f$jac)) "" else
        sprintf(" + %s - %s", f$jac("u_new"), f$jac("u")))
      line(2, "if (ok) state <- new else %s[i] <- old", v)
      line(2, "mh_%s <- mh_one(mh_%s, i, ok)", v, v)
      line(0, "}")
      body <- c(body, "")
      next
    }
    if (sampler) line(0, "W <- state$weights")
    pending <- sampler
    if (!identical(as.integer(cm$elem_of_row[[k]]), seq_len(n))) code_stop("the prior of `%s` does not cover its elements in order", v)
    if (k %in% setup$weighted_decls) code_stop("the prior of `%s` reads `%s`", v, latent)
    a <- lapply(jaba.ir::ir_dist_args(cm$ir$decls[[k]]), \(e) code_strip(cm, k, e))
    if (b$update == "normal") {
      if (length(b$mvn_children) > 0) code_stop("the normal block `%s` has a multi_normal child", v)
      line(0, "# CM step for %s: maximize the expected complete-data log posterior, a quadratic in %s", v, v)
      line(0, "prec <- rep_len(1 / %s^2, %d)", note(a$sd, TRUE), n)
      line(0, "num <- rep_len(%s / %s^2, %d)", note(a$mean, TRUE), note(a$sd, TRUE), n)
      for (m in code_added(g, v)) {
        if (latent %in% unlist(lapply(m[c("y", "c1", "c0", "scale", "eta", "scale1", "group")], all.vars))) {
          code_stop("an added message that reads the summed-out `%s`", latent)
        }
        line(0, "# message %s -> %s: added with add_message()", m$from, v)
        for (l in code_render(m, note, note(m$y, TRUE), note(m$y, TRUE))) line(0, "%s", l)
      }
      for (child in b$children) {
        if (code_dropped(g, v, child$decl)) {
          line(0, "# message %s -> %s: dropped (drop_message())", child$target, v)
          next
        }
        m <- msg_of(b, child)
        kc <- m$decl
        # 讀到積分變數的訊息：式子裡的積分變數換成第 q 個節點
        if (on_latent(kc)) for (f in intersect(c("c0", "c1", "scale", "eta", "scale1"), names(m))) m[[f]] <- at_node(kc, m[[f]])$expr
        if (m$family == "probit") code_stop("the probit rows of `%s` under the %s block `%s`", child$target, b$update, v)
        if (m$family == "logit" && !on_latent(kc)) code_stop("the logit rows of `%s` that do not read `%s`", child$target, latent)
        y <- target_text(kc)
        ind <- 0
        line(0, "%s%s", code_edge_label(m), if (on_latent(kc)) sprintf(", averaged over the nodes of %s", latent) else "")
        if (on_latent(kc)) {
          line(0, "for (q in seq_len(%d)) {", Q)
          line(2, "w <- W[%s, q]", note(person_of(kc)))
          ind <- 2
        }
        for (l in code_render(m, note, y, resp_text(kc), w = if (on_latent(kc)) "w")) line(ind, "%s", l)
        if (on_latent(kc)) line(0, "}")
      }
      line(0, "x <- pmin(pmax(num / prec, %s), %s)", code_text(b$support[1]), code_text(b$support[2]))
      line(0, "%s[] <- ifelse(is.finite(x) & prec > 0, x, %s)", v, v)
    } else if (b$update %in% c("gamma", "invgamma")) {
      line(0, "# CM step for %s: the mode of its Gamma-shaped expected log posterior", v)
      line(0, "shape <- rep_len(%s, %d)", note(a$shape), n)
      line(0, "rate <- rep_len(1 / %s, %d)", note(if (b$update == "gamma") a$scale else a$rate, TRUE), n)
      for (m in code_added(g, v)) {
        if (latent %in% unlist(lapply(m[c("y", "c1", "c0", "scale", "eta", "scale1", "group")], all.vars))) {
          code_stop("an added message that reads the summed-out `%s`", latent)
        }
        line(0, "# message %s -> %s: added with add_message()", m$from, v)
        for (l in code_render(m, note, note(m$y, TRUE), note(m$y, TRUE))) line(0, "%s", l)
      }
      for (child in b$children) {
        if (code_dropped(g, v, child$decl)) {
          line(0, "# message %s -> %s: dropped (drop_message())", child$target, v)
          next
        }
        m <- msg_of(b, child)
        kc <- m$decl
        # 讀到積分變數的訊息：式子裡的積分變數換成第 q 個節點
        if (on_latent(kc)) for (f in intersect(c("c0", "c1", "scale", "eta", "scale1"), names(m))) m[[f]] <- at_node(kc, m[[f]])$expr
        if (m$family == "probit") code_stop("the probit rows of `%s` under the %s block `%s`", child$target, b$update, v)
        if (m$family == "logit" && !on_latent(kc)) code_stop("the logit rows of `%s` that do not read `%s`", child$target, latent)
        y <- target_text(kc)
        ind <- 0
        line(0, "%s%s", code_edge_label(m), if (on_latent(kc)) sprintf(", averaged over the nodes of %s", latent) else "")
        if (on_latent(kc)) {
          line(0, "for (q in seq_len(%d)) {", Q)
          line(2, "w <- W[%s, q]", note(person_of(kc)))
          ind <- 2
        }
        for (l in code_render(m, note, y, resp_text(kc), w = if (on_latent(kc)) "w")) line(ind, "%s", l)
        if (on_latent(kc)) line(0, "}")
      }
      line(0, "x <- %s", if (b$update == "gamma") "(shape - 1) / rate" else "rate / (shape + 1)")
      line(0, "%s[] <- ifelse(is.finite(x) & x > 0, x, %s)", v, v)
    } else {
      code_stop("the %s block `%s`", b$update, v)
    }
    for (fv in names(cm$fixed)) {
      hit <- which(!is.na(cm$fixed[[fv]]))
      if (length(hit) > 0) line(0, "%s[%s] <- %s", fv, code_text(hit), code_text(as.numeric(cm$fixed[[fv]][hit])))
    }
    body <- c(body, "")
  }
  refresh()
  for (a in added) {
    note_lines(a$ecm)
    if (sampler) line(0, "W <- state$weights")
    for (l in code_custom(a$name, a$ecm, "a node you added (add_node())")) line(0, "%s", l)
    pending <- sampler
    refresh()
  }
  num17 <- function(x) paste0("c(", paste(format(x, digits = 17), collapse = ", "), ")")
  head <- c(
    sprintf("# ECM algorithm written by jaba.cond::cond_code() (jaba.cond %s).", utils::packageVersion("jaba.cond")),
    sprintf("# %s is summed out on %d Gauss-Hermite nodes. One iteration: the E step gives every person's", latent, Q),
    "# posterior weight on every node; then every parameter block takes one CM step with the weights held fixed.",
    sprintf("%s <- function(data, max_iter = 1000, tol = 1e-6, init = list()) {", name),
    "  # sum x by group g into a vector of length n",
    "  sum_by <- function(x, g, n) {",
    "    s <- rowsum(x, rep_len(g, length(x)))",
    "    replace(numeric(n), as.integer(rownames(s)), s[, 1])",
    "  }",
    "  # the mean of a Polya-Gamma(size, eta) variable",
    "  pg_mean <- function(size, eta) ifelse(abs(eta) < 1e-6, size / 4, size * tanh(eta / 2) / (2 * eta))",
    if (need_trunc_norm) c(
      "  trunc_norm_logz <- function(lo, hi, m, s) {",
      "    a <- rep_len((lo - m) / s, max(length(lo), length(hi), length(m), length(s)))",
      "    b <- rep_len((hi - m) / s, length(a))",
      "    right <- a > 0",
      "    lp1 <- ifelse(right, pnorm(a, lower.tail = FALSE, log.p = TRUE), pnorm(b, log.p = TRUE))",
      "    lp2 <- ifelse(right, pnorm(b, lower.tail = FALSE, log.p = TRUE), pnorm(a, log.p = TRUE))",
      "    ifelse(b <= a, -Inf, lp1 + log1p(-exp(pmin(lp2 - lp1, 0))))",
      "  }"),
    sprintf("  # nodes of %s and the log of their prior weights", latent),
    sprintf("  nodes <- %s", num17(setup$nodes[, 1])),
    sprintf("  log_w <- %s", num17(setup$log_prior_nodes)))
  starts <- character()
  for (v in est) starts <- c(starts, code_start(v, cm$values[[v]], cm$fixed[[v]]))
  for (a in added) starts <- c(starts, code_start(a$name, a$start))
  est <- c(est, names(added))
  if (sampler) {
    n_of <- function(v) length(if (v %in% names(added)) added[[v]]$start else cm$values[[v]])
    cols <- sum(vapply(est, n_of, numeric(1)))
    names_code <- paste(vapply(est, \(v) if (n_of(v) == 1) sprintf("\"%s\"", v) else sprintf("sprintf(\"%s[%%d]\", seq_len(%d))", v, n_of(v)), ""),
      collapse = ", ")
    mixed <- any(vapply(setdiff(est, names(added)), act_of, "") == "mode")
    head <- c(
      sprintf("# Sampler of the marginal posterior written by jaba.cond::cond_code() (jaba.cond %s).", utils::packageVersion("jaba.cond")),
      sprintf("# %s is summed out on %d Gauss-Hermite nodes, so the density of the other nodes is the marginal posterior", latent, Q),
      "# (the objective of the ECM algorithm). It has no closed form: every element moves by random-walk Metropolis.",
      if (mixed) rules_note,
      sprintf("%s <- function(data, n_iter = 2000, n_burn = 1000, init = list()) {", name),
      head[5:length(head)],
      "  # Metropolis bookkeeping for one block: step sizes, and how often each element was proposed and accepted",
      "  mh_new <- function(n) list(step = rep(0.5, n), accepted = numeric(n), tries = numeric(n), batch_accepted = numeric(n), batch_tries = numeric(n))",
      "  mh_one <- function(m, i, ok) {",
      "    m$accepted[i] <- m$accepted[i] + ok",
      "    m$tries[i] <- m$tries[i] + 1",
      "    m$batch_accepted[i] <- m$batch_accepted[i] + ok",
      "    m$batch_tries[i] <- m$batch_tries[i] + 1",
      "    m",
      "  }",
      "  # tune the steps: larger where more than 44% of the proposals were accepted, smaller where fewer",
      "  mh_adapt <- function(m) {",
      "    ready <- m$batch_tries >= 20",
      "    m$step[ready] <- m$step[ready] * exp(m$batch_accepted[ready] / m$batch_tries[ready] - 0.44)",
      "    m$batch_accepted[ready] <- 0",
      "    m$batch_tries[ready] <- 0",
      "    m",
      "  }")
    return(c(head, "", "  # data", vapply(sort(used_data), \(x) sprintf("  %s <- data$%s", x, x), ""), "", "  # start values", starts,
      sprintf("  mh_%s <- mh_new(%d)", mh_vars, vapply(mh_vars, n_of, numeric(1))), "", fn, "",
      "  state <- e_step()",
      sprintf("  draws <- matrix(NA_real_, n_iter, %d, dimnames = list(NULL, c(%s)))", cols, names_code),
      "  eap_sum <- 0",
      "  for (it in seq_len(n_burn + n_iter)) {", body,
      "    # during burn-in, tune the Metropolis steps every 50 sweeps",
      "    if (it <= n_burn && it %% 50 == 0) {",
      sprintf("      mh_%s <- mh_adapt(mh_%s)", mh_vars, mh_vars),
      "    }",
      "    if (it > n_burn) {",
      sprintf("      draws[it - n_burn, ] <- c(%s)", paste(est, collapse = ", ")),
      sprintf("      eap_sum <- eap_sum + as.vector(state$weights %%*%% nodes)   # the posterior mean of %s given these draws", latent),
      "    }",
      "  }",
      sprintf("  list(draws = draws, values = list(%s),", paste(sprintf("%s = %s", est, est), collapse = ", ")),
      sprintf("    accept = c(%s), eap = eap_sum / n_iter)",
        paste(sprintf("%s = sum(mh_%s$accepted) / sum(mh_%s$tries)", mh_vars, mh_vars, mh_vars), collapse = ", ")),
      "}"))
  }
  c(head, "", "  # data", vapply(sort(used_data), \(x) sprintf("  %s <- data$%s", x, x), ""), "", "  # start values", starts, "", fn, "",
    "  state <- e_step()", "  objective <- state$objective", "  converged <- FALSE", "  for (it in seq_len(max_iter)) {",
    "    W <- state$weights",
    if (code_graph_changed(g)) sprintf("    before <- c(%s)", paste(est, collapse = ", ")), body,
    "    new <- e_step()", "    objective <- c(objective, new$objective)", "    old <- state$objective", "    state <- new",
    if (code_graph_changed(g)) c(
      "    # the graph was changed, so the objective (of the model as declared) is not what a pass maximises:",
      "    # stop when no value moves by more than tol",
      sprintf("    if (max(abs(c(%s) - before)) < tol) {", paste(est, collapse = ", "))) else
      "    if (abs(new$objective - old) < tol) {",
    "      converged <- TRUE", "      break", "    }", "  }",
    sprintf("  list(values = list(%s), objective = objective, iterations = it, converged = converged,", paste(sprintf("%s = %s", est, est), collapse = ", ")),
    "    weights = state$weights, eap = as.vector(state$weights %*% nodes))",
    "}")
}

#' The messages of a model
#'
#' The model as a graph for computing: one variable node per block of the
#' plan, one factor node per declaration, and one edge for every declaration
#' that reads a block. Each edge carries a message, what the rows of the
#' declaration say about the block:
#' * `normal`: quadratic in the block, `(prec, num)`, from a row with linear
#'   predictor `c0 + c1 * x[group]`;
#' * `gamma`: `(shape, rate)` for a precision or a variance;
#' * `density`: no closed form, the log density of the rows (Metropolis).
#'
#' [cond_code()] writes both programs from these messages. The Gibbs sampler
#' computes a message at the drawn augmentation variables and draws the block
#' from the product of its messages; the ECM algorithm averages the same
#' message over the nodes of the `quadrature()` variable and takes the mode.
#'
#' @param cm A model from [cond_model()].
#' @param plan A plan from [cond_plan()].
#' @return An object of class `jaba_cond_messages`: `nodes` and `edges` (data
#'   frames) and `messages` (a list, one per edge, with the expressions).
#' @export
cond_messages <- function(cm, plan = cond_plan(cm)) {
  messages <- list()
  for (b in plan) {
    messages[[length(messages) + 1]] <- list(from = "prior", to = b$var, decl = b$prior_decl, kind = "prior")
    for (child in b$children) {
      m <- if (b$update %in% c("normal", "gamma", "invgamma")) tryCatch(code_message(cm, b, child), error = function(e) NULL)
      if (is.null(m)) {
        m <- list(from = child$target, to = b$var, decl = child$decl, family = cm$families[[child$decl]]$type,
          rows = cm$ir$decls[[child$decl]]$n_rows, n = b$n_elem, kind = "density")
      }
      messages[[length(messages) + 1]] <- m
    }
  }
  graph_tables(structure(list(cm = cm, plan = plan, messages = messages, custom = list(gibbs = list(), ecm = list()), added = list()),
    class = "jaba_cond_messages"))
}

# 節點表與邊表（給人看的），從 messages、custom、added 重算
graph_tables <- function(g) {
  cm <- g$cm
  txt <- function(e) if (is.null(e)) "" else code_text(e)
  own <- function(v) paste(c(if (v %in% names(g$custom$gibbs)) "gibbs", if (v %in% names(g$custom$ecm)) "ecm"), collapse = ", ")
  rows <- lapply(g$messages, \(m) {
    state <- if (isTRUE(m$dropped)) "dropped" else if (isTRUE(m$added)) "added" else if (isTRUE(m$changed)) "yes" else ""
    if (isTRUE(m$added)) {
      return(data.frame(from = sprintf("%s (added)", m$from), to = m$to, kind = m$kind, rows = m$rows, group = txt(m$group),
        c1 = txt(m$c1 %||% m$scale1 %||% m$density), c0 = txt(m$c0 %||% m$eta), changed = state))
    }
    d <- cm$ir$decls[[m$decl]]
    if (m$kind == "prior") {
      return(data.frame(from = sprintf("prior %s", sub("^d", "", d$dist)), to = m$to, kind = g$plan[[m$to]]$update, rows = d$n_rows,
        group = "", c1 = "", c0 = "", changed = ""))
    }
    data.frame(from = sprintf("%s (%s)", m$from, if (m$family == "general") d$dist else m$family), to = m$to, kind = m$kind, rows = m$rows,
      group = txt(m$group), c1 = txt(m$c1 %||% m$scale1 %||% m$density), c0 = txt(m$c0 %||% m$eta), changed = state)
  })
  plan <- g$plan
  g$nodes <- rbind(
    data.frame(node = names(plan), elements = vapply(plan, \(b) b$n_elem, numeric(1)), update = vapply(plan, `[[`, "", "update"),
      messages = vapply(plan, \(b) length(b$children) + 1, numeric(1)), own_step = vapply(names(plan), own, ""), row.names = NULL),
    do.call(rbind, lapply(g$added, \(a) data.frame(node = a$name, elements = length(a$start), update = "added", messages = 0,
      own_step = paste(c(if (!is.null(a$gibbs)) "gibbs", if (!is.null(a$ecm)) "ecm"), collapse = ", ")))))
  g$edges <- do.call(rbind, rows)
  g
}

# 使用者給的式子：字串或 quote() 都可以
graph_expr <- function(x) {
  if (is.character(x)) x <- parse(text = x)[[1]]
  if (!(is.language(x) || is.numeric(x))) stop("jaba.cond: give an expression as text or with quote()", call. = FALSE)
  x
}

graph_lines <- function(x, what) {
  if (is.null(x)) return(NULL)
  if (!is.character(x)) stop(sprintf("jaba.cond: `%s` must be R code as text, one line per element", what), call. = FALSE)
  x <- unlist(strsplit(x, "\n", fixed = TRUE))
  tryCatch(parse(text = x), error = function(e) stop(sprintf("jaba.cond: the code in `%s` does not parse: %s", what, conditionMessage(e)),
    call. = FALSE))
  x
}

#' Change the graph a program is written from
#'
#' `g <- cond_messages(cm)` is the graph; `cond_code(g, "gibbs")` or
#' `cond_code(g, "ecm")` writes the program from it. These functions change
#' the graph first.
#'
#' * `set_message()` changes the expressions of one edge. A normal message
#'   has `c1`, `c0` (the row's linear predictor is `c0 + c1 * x[group]`),
#'   `group`, and `scale` (normal rows) or `size` (logit rows). A gamma
#'   message has `scale1` (the row scale when the node is 1), `eta` (the row
#'   mean) and `group`. Both programs use the changed message. Only this edge
#'   changes: when the change stands for a different model, change the other
#'   edges of the same declaration too.
#' * `change_node()` replaces the update of one node with your own R code: lines
#'   that assign the node. The code can use every node and data variable by
#'   name, and in ECM code `W` (persons by nodes weights) and `nodes`. This
#'   also works for nodes [cond_code()] cannot write itself.
#' * `add_node()` adds a node that is not in the model, with a start value
#'   and the code that updates it, run at the end of each sweep (or of each
#'   round of CM steps). It is returned with the other nodes. To make other
#'   nodes read it, change their messages or steps.
#'
#' * `drop_message()` removes an edge: the node no longer reads those rows.
#' * `add_message()` adds an edge: new rows with response `y` that the node
#'   `to` reads. `from` is a label for the new factor. For a normal node give
#'   `scale` (and `c1`, `c0`, `group` when they are not 1, 0 and one row per
#'   element): the rows are `y ~ N(c0 + c1 * x[group], scale)`. For a
#'   precision or variance node give `eta`, the row mean (and `scale1`,
#'   `group`). For a node without a closed form give `density`, the log
#'   density of every row, with `group` and `rows`. With `add_node()` this
#'   puts a new level into the graph: a node, and the rows other nodes read
#'   from it.
#'
#' A message of kind `density` (a node without a closed form) has `density`,
#' the log density of every row, and `group`, the element (or the unit) of
#' the node each row belongs to; `set_message()` changes them.
#'
#' The objective of the EM and ECM programs is the model as declared plus the
#' factors added with `add_message()`. After `set_message()`,
#' `drop_message()` or `change_node()` that is no longer what a pass
#' maximises, so those programs stop when no value moves by more than `tol`.
#'
#' @param g A graph from [cond_messages()].
#' @param from,to The edge: the variable a declaration defines, and the node
#'   that reads it.
#' @param ... Named expressions, as text or with `quote()`.
#' @param node,name The node.
#' @param gibbs,ecm R code as text (one line per element): `gibbs` for
#'   programs that draw, `ecm` for programs that take modes (ECM, and EM
#'   from the `"em"` rules). `NULL` keeps the built-in update
#'   (`change_node()`) or leaves the node out of that program (`add_node()`).
#' @param start The start value of the new node.
#' @return The changed graph.
#' @export
set_message <- function(g, from, to, ...) {
  stopifnot(inherits(g, "jaba_cond_messages"))
  new <- list(...)
  hit <- which(vapply(g$messages, \(m) identical(m$from, from) && identical(m$to, to), logical(1)))
  if (length(hit) != 1) stop(sprintf("jaba.cond: %s edge from `%s` to `%s`", if (length(hit) == 0) "there is no" else "more than one", from, to),
    call. = FALSE)
  m <- g$messages[[hit]]
  if (m$kind == "prior") stop(sprintf("jaba.cond: the prior of `%s` cannot be changed here; change the node with change_node()", to), call. = FALSE)
  ok <- if (m$kind == "density") {
    c("density", "group")
  } else if (m$kind == "gamma") {
    c("scale1", "eta", "group")
  } else {
    c("c1", "c0", "group", if (isTRUE(m$added)) "y", if (m$family == "logit") "size", if (m$family == "gauss") "scale")
  }
  bad <- setdiff(names(new), ok)
  if (length(new) == 0 || is.null(names(new)) || length(bad) > 0) {
    stop(sprintf("jaba.cond: this %s message has %s", m$kind, paste(ok, collapse = ", ")), call. = FALSE)
  }
  for (f in names(new)) m[[f]] <- graph_expr(new[[f]])
  m$changed <- TRUE
  g$messages[[hit]] <- m
  graph_tables(g)
}

#' @rdname set_message
#' @export
drop_message <- function(g, from, to) {
  stopifnot(inherits(g, "jaba_cond_messages"))
  hit <- which(vapply(g$messages, \(m) identical(m$from, from) && identical(m$to, to), logical(1)))
  if (length(hit) != 1) stop(sprintf("jaba.cond: %s edge from `%s` to `%s`", if (length(hit) == 0) "there is no" else "more than one", from, to),
    call. = FALSE)
  if (g$messages[[hit]]$kind == "prior") stop(sprintf("jaba.cond: the prior of `%s` cannot be dropped", to), call. = FALSE)
  if (isTRUE(g$messages[[hit]]$added)) g$messages[[hit]] <- NULL else g$messages[[hit]]$dropped <- TRUE
  graph_tables(g)
}

#' @rdname set_message
#' @param y For `add_message()`: the response of the new rows, a node or data
#'   (not needed for a `density` message).
#' @param rows For `add_message()`: the number of rows, when it cannot be
#'   found from `y`.
#' @export
add_message <- function(g, from, to, y = NULL, ..., rows = NULL) {
  stopifnot(inherits(g, "jaba_cond_messages"))
  if (!to %in% names(g$plan)) stop(sprintf("jaba.cond: there is no node `%s`", to), call. = FALSE)
  if (any(vapply(g$messages, \(m) identical(m$from, from) && identical(m$to, to), logical(1)))) {
    stop(sprintf("jaba.cond: there is already an edge from `%s` to `%s`; change it with set_message()", from, to), call. = FALSE)
  }
  b <- g$plan[[to]]
  new <- lapply(list(...), graph_expr)
  kind <- if (b$update == "normal") "normal" else if (b$update %in% c("gamma", "invgamma")) "gamma" else "density"
  need <- switch(kind, normal = "scale", gamma = "eta", density = c("density", "group"))
  ok <- switch(kind, normal = c("c1", "c0", "group", "scale"), gamma = c("scale1", "eta", "group"), density = c("density", "group"))
  if (length(setdiff(names(new), ok)) > 0 || !all(need %in% names(new)) || (length(new) > 0 && is.null(names(new)))) {
    stop(sprintf("jaba.cond: a %s message to `%s` has %s; give at least %s", kind, to, paste(ok, collapse = ", "), paste(need, collapse = ", ")),
      call. = FALSE)
  }
  m <- c(list(from = from, to = to, decl = NA_integer_, family = if (kind == "density") "general" else "gauss", kind = kind, n = b$n_elem,
    added = TRUE), new)
  if (kind != "density") {
    if (is.null(y)) stop("jaba.cond: give `y`, the response of the new rows", call. = FALSE)
    m$y <- graph_expr(y)
    env <- c(g$cm$values, as.list(g$cm$input_env), lapply(g$added, \(a) a$start))
    rows <- rows %||% tryCatch(length(eval(m$y, env, baseenv())), error = function(e) NULL)
  }
  if (is.null(rows)) stop("jaba.cond: give `rows`, the number of rows of the new message", call. = FALSE)
  # 一個值的 y（例如新加的節點）：節點的每個元素各有一列讀它
  if (kind != "density" && rows == 1 && b$n_elem > 1 && is.null(m$group)) rows <- b$n_elem
  m$rows <- rows
  if (kind == "normal") {
    m$c1 <- m$c1 %||% 1
    m$c0 <- m$c0 %||% 0
  }
  if (kind == "gamma") m$scale1 <- m$scale1 %||% 1
  # 沒給 group：節點只有一個元素時每一列都讀它，列數等於元素數時一列對一個元素
  if (is.null(m$group)) {
    m$group <- if (b$n_elem == 1) 1 else if (rows == b$n_elem) call("seq_len", as.numeric(rows)) else
      stop("jaba.cond: give `group`, the element of the node each row reads", call. = FALSE)
  }
  g$messages[[length(g$messages) + 1]] <- m
  graph_tables(g)
}

#' @rdname set_message
#' @export
change_node <- function(g, node, gibbs = NULL, ecm = NULL) {
  stopifnot(inherits(g, "jaba_cond_messages"))
  if (!node %in% names(g$plan)) stop(sprintf("jaba.cond: there is no node `%s`; add_node() adds one", node), call. = FALSE)
  g$custom$gibbs[[node]] <- graph_lines(gibbs, "gibbs")
  g$custom$ecm[[node]] <- graph_lines(ecm, "ecm")
  graph_tables(g)
}

#' @rdname set_message
#' @export
add_node <- function(g, name, start, gibbs = NULL, ecm = NULL) {
  stopifnot(inherits(g, "jaba_cond_messages"))
  if (!identical(make.names(name), name)) stop(sprintf("jaba.cond: `%s` is not a valid name", name), call. = FALSE)
  if (name %in% c(names(g$plan), ls(g$cm$input_env), names(g$cm$values))) stop(sprintf("jaba.cond: the name `%s` is already used", name), call. = FALSE)
  if (!is.numeric(start)) stop("jaba.cond: `start` must be numeric", call. = FALSE)
  if (is.null(gibbs) && is.null(ecm)) stop("jaba.cond: give the code that updates the node (`gibbs`, `ecm` or both)", call. = FALSE)
  g$added[[name]] <- list(name = name, start = start, gibbs = graph_lines(gibbs, "gibbs"), ecm = graph_lines(ecm, "ecm"))
  graph_tables(g)
}

#' @export
print.jaba_cond_messages <- function(x, ...) {
  cat("jaba.cond messages: one variable node per block, one edge per declaration that reads it\n\nnodes\n")
  print(if (any(x$nodes$own_step != "")) x$nodes else x$nodes[names(x$nodes) != "own_step"], row.names = FALSE, right = FALSE)
  cat("\nedges (for gamma messages c1 is the row scale at 1 and c0 the row mean)\n")
  print(if (any(x$edges$changed != "")) x$edges else x$edges[names(x$edges) != "changed"], row.names = FALSE, right = FALSE)
  invisible(x)
}


#' The rules of an algorithm on the graph
#'
#' An algorithm is one rule per node of the graph from [cond_messages()]:
#' what the node does with the product of the messages it receives.
#' * `draw`: draw from it (`metropolis` when the messages have no closed form);
#' * `mode`: take its mode;
#' * `sum out`: put the node on a grid and weight every grid point by it. The
#'   other nodes then receive their messages averaged over the grid.
#'
#' The node `(augment)` stands for the augmentation variables (Pólya–Gamma,
#' latent probit response): `draw` them, or replace them by their `mean`.
#'
#' Four sets of rules are built in:
#' * `"gibbs"`: every node draws. The Gibbs sampler.
#' * `"em"`: augmentation at its mean, every node takes the mode. EM for the
#'   joint posterior mode of all nodes.
#' * `"ecm"`: the `quadrature()` node is summed out, every other node takes
#'   the mode. ECM for the marginal posterior mode.
#' * `"marginal"`: the `quadrature()` node is summed out, every other node
#'   draws. A sampler of the marginal posterior, the distribution whose mode
#'   `"ecm"` finds. With the node summed out no conditional has a closed
#'   form, so every element moves by random-walk Metropolis on the marginal
#'   posterior; one move costs one pass over the grid. [cond_gibbs()] with
#'   `collapse = TRUE` samples the same distribution faster, with a joint
#'   proposal.
#'
#' `set_rule()` changes the rule of one node, for example a sampler in which
#' one block is held at its conditional mode. [cond_code()] writes the
#' program the rules describe. With `"gibbs"` and `"ecm"` it is the program
#' `cond_code(g, "gibbs")` and `cond_code(g, "ecm")` write.
#'
#' The rows of the table are the order of one pass. `set_order()` changes
#' it.
#'
#' What the program looks like depends on the rules:
#' * some node draws: a sampler, `function(data, n_iter, n_burn, init)`,
#'   which returns `draws`;
#' * every node takes the mode (and the augmentation its mean): EM,
#'   `function(data, max_iter, tol, init)`. It stops when one iteration
#'   changes the objective, the log posterior density of all nodes, by less
#'   than `tol`, and returns `values`, `objective` (one value per iteration),
#'   `iterations` and `converged`. This program does not need jaba.cond;
#' * a node is summed out and no node draws: ECM, the same arguments and
#'   results as EM, with `weights` and `eap` of the summed-out node;
#' * a node is summed out and other nodes draw: a sampler of the marginal
#'   posterior, which also returns `accept` and `eap`.
#'
#' A node whose messages have no closed form (`metropolis`) takes its mode by
#' Newton steps on its log conditional density, with slope and curvature
#' from differences; a step is kept only if the density does not go down.
#'
#' Two things are checked when the code is written:
#' * With a summed-out node the augmentation variables only appear inside
#'   the messages averaged over the grid, at their mean: `(augment)` cannot
#'   draw. Only a `quadrature()` variable can be summed out.
#' * A node without a closed form works with the rows themselves, not with
#'   the augmentation variables. After it, `(augment)` must come before any
#'   node that reads the augmentation variables. Otherwise the sampler would
#'   not keep the posterior and the EM objective could go down.
#'
#' A mix of `draw` and `mode` is written as asked, with a warning in its
#' first lines: it runs like a sampler but its draws are not a sample from
#' the posterior. For example with the item parameters at `mode` and the
#' person parameters at `draw` (stochastic EM) the path of the item
#' parameters moves around the marginal mode with less spread than the
#' posterior has.
#'
#' [cond_fit()] runs rules. [cond_gibbs()] and [cond_ecm()] also take a graph
#' or rules in place of the model.
#'
#' @param g A graph from [cond_messages()].
#' @param method The built-in set of rules to start from.
#' @param r Rules from `cond_rules()`.
#' @param node A node, or `"(augment)"`.
#' @param act `"draw"`, `"mode"` or, for a `quadrature()` variable,
#'   `"sum out"`; for `"(augment)"`, `"draw"` or `"mean"`.
#' @return An object of class `jaba_cond_rules`.
#' @export
cond_rules <- function(g, method = c("gibbs", "em", "ecm", "marginal")) {
  if (inherits(g, "jaba_cond")) g <- cond_messages(g)
  stopifnot(inherits(g, "jaba_cond_messages"))
  method <- match.arg(method)
  plan <- g$plan
  closed <- vapply(plan, \(b) b$update %in% c("normal", "gamma", "invgamma"), logical(1))
  latent <- g$cm$latent$quadrature
  if (method %in% c("ecm", "marginal") && is.null(latent)) {
    stop(sprintf("jaba.cond: the \"%s\" rules need a quadrature() variable to sum out", method), call. = FALSE)
  }
  # 列的順序就是一輪裡的順序。"ecm" 照計畫的順序（CM 步的順序），其他照抽樣器的預設順序
  nodes <- if (method %in% c("ecm", "marginal")) c(if (length(augmented_decls(plan)) > 0) "(augment)", names(plan), names(g$added)) else code_order(plan, g)
  act <- vapply(nodes, \(v) {
    if (v == "(augment)") return(if (method == "gibbs") "draw" else "mean")
    if (v %in% names(g$added)) return("own step")
    if (method == "gibbs") return(if (closed[[v]]) "draw" else "metropolis")
    if (v %in% latent && method != "em") return("sum out")
    if (method == "marginal") "draw" else "mode"
  }, "")
  r <- structure(list(graph = g, method = method, nodes = data.frame(node = nodes, messages = "", act = unname(act)), changed = character()),
    class = "jaba_cond_rules")
  rules_messages(r)
}

# 每個節點收到的訊息是在哪裡算的（顯示用）
rules_messages <- function(r) {
  act <- r$nodes$act
  summed <- r$nodes$node[act == "sum out"]
  # 抽樣的寫法看有沒有閉式：有節點被加總掉時，剩下的條件密度（邊際事後）都沒有閉式
  closed <- vapply(r$nodes$node, \(v) v %in% names(r$graph$plan) && r$graph$plan[[v]]$update %in% c("normal", "gamma", "invgamma"), logical(1))
  drawing <- act %in% c("draw", "metropolis") & r$nodes$node != "(augment)"
  r$nodes$act[drawing] <- ifelse(closed[drawing] & length(summed) == 0, "draw", "metropolis")
  act <- r$nodes$act
  r$nodes$messages <- if (length(summed) > 0) {
    ifelse(r$nodes$node %in% c(summed, "(augment)"), "at every grid point", ifelse(drawing, "summed over the grid", "averaged over the grid"))
  } else if (any(act %in% c("draw", "metropolis"))) {
    "at the current draws"
  } else {
    "at the current values"
  }
  r$nodes$messages[act == "own step"] <- ""
  rownames(r$nodes) <- NULL
  r
}

# 規則寫得出程式嗎。兩件事：
# 1. 有節點被加總掉時，其他節點收到的是對格點平均的訊息（期望的對數密度），只能取眾數，擴充變數只能取平均。
# 2. 沒有閉式的節點用的是資料列本身的密度（擴充變數已經加總掉）。它動過以後，擴充變數要先更新，
#    讀擴充變數的節點才能用：否則抽樣器的平穩分配不是事後分配，EM 的目標函數也可能下降。
rules_check <- function(r) {
  tab <- r$nodes
  plan <- r$graph$plan
  if (any(tab$act == "sum out")) {
    if (identical(tab$act[match("(augment)", tab$node)], "draw")) {
      stop(paste0("jaba.cond: with a summed-out node the augmentation variables cannot be drawn: they only appear inside the messages ",
        "averaged over the grid, at their mean. Give `(augment)` the rule \"mean\""), call. = FALSE)
    }
    return(invisible(r))
  }
  if (!"(augment)" %in% tab$node) return(invisible(r))
  is_mh <- function(v) v %in% names(plan) && plan[[v]]$update == "mh" && !v %in% names(r$graph$custom$gibbs)
  reads_aug <- function(v) v %in% names(plan) && plan[[v]]$update %in% c("normal", "gamma", "invgamma") &&
    any(vapply(plan[[v]]$children, \(ch) ch$decl %in% augmented_decls(plan), logical(1)))
  n <- nrow(tab)
  for (i in which(vapply(tab$node, is_mh, logical(1)))) {
    for (j in seq_len(n - 1)) {
      v <- tab$node[(i + j - 1) %% n + 1]
      if (v == "(augment)") break
      if (reads_aug(v)) {
        stop(sprintf(paste0("jaba.cond: `%s` comes after `%s` without `(augment)` in between. `%s` has no closed form and works with ",
          "the rows themselves, so the augmentation variables are out of date after it: put `(augment)` before `%s` (set_order())"),
          v, tab$node[i], tab$node[i], v), call. = FALSE)
      }
    }
  }
  invisible(r)
}

#' @rdname cond_rules
#' @export
set_rule <- function(r, node, act) {
  stopifnot(inherits(r, "jaba_cond_rules"))
  i <- match(node, r$nodes$node)
  if (is.na(i)) stop(sprintf("jaba.cond: there is no node `%s`", node), call. = FALSE)
  if (r$nodes$act[i] == "own step") stop(sprintf("jaba.cond: `%s` runs your own step (add_node()); it has no rule to change", node), call. = FALSE)
  latent <- r$graph$cm$latent$quadrature
  ok <- if (node == "(augment)") c("draw", "mean") else c("draw", "mode", if (node %in% latent) "sum out")
  if (!act %in% ok) {
    if (act == "sum out") stop(sprintf("jaba.cond: `%s` cannot be summed out: declare it with quadrature() in the model", node), call. = FALSE)
    stop(sprintf("jaba.cond: the rule of `%s` is one of: %s", node, paste(ok, collapse = ", ")), call. = FALSE)
  }
  r$nodes$act[i] <- act
  r$changed <- union(r$changed, node)
  rules_messages(r)
}

#' @rdname cond_rules
#' @param order The nodes in the order of one pass (all of them, or the ones
#'   to move to the front).
#' @export
set_order <- function(r, order) {
  stopifnot(inherits(r, "jaba_cond_rules"))
  bad <- setdiff(order, r$nodes$node)
  if (length(bad) > 0 || anyDuplicated(order)) {
    stop(sprintf("jaba.cond: `order` must name nodes once each; the nodes are: %s", paste(r$nodes$node, collapse = ", ")), call. = FALSE)
  }
  r$nodes <- r$nodes[match(c(order, setdiff(r$nodes$node, order)), r$nodes$node), ]
  r$changed <- union(r$changed, "(order)")
  rules_check(rules_messages(r))
  rules_messages(r)
}

# 規則是哪一種程式："sampler"（有節點在抽樣）、"em"（都取眾數）、"ecm"（有節點被加總掉）
rules_kind <- function(r) {
  act <- r$nodes$act
  if (any(act %in% c("draw", "metropolis"))) return("sampler")
  if (any(act == "sum out")) "ecm" else "em"
}

# 抽樣和取眾數混在一起的規則：寫在產生的程式開頭，print() 也顯示
rules_note <- c(
  "# Some nodes draw and others take a mode or a mean: the program runs like a sampler, but its draws are not a sample",
  "# from the posterior (their spread is too small). Do not read standard deviations or intervals off them.")

#' @export
print.jaba_cond_rules <- function(x, ...) {
  cat(sprintf("jaba.cond rules (%s%s): what each node does with the product of its messages\n", x$method,
    if (length(x$changed) > 0) sprintf(", changed: %s", paste(x$changed, collapse = ", ")) else ""))
  print(x$nodes, row.names = FALSE, right = FALSE)
  kind <- rules_kind(x)
  summed <- any(x$nodes$act == "sum out")
  mixed <- kind == "sampler" && any(x$nodes$act[x$nodes$node != "(augment)" | !summed] %in% c("mode", "mean"))
  cat(if (mixed) {
    "A mix of draw and mode: runs like a sampler, but the draws are not a sample from the posterior.\n"
  } else {
    switch(kind, sampler = if (summed) "One pass is one sweep of a sampler of the marginal posterior (the summed-out node integrated out).\n" else
      "One pass top to bottom is one sweep of a sampler of the posterior.\n",
      em = "One pass top to bottom is one EM iteration for the joint posterior mode of all nodes.\n",
      ecm = "One pass is one ECM iteration for the posterior mode with the summed-out node integrated out.\n")
  })
  invisible(x)
}

# 跑圖或規則寫出來的程式。cond_gibbs(g)、cond_ecm(g)、cond_fit(r) 共用。
# want："gibbs"（要是抽樣器）、"ecm"（要是找眾數的程式）或 NULL（規則是什麼就跑什麼）
graph_fit <- function(x, want = NULL, n_iter = NULL, n_burn = NULL, init = list(), tol = NULL, n_nodes = NULL) {
  r <- if (inherits(x, "jaba_cond_rules")) {
    x
  } else if (identical(want, "gibbs")) {
    cond_rules(x, "gibbs")
  } else {
    cond_rules(x, if (is.null(x$cm$latent$quadrature)) "em" else "ecm")
  }
  kind <- rules_kind(r)
  if (identical(want, "gibbs") && kind != "sampler") {
    stop("jaba.cond: these rules do not draw, so they are not for cond_gibbs(): use cond_ecm() or cond_fit()", call. = FALSE)
  }
  if (identical(want, "ecm") && kind == "sampler") {
    stop("jaba.cond: these rules draw, so they are not for cond_ecm(): use cond_gibbs() or cond_fit()", call. = FALSE)
  }
  cm <- r$graph$cm
  code <- cond_code(r, n_nodes = n_nodes)
  dsl_env <- new.env(parent = globalenv())
  for (fn_nm in ls(cond_fun_env())) assign(fn_nm, get(fn_nm, envir = cond_fun_env()), envir = dsl_env)
  run <- eval(parse(text = code), envir = new.env(parent = dsl_env))
  data <- as.list(cm$input_env)
  init <- as.list(init)
  if (kind == "sampler") {
    out <- run(data, n_iter = n_iter %||% 2000, n_burn = n_burn %||% 1000, init = init)
    out <- c(list(draws = out$draws, accept = out$accept %||% numeric(), values = out$values, plan = r$graph$plan),
      if (!is.null(out$eap)) list(eap = out$eap))
  } else {
    out <- run(data, max_iter = n_iter %||% if (kind == "em") 5000 else 1000, tol = tol %||% 1e-8, init = init)
    out$prior <- "map"
  }
  c(out, list(rules = r, code = code))
}

# 圖沒改過、規則是內建的，而且正好是套件引擎做的事時，回傳圖（交給引擎）；否則 NULL（跑寫出來的程式）
# want："gibbs" 或 "ecm"
graph_engine <- function(x, want) {
  r <- if (inherits(x, "jaba_cond_rules")) x else NULL
  g <- if (is.null(r)) x else r$graph
  edited <- length(g$added) > 0 || length(g$custom$gibbs) > 0 || length(g$custom$ecm) > 0 ||
    any(vapply(g$messages, \(m) isTRUE(m$changed) || isTRUE(m$dropped) || isTRUE(m$added), logical(1)))
  if (edited) return(NULL)
  if (is.null(r)) return(g)
  if (length(r$changed) > 0) return(NULL)
  latent <- g$cm$latent$quadrature
  same <- switch(r$method, gibbs = want == "gibbs", ecm = want == "ecm", em = want == "ecm" && is.null(latent), FALSE)
  if (same) g else NULL
}
