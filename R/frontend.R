# 簡易介面：jaba(code, data, latent = ...) 不必分 data／constants、不必給 inits、不必指定各層
# 只在使用者沒有自己給 fixed／random／sr／marginalize 時啟用（舊的寫法完全不變）

# BUGS 碼裡出現在 `~` 左邊的變數名稱
lhs_names <- function(code) {
  out <- character()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("~"))) {
      out <<- c(out, all.vars(e[[2]])[1])
      return(invisible())
    }
    for (a in as.list(e)[-1]) walk(a)
  }
  walk(code)
  unique(out)
}

# 一個 data（list 或 data.frame）拆成 nimble 的 data 與 constants：
# 出現在 `~` 左邊的是資料，其他（人數、題數、共變數、索引）是常數。因子轉成整數代碼
split_inputs <- function(code, data, constants) {
  if (is.data.frame(data)) data <- as.list(data)
  if (!is.list(data)) stop("jaba: `data` must be a list or a data frame", call. = FALSE)
  if (length(data) > 0 && (is.null(names(data)) || any(names(data) == ""))) {
    stop("jaba: every element of `data` needs a name", call. = FALSE)
  }
  data <- lapply(data, \(x) {
    if (is.factor(x)) return(as.integer(x))
    if (is.data.frame(x)) return(as.matrix(x))
    x
  })
  chr <- names(data)[vapply(data, is.character, logical(1))]
  if (length(chr) > 0) {
    stop(sprintf("jaba: `%s` is text; BUGS needs numbers. Convert it with as.integer(factor(...))", chr[1]),
      call. = FALSE)
  }
  lhs <- lhs_names(code)
  move <- setdiff(names(data), lhs)
  constants <- utils::modifyList(data[move], constants)
  list(data = data[setdiff(names(data), move)], constants = constants)
}

# 有先驗、影響資料、但不是（全部）觀測到的變數
unknown_vars <- function(m, data_names) {
  stoch_nodes <- m$getNodeNames(stochOnly = TRUE, includeData = FALSE)
  vars <- unique(sub("\\[.*$", "", stoch_nodes))
  vars <- vars[!startsWith(vars, "lifted_")]
  # downstream：經過其他未知量也算（例如 tau → u → y），超參數才不會漏掉
  affects <- vapply(vars, \(v) length(m$getDependencies(v, dataOnly = TRUE, downstream = TRUE)) > 0, logical(1))
  vars[affects]
}

stoch_unobserved <- function(m, v) {
  nd <- m$expandNodeNames(v)
  nd[m$isStoch(nd) & !m$isData(nd)]
}

discrete_latent_dists <- c("dcat", "dbern")

# 自動分層。回傳 fixed、random、sr、marginalize、log_par、pd_par、sr_adaptive 與說明用的 auto
auto_layers <- function(m, data_names, latent, bayes, sr_points = 10) {
  unknown <- unknown_vars(m, data_names)
  bad <- setdiff(latent, m$getVarNames(includeLogProb = FALSE))
  if (length(bad) > 0) {
    stop(sprintf("jaba: `latent` names %s, which is not a variable of the BUGS code", paste(bad, collapse = ", ")),
      call. = FALSE)
  }
  why <- setNames(rep("you named it in `latent`", length(latent)), latent)
  for (v in setdiff(unknown, latent)) {
    nodes <- stoch_unobserved(m, v)
    dists <- unique(vapply(nodes, m$getDistribution, character(1)))
    par_nodes <- m$getParents(nodes, stochOnly = TRUE)
    par_nodes <- par_nodes[!m$isData(par_nodes)]
    if (v %in% data_names) {
      why[[v]] <- "its missing values are integrated out"
    } else if (length(par_nodes) > 0) {
      why[[v]] <- sprintf("its distribution depends on unknown %s", paste(unique(sub("\\[.*$", "", par_nodes)),
        collapse = ", "))
    } else if (all(dists %in% discrete_latent_dists)) {
      why[[v]] <- "it is discrete"
    }
  }
  latent <- names(why)
  fixed <- setdiff(unknown, latent)
  dist_of <- function(v) unique(vapply(stoch_unobserved(m, v), m$getDistribution, character(1)))
  marginalize <- latent[vapply(latent, \(v) all(dist_of(v) %in% discrete_latent_dists), logical(1))]
  cont <- setdiff(latent, marginalize)
  random <- character()
  sr <- character()
  sr_adaptive <- NULL
  if (length(cont) > 0) {
    idx <- lapply(setNames(cont, cont), \(v) {
      sc <- m$expandNodeNames(stoch_unobserved(m, v), returnScalarComponents = TRUE)
      node_index(m, v, sc)
    })
    ul <- unit_labels(m, cont, marginalize, idx)
    max_dim <- max(tabulate(ul$elem_unit))
    # 每個獨立單位（例如每人）只有 1–2 維：逐單位求積。否則（交叉、巢狀很多層）用 Laplace
    if (max_dim <= 2) {
      if (!bayes) {
        sr <- cont
        sr_adaptive <- sr_points
      } else {
        # 貝氏外層不能用適應性求積；固定格點只在先驗尺度已知（參數都是常數）時可靠
        const_prior <- vapply(cont, \(v) {
          nodes <- stoch_unobserved(m, v)
          pn <- m$getParents(nodes, stochOnly = TRUE)
          length(pn) == 0 && all(dist_of(v) %in% c("dnorm", "dmnorm"))
        }, logical(1))
        sr <- cont[const_prior]
        random <- cont[!const_prior]
      }
    } else {
      random <- cont
    }
  }
  fixed_dist <- lapply(setNames(fixed, fixed), dist_of)
  pd_par <- fixed[vapply(fixed_dist, \(d) length(d) > 0 && all(d %in% c("dwish", "dinvwish")), logical(1))]
  log_par <- fixed[vapply(fixed_dist, \(d) length(d) > 0 && all(d %in% setdiff(positive_dists, "dhalfflat")),
    logical(1))]
  list(fixed = fixed, random = random, sr = sr, marginalize = marginalize, log_par = log_par, pd_par = pd_par,
    sr_adaptive = sr_adaptive, why = why)
}

# 在乘積裡當一個因子的變數（例如 a[j] * (theta[p] - b[j])）：起始值 0 會讓整項和梯度都是 0（2PL 卡在 a = 0）
product_factors <- function(code) {
  out <- character()
  factor_name <- function(a) {
    if (is.call(a) && identical(a[[1]], as.name("("))) a <- a[[2]]
    if (is.name(a)) return(as.character(a))
    if (is.call(a) && identical(a[[1]], as.name("[")) && is.name(a[[2]])) return(as.character(a[[2]]))
    NA_character_
  }
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("*")) && length(e) == 3) {
      out <<- c(out, stats::na.omit(c(factor_name(e[[2]]), factor_name(e[[3]]))))
    }
    for (a in as.list(e)[-1]) walk(a)
  }
  walk(code)
  unique(out)
}

# fixed 變數缺起始值的元素：依先驗挑一個在支撐內的值；乘積因子（mult）中心在 0 的改從 1 開始
fill_inits <- function(m, fixed, mult = character()) {
  for (v in fixed) {
    nodes <- stoch_unobserved(m, v)
    for (nd in nodes) {
      cur <- m[[nd]]
      if (!anyNA(cur)) next
      dist <- m$getDistribution(nd)
      n <- length(cur)
      param <- function(name) tryCatch(as.numeric(m$getParam(nd, name)), error = function(e) NA_real_)
      val <- switch(dist,
        dunif = {
          lo <- param("min")
          hi <- param("max")
          if (is.finite(lo) && is.finite(hi)) (lo + hi) / 2 else 0.5
        },
        dbeta = 0.5,
        ddirch = rep(1 / n, n),
        dwish = ,
        dinvwish = diag(nrow(as.matrix(cur))),
        dnorm = ,
        dt = ,
        dlogis = {
          mu <- param(if (dist == "dnorm") "mean" else if (dist == "dt") "mu" else "location")
          if (!is.finite(mu)) mu <- 0
          if (mu == 0 && v %in% mult) 1 else mu
        },
        if (dist %in% positive_dists) 1 else 0)
      if (is.matrix(cur) && !is.matrix(val)) val <- matrix(val, nrow(cur), ncol(cur))
      if (length(val) == 1 && n > 1 && !is.matrix(cur)) val <- rep(val, n)
      cur[is.na(cur)] <- if (is.matrix(val)) val[is.na(cur)] else rep_len(val, n)[is.na(cur)]
      m[[nd]] <- cur
    }
  }
  invisible(m)
}

# 估計了很多元素、看起來像每人一個的變數，卻沒有放進 latent：提醒（會變成逐人估計，有偏誤）
warn_many_fixed <- function(m, fixed, data_names) {
  n_data <- length(m$getNodeNames(dataOnly = TRUE, returnScalarComponents = TRUE))
  for (v in fixed) {
    n_el <- length(m$expandNodeNames(stoch_unobserved(m, v), returnScalarComponents = TRUE))
    if (n_el >= 50 && n_el >= 0.05 * n_data) {
      warning(sprintf(paste0("jaba: `%s` has %d elements and will be estimated one by one as parameters. ",
        "If it is one value per person or group (a latent variable), add latent = \"%s\""), v, n_el, v),
        call. = FALSE)
    }
  }
}

# 印出各未知量的處理方式（給 print.jaba_model／print.jaba_fit 用）
describe_layers <- function(model) {
  lay <- model$layers
  why <- model$auto$why
  line <- function(label, vars) {
    if (length(vars) == 0) return()
    cat(sprintf("  %-34s %s\n", label, paste(vars, collapse = ", ")))
  }
  est_label <- if (isTRUE(model$bayes)) "parameters (posterior):" else "parameters (estimated):"
  line(est_label, lay$fixed)
  sr_label <- if (!is.null(model$sr_adaptive)) {
    sprintf("integrated out (quadrature, %d pts):", model$sr_adaptive)
  } else {
    "integrated out (grid sum):"
  }
  line(sr_label, lay$sr)
  line("integrated out (Laplace):", lay$random)
  line("summed over classes:", lay$marginalize)
  if (length(model$auto$priors) > 0) {
    cat("  priors added (none written in the code; used only for their range under ML):\n")
    for (p in model$auto$priors) cat("    ", p, "\n", sep = "")
  }
  auto_latent <- setdiff(names(why), unlist(model$input$latent, use.names = FALSE))
  if (length(auto_latent) > 0) {
    for (v in auto_latent) cat(sprintf("    (%s is latent because %s)\n", v, why[[v]]))
  }
  invisible()
}
