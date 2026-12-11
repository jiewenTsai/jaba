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
    for (a in call_args(e)) walk(a)
  }
  walk(code)
  unique(out)
}

# 一個 data（list 或 data.frame）拆成 data 與 constants：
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

# 有先驗、影響資料、但不是（全部）觀測到的變數。順序照計算順序（拓撲順序）裡第一次出現
unknown_vars <- function(ir, data_names) {
  # 參數順序照宣告在程式裡的位置（同 Stan、PyMC）；jaba 補上的先驗接在程式最後，所以排在最後
  rows <- which(ir$row_stoch & !ir$row_obs)
  rows <- rows[order(ir$row_decl[rows], rows)]
  target_of <- vapply(ir$decls, `[[`, character(1), "target")
  vars <- unique(target_of[ir$row_decl[rows]])
  # downstream：經過其他未知量也算（例如 tau → u → y），超參數才不會漏掉
  affects <- vapply(vars, \(v) length(ir_data_dependents(ir, v)) > 0, logical(1))
  vars <- vars[affects]
  # 部分觀測的變數：只有缺失元素被其他資料依賴時（缺失的共變量、中介變項）才是潛在的。
  # 沒有下游的缺失結果（y[i] 是 NA，沒有別的節點用到它）直接略過，它的密度積分為 1
  partly <- intersect(vars, data_names)
  leaf_only <- vapply(partly, \(v) {
    miss <- ir_latent_rows(ir, v)
    if (length(miss) == 0) return(FALSE)
    below <- ir_dependents(ir, miss, through_stoch = TRUE, self = FALSE)
    # 設限（dinterval）的節點不算：缺失值由 censor_lines() 換成區間機率
    if (length(below) > 0) below <- below[!ir$row_stoch[below] | ir_row_dist(ir, below) != "dinterval"]
    !any(ir$row_obs[below])
  }, logical(1))
  setdiff(vars, partly[leaf_only])
}

# 變數 v 沒有觀測的隨機列用到的分配
latent_dists <- function(ir, v) unique(ir_row_dist(ir, ir_latent_rows(ir, v)))

discrete_latent_dists <- c("dcat", "dbern")

# 自動分層。回傳 fixed、random、sr、marginalize、log_par、pd_par、sr_adaptive 與說明用的 auto
# assigned：使用者自己指定了積分方式的變數（latent = list(...) 或管線），不對它們發「改用 Laplace」的提醒
auto_layers <- function(ir, data_names, latent, bayes, sr_points = 10, assigned = character()) {
  unknown <- unknown_vars(ir, data_names)
  bad <- setdiff(latent, names(ir$vars))
  if (length(bad) > 0) {
    stop(sprintf("jaba: `latent` names %s, which is not a variable of the BUGS code", paste(bad, collapse = ", ")),
      call. = FALSE)
  }
  why <- setNames(rep("you named it in `latent`", length(latent)), latent)
  for (v in setdiff(unknown, latent)) {
    rows <- ir_latent_rows(ir, v)
    dists <- unique(ir_row_dist(ir, rows))
    par_rows <- ir_stoch_parents(ir, rows)
    par_rows <- par_rows[!ir$row_obs[par_rows]]
    par_vars <- unique(vapply(ir$decls[ir$row_decl[par_rows]], `[[`, character(1), "target"))
    # 自己的其他元素（例如 AR(1) 的 v[t - 1]）另外說明
    other_vars <- setdiff(par_vars, v)
    # 部分給成資料的變數：缺的元素直接連到資料（缺失的共變量、幾個人已知的 θ）才積掉。缺的元素的
    # 隨機子節點是其他未知量時（mu_b → b）是超參數，照整個沒給時的規則分層：以前一律積掉，外層的 mu_b
    # 被放到固定格點上求積，模式變了（E78）
    miss_kids <- if (v %in% data_names) ir_dependents(ir, rows, self = FALSE, stoch_only = TRUE) else integer()
    if (length(miss_kids) > 0 && all(ir$row_obs[miss_kids])) {
      why[[v]] <- "its missing values are integrated out"
    } else if (length(other_vars) > 0) {
      why[[v]] <- sprintf("its distribution depends on unknown %s", paste(other_vars, collapse = ", "))
    } else if (length(par_vars) > 0) {
      why[[v]] <- "each element depends on another element of it (a chain)"
    } else if (all(dists %in% discrete_latent_dists)) {
      why[[v]] <- "it is discrete"
    }
  }
  latent <- names(why)
  fixed <- setdiff(unknown, latent)
  dist_of <- function(v) latent_dists(ir, v)
  marginalize <- latent[vapply(latent, \(v) all(dist_of(v) %in% discrete_latent_dists), logical(1))]
  cont <- setdiff(latent, marginalize)
  random <- character()
  sr <- character()
  sr_adaptive <- NULL
  if (length(cont) > 0) {
    idx <- lapply(setNames(cont, cont), \(v) ir_est_elems(ir, v))
    unit_dim <- function(vars) {
      ul <- unit_labels(ir, vars, marginalize, idx[vars])
      max(tabulate(ul$elem_unit))
    }
    # 分層規則（RTMB 心計引擎的規則）：每單位資訊少的（每人的 theta）用求積，資訊多的（題目、學校、評分者）
    # 和讓單位連成一大團的交叉、巢狀效果用 Laplace。依「每個元素影響的資料筆數」由少到多，逐一加入求積，
    # 只要加入後獨立單位還是 1–2 維（逐單位求積可行）；其餘交給 Laplace
    info <- vapply(cont, \(v) {
      n_el <- length(idx[[v]])
      n_dat <- length(ir_data_dependents(ir, v))
      n_dat / max(n_el, 1)
    }, numeric(1))
    for (v in cont[order(info)]) {
      if (unit_dim(c(sr, v)) <= 2) sr <- c(sr, v) else random <- c(random, v)
    }
    # Laplace 疊在求積上只適合上一層的效果：學校效果 u[j] 把同一校好幾個學生的 theta[i] 連進同一個單位。
    # random 的變數 v 若連到求積變數 s，卻沒有讓 s 的多個元素落在同一單位，v 和 s 是同一層、同一單位裡的
    # 潛在變數，被拆成兩種方法，求積的重新置中會失敗（Blimp 6.12：梯度 1e11、-logLik 錯）。
    # 這時把 s 也交給 Laplace，重複到沒有變動
    per_unit <- function(vars, s) {
      ul <- unit_labels(ir, vars, marginalize, idx[vars])
      max(tabulate(ul$elem_unit[seq_along(idx[[s]])]))
    }
    n_unit_of <- function(vars) unit_labels(ir, vars, marginalize, idx[vars])$n_unit
    repeat {
      moved <- character()
      for (v in random) {
        for (s in setdiff(sr, moved)) {
          connected <- n_unit_of(c(s, v)) < n_unit_of(s) + n_unit_of(v)
          if (connected && per_unit(c(s, v), s) <= per_unit(s, s)) moved <- c(moved, s)
        }
      }
      if (length(moved) == 0) break
      sr <- setdiff(sr, moved)
      random <- c(random, moved)
    }
    if (length(sr) > 0) sr_adaptive <- sr_points
    # 每單位超過 2 維的變數（例如每人 4 個時間點的 AR(1) 效果）只能用 Laplace：提醒它可能不準
    # 只看小的多維單位（2 < 維度 ≤ 10，例如 AR(1)）；交叉設計連成一大團的變數本來就該用 Laplace
    wide <- setdiff(random, assigned)
    wide <- wide[vapply(wide, \(v) {
      d <- unit_dim(v)
      d > 2 && d <= 10
    }, logical(1))]
    if (length(wide) > 0) {
      message(sprintf(paste0("jaba: %s has %d or more correlated elements per unit, so it is integrated by Laplace, ",
        "which can be inaccurate when each unit has little data (binary responses). Check the fit against ",
        "adaptive quadrature (|> quadrature() in jaba_model(), or latent = list(quadrature = ...)), or reparameterize."),
        paste(wide, collapse = ", "), 3))
    }
  }
  fixed_dist <- lapply(setNames(fixed, fixed), dist_of)
  pd_par <- fixed[vapply(fixed_dist, \(d) length(d) > 0 && all(d %in% c("dwish", "dinvwish")), logical(1))]
  log_par <- fixed[vapply(fixed_dist, \(d) length(d) > 0 && all(d %in% setdiff(positive_dists, "dhalfflat")),
    logical(1))]
  list(fixed = fixed, random = random, sr = sr, marginalize = marginalize, log_par = log_par, pd_par = pd_par,
    sr_adaptive = sr_adaptive, why = why)
}

# quadrature() 沒給點數時每維的點數：1–2 維的單位 10 點（同自動分層）。3 維以上取 10、7、4 中每單位
# 點數 q^d 不超過 5,000 的最大者（d = 3：10，1,000 點；d = 4：7，2,401；d = 5、6：4，1,024、4,096），
# 都高於 Laplace 的速率類（Bilodeau, Stringer & Tang 2026：floor((q + 2) / 3)，q = 4 是第 2 類）；
# 7 維以上仍是 4（每單位 16,384 點起），記憶體由 adaptive_ml() 的檢查把關
default_quad_points <- function(d) {
  if (!is.finite(d) || d <= 2) return(10)
  ok <- c(10, 7, 4)[c(10, 7, 4)^d <= 5000]
  if (length(ok) > 0) ok[1] else 4
}

# 在乘積裡當一個因子的變數（例如 a[j] * (theta[p] - b[j])）：起始值 0 會讓整項和梯度都是 0（2PL 卡在 a = 0）。
# 只算另一個因子也含未知量的乘積：乘上資料的係數（beta * dose）照樣從 0 開始，從 1 開始會讓大尺度的共變量溢位
product_factors <- function(code, given = character()) {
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
      unknown_in <- function(x) length(setdiff(all.vars(x), c(given, loop_idx))) > 0
      if (unknown_in(e[[3]])) out <<- c(out, factor_name(e[[2]]))
      if (unknown_in(e[[2]])) out <<- c(out, factor_name(e[[3]]))
      out <<- stats::na.omit(out)
    }
    for (a in call_args(e)) walk(a)
  }
  loop_idx <- loop_index_names(code)
  walk(code)
  unique(out)
}

# for 迴圈的索引變數（i、j、k）
loop_index_names <- function(code) {
  out <- character()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("for"))) out <<- c(out, as.character(e[[2]]))
    for (a in call_args(e)) walk(a)
  }
  walk(code)
  unique(out)
}

# fixed 變數缺起始值的元素：依先驗挑一個在支撐內的值；乘積因子（mult）中心在 0 的改從 1 開始。
# 標準差與精準度（roles，見 prior_roles()）從資料的尺度 U 開始（scale）：先驗的中點或 1 常離資料很遠
# （dunif(0, 100) 的 50、資料 SD 是 100 時的 1），起點的目標函數就溢位或卡住
# 回傳補好值的 IR（ir$values）
fill_inits <- function(ir, fixed, mult = character(), roles = character(), scale = list()) {
  for (v in fixed) {
    role <- if (v %in% names(roles)) roles[[v]] else "coef"
    u <- if (is.null(scale[[v]])) 1 else scale[[v]]
    was_na <- is.na(ir$values[[v]])
    for (g in ir_latent_rows(ir, v)) {
      el <- ir_row_elems(ir, g)
      cur <- ir$values[[v]][el]
      if (!anyNA(cur)) next
      dist <- ir_row_dist(ir, g)
      n <- length(cur)
      if (dist %in% c("dwish", "dinvwish")) cur <- matrix(cur, round(sqrt(n)))
      param <- function(name) ir_row_param(ir, g, name)
      lo <- param("min")
      hi <- param("max")
      val <- switch(dist,
        dunif = {
          if (!is.finite(lo) || !is.finite(hi)) {
            0.5
          } else if (lo >= 0 && hi > 10 * u) {
            # 正的、範圍很寬（例如 SD 的 dunif(0, 100)）：從資料尺度開始
            min(max(u, lo + 0.01 * (hi - lo)), hi)
          } else {
            (lo + hi) / 2
          }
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
      # 標準差、精準度、變異數：在支撐內時改從資料尺度開始
      start_scale <- switch(role, sd = u, prec = 1 / u^2, var = u^2, NA_real_)
      in_support <- is.finite(start_scale) && start_scale > 0 &&
        (dist != "dunif" || (is.finite(lo) && is.finite(hi) && start_scale > lo && start_scale < hi))
      if (in_support && length(val) == 1 && dist %in% c(positive_dists, "dunif", "dt", "dnorm", "dlogis")) {
        val <- start_scale
      }
      if (is.matrix(cur) && !is.matrix(val)) val <- matrix(val, nrow(cur), ncol(cur))
      if (length(val) == 1 && n > 1 && !is.matrix(cur)) val <- rep(val, n)
      cur[is.na(cur)] <- if (is.matrix(val)) val[is.na(cur)] else rep_len(val, n)[is.na(cur)]
      ir$values[[v]][el] <- as.vector(cur)
    }
    # 切點（序位、部分給分）：全部從 0 開始時相鄰類別的機率是 0，改成每列由小到大排開
    if (role == "cut" && any(was_na)) {
      vals <- ir$values[[v]]
      k <- if (is.matrix(vals)) ncol(vals) else length(vals)
      spread <- if (k == 1) 0 else seq(-1, 1, length.out = k)
      start <- if (is.matrix(vals)) matrix(spread, nrow(vals), k, byrow = TRUE) else spread
      vals[was_na] <- start[was_na]
      ir$values[[v]] <- vals
    }
  }
  ir
}

# 估計了很多元素、看起來像每人一個的變數，卻沒有放進 latent：提醒（會變成逐人估計，有偏誤）
warn_many_fixed <- function(ir, fixed) {
  n_data <- ir_n_data_elems(ir)
  for (v in fixed) {
    n_el <- length(unlist(lapply(ir_latent_rows(ir, v), \(g) ir_row_elems(ir, g))))
    if (n_el >= 50 && n_el >= 0.05 * n_data) {
      warning(sprintf(paste0("jaba: `%s` has %d elements and will be estimated one by one as parameters. ",
        "If it is one value per person or group (a latent variable), add latent = \"%s\" ",
        "(in jaba_model(), a pipe such as `|> quadrature()` or `|> laplace()`)"), v, n_el, v),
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
  } else if (isTRUE(model$sr_laplace)) {
    "integrated out (Laplace, 1 point):"
  } else if (!is.null(model$sr_frozen)) {
    if (is.null(model$recentred)) sprintf("integrated out (quadrature, %d pts at the mode):", model$sr_frozen) else
      sprintf("integrated out (quadrature, %d pts, re-centred at each value):", model$sr_frozen)
  } else {
    "integrated out (grid sum):"
  }
  line(sr_label, lay$sr)
  line("integrated out (Laplace):", lay$random)
  line("summed over classes:", lay$marginalize)
  if (length(model$auto$priors) > 0) {
    cat(if (isTRUE(model$bayes)) "  priors added (none written in the code):\n" else
      "  priors added (none written in the code; under ML only their range is used, as bounds):\n")
    for (p in model$auto$priors) cat("    ", p, "\n", sep = "")
  }
  auto_latent <- setdiff(names(why), unlist(model$input$latent, use.names = FALSE))
  if (length(auto_latent) > 0) {
    for (v in auto_latent) cat(sprintf("    (%s is latent because %s)\n", v, why[[v]]))
  }
  invisible()
}
