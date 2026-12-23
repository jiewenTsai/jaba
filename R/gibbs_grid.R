# 邊際抽樣：能力用和 ECM 相同的數值積分消去，後驗相同的人合併 ------------------------------
#
# 目標是參數的邊際後驗：先驗乘上 exp(ECM 的邊際目標)，也就是 cond_ecm(prior = "map") 求眾數的那個分配。
# 這是 collapsed Gibbs 的兩段：
#   1. 參數 | 資料（能力已積掉）：沒有現成的條件分配，用 MH
#   2. 能力 | 參數、資料：在格點上是精確的離散分配。這裡不抽，直接把它的平均與變異數對抽樣平均
#      （Rao-Blackwell），得到每個人的 eap 與 psd
# 第 1 段一輪做一個動作，三種動作隨機挑一種。挑哪一種不看目前的位置，每一種各自保持目標分配，
# 所以混合起來也保持（Tierney 1994）。S 是自由尺度上負 Hessian 的反矩陣，L L' = S：
#   獨立提議：0.8 N(m, S) + 0.2 t4(m, S)。只用常態的話，後驗尾巴比它厚時「目標除以提議」沒有上界，
#     鏈很少被提議到尾巴、到了又很難離開（Mengersen 與 Tweedie 1996），散布偏小而且每個種子不同。
#     混進 t 就有上界。只用 t 的話維度高時接受率掉很多（121 維：0.11 對常態的 0.43）
#   隨機漫步：u' = u + rw L z。獨立提議接受率低時的主力
#   格點上的資料擴充：從能力在格點上的條件分配（就是 E 步的權重）替每個人抽一個節點，
#     再用 cond_gibbs() 的條件分配把參數更新一輪，能力每次重抽、不留到下一輪（Tanner 與 Wong 1987）。
#     slope * (theta - b) 這種模型在斜率小的地方難度的範圍變寬（漏斗形），固定尺度的提議在那裡走不動，
#     條件分配會自己跟著變寬。成本看人數，所以人合併得多時少做（見 grid_da()）
# 獨立提議與隨機漫步各算一次邊際目標，成本看類數，不看人數。
# 梯度用 EM 的恆等式：邊際目標的梯度等於期望完整資料對數概似（事後權重固定）的梯度，
# 所以直接差分 ECM 的 expected_*_target()，一個區塊只要幾次。Hessian 再差分梯度。
# 固定的格點（先驗不含參數的一維常態）在一開始定好，抽樣時不動。
# 適應式格點（每個人的節點放在他自己的條件眾數上，先驗含參數時用）每次算目標時依那一組參數重新放：
# 格點只在 ECM 的解上放一次的話，參數走遠了（例如能力的標準差變成一半）節點就對不上被積的函數，
# 目標在 ECM 解附近以外的地方是錯的。重新放之後格點是參數的函數，目標還是參數的函數，MH 照樣成立。
# 這種模型不做掃描：節點會動，「節點給定下參數的條件分配」就不是引擎用的那個。
# 沒有掃描時，尺度參數（自由尺度是 log）的下尾只剩前兩種動作在走。那條尾巴是指數形的（密度像 e^u），
# 固定尺度的提議很少進去。所以這時多一種動作：挑一個有界的參數，沿它的座標做切片抽樣
# （Neal 2003，往外踏再縮回），切片的寬度自己跟著尾巴伸長。

# 逐元素（或 ordered 逐座標）對數 Jacobian 貢獻
block_elem_log_jacobian <- function(b, u) {
  if (!is.null(b$ordered_tr)) return(ifelse(b$ordered_tr$is_log, u, 0))
  log_jacobian(u, b$support)
}

# 自由尺度的 log |dx / du|，給不是逐元素轉換的區塊
block_log_jacobian <- function(b, u) {
  if (b$update == "dirichlet") {
    x <- block_from_free(b, u, ordered_free = TRUE)
    return(sum(log(x)))
  }
  if (b$update %in% c("invwishart", "wishart")) {
    # x = L L'，u 是 L 的下三角、對角取 log：|dx / dL| = 2^p prod L_ii^(p - i + 1)，|dL / du| = prod L_ii
    p <- b$dim
    L <- matrix(0, p, p)
    L[lower.tri(L, diag = TRUE)] <- u
    return(p * log(2) + sum((p - seq_len(p) + 2) * diag(L)))
  }
  sum(block_elem_log_jacobian(b, u)[rep_len(b$free %||% TRUE, length(u))])
}

grid_updates <- c("mh", "normal", "lasso", "gamma", "invgamma", "beta")

# 起點：ECM 的眾數、邊際後驗的框架、自由尺度上的眾數與曲率。
# ECM 停在鞍點時（例如 NRM 的斜率從 0 出發，正負對稱），負 Hessian 不是正定，常態近似沒有意義。
# 沿最負的方向走出去，從那裡再跑一次 ECM，最多三次
grid_start <- function(cm, plan, n_nodes = NULL, init = NULL) {
  if (!is.null(init)) init <- grid_init(cm, init)
  fit_from <- function(init) ecm_fit(cm, plan, "map", n_nodes, 1000, 1e-6, init, TRUE, NULL, 6, NULL, FALSE, 1, TRUE)
  start <- NULL
  jittered <- FALSE
  escapes <- 0
  for (attempt in 1:6) {
    start <- start %||% fit_from(init)
    ccm <- start$collapse$cm %||% start$cm
    cplan <- start$collapse$plan %||% start$plan
    setup <- start$collapse$setup %||% start$setup
    blocks <- cplan[setup$params]
    if (is.null(setup$latent) || isTRUE(setup$has_discrete) || isTRUE(setup$discrete)) {
      stop("jaba.cond: collapse = TRUE needs quadrature() variables (enumerate() variables are not supported)", call. = FALSE)
    }
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- start$values
    m <- marginal_frame(ccm, setup, blocks, start$values)
    t1 <- proc.time()[[3]]
    lap <- marginal_laplace(m)
    if (m$n_far > 0 && (isTRUE(lap$failed) || !is.null(lap$downhill) || !lap$converged)) {
      # 有元素離界極近（或極遠）而且從那裡找不到眾數：當成在界上，從界內一點重找
      m <- marginal_frame(ccm, setup, blocks, start$values, clamp_far = TRUE)
      lap <- marginal_laplace(m)
    }
    saddle <- !isTRUE(lap$failed) && !is.null(lap$downhill)
    bad <- isTRUE(lap$failed) || saddle || !lap$converged
    if (!bad || attempt == 6) break
    if (saddle && m$n_edge == 0 && escapes < 2) {
      # 鞍點：沿往上彎的方向走出去再跑 ECM。兩邊一樣高（鏡像的眾數）時兩邊都跑，
      # 取參數值加起來比較大的那個，結果才不會隨捨入誤差換邊
      escapes <- escapes + 1
      fits <- lapply(grid_escape(m, lap$downhill), \(v) {
        init <- cm$values
        init[setup$params] <- v[setup$params]
        fit_from(enforce_fixed(cm, init))
      })
      top <- vapply(fits, \(f) utils::tail(f$objective, 1), numeric(1))
      best_top <- max(top, na.rm = TRUE)
      near <- if (is.finite(best_top)) which(is.finite(top) & top >= best_top - 1e-6 * (1 + abs(best_top))) else seq_along(fits)
      size <- vapply(fits[near], \(f) sum(unlist(f$values[setup$params])), numeric(1))
      start <- fits[[near[which.max(size)]]]
      next
    }
    # 其他情況：ECM 停在沒有眾數的地方。常見的是階層模型，b ~ normal(0, sg) 的 b 從 0 出發，
    # sg 一步就掉到 0，那是聯合密度的奇異點。從擾動過的起始值再跑一次
    if (jittered) break
    jittered <- TRUE
    escapes <- 0
    start <- fit_from(enforce_fixed(cm, jitter_values(cm, init %||% cm$values)))
  }
  if (isTRUE(lap$failed) || (bad && m$n_edge > 0)) {
    # 從這裡出發的鏈會困在奇異點旁邊，結果是錯的，所以不跑
    stop("jaba.cond: the ECM fit that starts the sampler is not near a mode of the marginal posterior: ",
      if (isTRUE(lap$failed)) "the curvature there is not finite" else "a parameter is on its bound and no mode was found from there",
      " (as when the scale of a hierarchical prior goes to 0). ",
      if (is.null(init)) "Give starting values with `init`, or use collapse = FALSE" else "Use collapse = FALSE, or try other values for `init`",
      call. = FALSE)
  }
  if (bad) {
    warning("jaba.cond: the ECM fit that starts the sampler is not at a mode (",
      if (saddle) "the curvature there is not negative definite" else "the search for the mode did not finish",
      "); the independent proposals may be poor. Give other starting values with `init`", call. = FALSE)
  }
  list(start = start, setup = setup, m = m, lap = lap, t1 = t1)
}

# 使用者給的起始值：可以只給一部分變數，形狀照模型的，fix() 固定的元素不能改
grid_init <- function(cm, init) {
  if (!is.list(init) || is.null(names(init)) || !all(names(init) %in% names(cm$values))) {
    stop("jaba.cond: `init` must be a named list of variables of the model, like `cm$values`", call. = FALSE)
  }
  values <- cm$values
  for (v in names(init)) {
    if (!v %in% cm$est_vars) {
      if (!identical(init[[v]], values[[v]])) {
        stop(sprintf("jaba.cond: `init$%s` cannot change a data variable", v), call. = FALSE)
      }
      next
    }
    x <- init[[v]]
    if (!is.numeric(x) || length(x) != length(values[[v]]) || !all(is.finite(x))) {
      stop(sprintf("jaba.cond: `init$%s` must be %d finite numbers", v, length(values[[v]])), call. = FALSE)
    }
    attributes(x) <- attributes(values[[v]])
    values[[v]] <- x
  }
  enforce_fixed(cm, values)
}

gibbs_grid <- function(cm, plan, n_iter, n_burn, monitor = NULL, n_nodes = NULL, verbose = FALSE, n_weights = NULL, init = NULL) {
  if (!is.null(cm$cml)) stop("jaba.cond: collapse = TRUE is not for conditional likelihood models (they do not depend on the number of persons)", call. = FALSE)
  # 掃描裡的擴充變數用平行亂數流（種子來自 R 的亂數，set.seed() 照樣重現），不看使用者的設定
  old <- options(jaba.cond.rng = "stream")
  on.exit(options(old), add = TRUE)
  t0 <- proc.time()[[3]]
  st <- grid_start(cm, plan, n_nodes, init)
  start <- st$start
  setup <- st$setup
  m <- st$m
  lap <- st$lap
  t1 <- st$t1
  monitor <- monitor %||% setup$params
  if (!all(monitor %in% setup$params)) {
    stop("jaba.cond: with collapse = TRUE only the parameters can be monitored; the quadrature variable is summarized in `eap` and `psd`", call. = FALSE)
  }
  t2 <- proc.time()[[3]]
  if (verbose) message(sprintf("jaba.cond: %d free parameters; ECM %.1f s, curvature %.1f s", m$p, t1 - t0, t2 - t1))
  u <- lap$mode
  cur <- m$lp(u)
  # 提議的中心與尺度。先用眾數的常態近似，預燒前半結束後換成抽樣值自己的平均與共變異數（見迴圈）
  prop <- list(center = lap$mode, R = lap$R, adapted = FALSE, df = 4, share_t = 0.2)
  da <- grid_da(cm, plan, start, setup, m, cur, lap)
  values <- m$values_at(u)
  col_names <- unlist(lapply(monitor, \(v) elem_names(v, length(values[[v]]))))
  draws <- matrix(NA_real_, n_iter, length(col_names), dimnames = list(NULL, col_names))
  size <- setup$freq %||% rep(1, nrow(cur$weights))
  # bifactor 的權重是「單位 × 節點平方」，不是一個人一列，這裡不整理能力
  eta <- if (is.null(setup$bifactor)) node_values(setup, nrow(cur$weights))
  moments <- function(state) {
    if (is.null(eta)) return(list(m1 = 0, m2 = 0))
    # 適應式格點的節點跟著這一組參數走
    x <- if (m$adaptive) node_values(state$setup, nrow(state$weights)) else eta
    p <- state$weights / size
    m1_mat <- vapply(seq_len(dim(x)[3]), \(d) rowSums(p * x[, , d]), numeric(nrow(p)))
    m2_mat <- vapply(seq_len(dim(x)[3]), \(d) rowSums(p * x[, , d]^2), numeric(nrow(p)))
    list(m1 = matrix(m1_mat, nrow = nrow(p), ncol = dim(x)[3]),
      m2 = matrix(m2_mat, nrow = nrow(p), ncol = dim(x)[3]))
  }
  mom <- moments(cur)
  m1 <- m2 <- 0
  # 預燒分兩半。前半獨立提議與隨機漫步各半，結束時用這段抽樣值的平均與共變異數（向常態近似收縮）
  # 換掉提議的中心與尺度。後半量獨立提議的接受率，預燒結束時定下隨機漫步的比例 p_rw。
  # 隨機漫步的步長整個預燒期都在調（目標接受率 0.25）。預燒之後什麼都不再調
  p_da <- if (is.null(da)) 0 else da$share
  p_rw <- 0.5
  rw <- 2.38 / sqrt(m$p)
  half <- floor(n_burn / 2)
  path <- matrix(NA_real_, half, m$p)
  tune <- c(rw_tries = 0, rw_hits = 0, indep_tries = 0, indep_hits = 0)
  count <- c(rw_tries = 0, rw_hits = 0, indep_tries = 0, indep_hits = 0, da_tries = 0, slice_tries = 0)
  # 座標切片只在沒有掃描的模型做（測試用的開關把掃描關掉時不算）
  p_slice <- if (is.null(da) && length(m$slice) > 0 && !isTRUE(getOption("jaba.cond.collapse_da") == 0)) 0.1 else 0
  # 留一部分自由尺度的抽樣值與它們的邊際後驗，給 cond_check_grid() 在較細的格點上重新加權
  keep <- unique(round(seq(1, max(n_iter, 1), length.out = min(n_iter, 200))))
  free_u <- matrix(NA_real_, length(keep), m$p)
  free_lp <- numeric(length(keep))
  for (it in seq_len(n_burn + n_iter)) {
    kind <- if (stats::runif(1) < p_da) "da" else if (p_slice > 0 && stats::runif(1) < p_slice) "slice" else if (stats::runif(1) < p_rw) "rw" else "indep"
    if (kind == "slice") {
      at <- grid_slice(m, u, cur, m$slice[ceiling(stats::runif(1) * length(m$slice))], sqrt(colSums(prop$R^2)))
      u <- at$u
      cur <- at$state
      ok <- TRUE
    } else if (kind == "da") {
      da$state$it <- it
      da$state <- da$sweep(da$state, values, cur$weights)
      # 掃描裡 MH 區塊的步長只在預燒期調，預燒結束時把接受次數歸零（回報的是預燒之後的接受率）
      if (it <= n_burn && da$state$n_sweeps %% 20 == 0) da$state <- adapt_steps(da$state)
      u <- m$free_of(da$state$values)
      cur <- m$lp(u)
      ok <- TRUE
    } else {
      z <- as.numeric(crossprod(prop$R, stats::rnorm(m$p)))
      new_u <- if (kind == "rw") u + rw * z else {
        prop$center + if (stats::runif(1) < prop$share_t) z / sqrt(stats::rchisq(1, prop$df) / prop$df) else z
      }
      new <- m$lp(new_u)
      log_ratio <- if (!is.finite(new$value)) -Inf else if (kind == "rw") new$value - cur$value else {
        new$value - proposal_log_q(prop, new_u) - (cur$value - proposal_log_q(prop, u))
      }
      ok <- is.finite(new$value) && !is.na(log_ratio) && (log_ratio >= 0 || log(stats::runif(1)) < log_ratio)
      if (ok) {
        u <- new_u
        cur <- new
      }
    }
    if (ok) {
      values <- m$values_at(u)
      mom <- moments(cur)
    }
    if (it > n_burn) {
      count[[paste0(kind, "_tries")]] <- count[[paste0(kind, "_tries")]] + 1
      if (kind %in% c("rw", "indep")) count[[paste0(kind, "_hits")]] <- count[[paste0(kind, "_hits")]] + ok
    } else {
      if (kind == "rw" || (kind == "indep" && it > half)) {
        tune[[paste0(kind, "_tries")]] <- tune[[paste0(kind, "_tries")]] + 1
        tune[[paste0(kind, "_hits")]] <- tune[[paste0(kind, "_hits")]] + ok
      }
      if (tune[["rw_tries"]] >= 25) {
        rw <- rw * exp(tune[["rw_hits"]] / tune[["rw_tries"]] - 0.25)
        tune[c("rw_tries", "rw_hits")] <- 0
      }
      if (it <= half) path[it, ] <- u
      if (it == half) prop <- proposal_adapt(prop, path)
      if (it == n_burn) {
        p_rw <- proposal_share(tune[["indep_hits"]], tune[["indep_tries"]])
        if (!is.null(da)) da$state <- da$reset(da$state)
      }
    }
    if (length(col_names) > 0 && it > n_burn) {
      draws[it - n_burn, ] <- unlist(values[monitor], use.names = FALSE)
    }
    if (it > n_burn) {
      m1 <- m1 + mom$m1
      m2 <- m2 + mom$m2
      at <- match(it - n_burn, keep)
      if (!is.na(at)) {
        free_u[at, ] <- u
        free_lp[at] <- cur$value
      }
    }
  }
  # 重要性抽樣的權重隨維度變得不均勻，點數跟著自由參數的個數加
  n_weights <- n_weights %||% max(200, 50 * m$p)
  proposal <- if (n_weights > 0) proposal_weights(m, prop, n_weights)
  eap <- m1 / max(n_iter, 1)
  psd <- sqrt(pmax(m2 / max(n_iter, 1) - eap^2, 0))
  if (is.null(eta) || n_iter == 0) {
    eap <- psd <- NULL
  } else {
    pattern <- setup$pattern %||% seq_len(nrow(eap))
    eap <- eap[pattern, , drop = FALSE]
    psd <- psd[pattern, , drop = FALSE]
    if (ncol(eap) == 1L) {
      eap <- as.vector(eap)
      psd <- as.vector(psd)
    }
  }
  n_moves <- max(n_iter, 1)
  list(draws = draws, accept = count[["indep_hits"]] / max(count[["indep_tries"]], 1),
    accept_rw = count[["rw_hits"]] / max(count[["rw_tries"]], 1), step_rw = rw,
    moves = c(independent = count[["indep_tries"]], random_walk = count[["rw_tries"]], augmentation = count[["da_tries"]],
      slice = count[["slice_tries"]]) / n_moves,
    accept_da = if (!is.null(da)) da$accept(da$state), adapted = prop$adapted,
    values = values, plan = plan,
    eap = eap, psd = psd, n_patterns = if (!is.null(start$collapse)) setup$n_units,
    n_nodes = ncol(cur$weights), n_free = m$p, curvature = lap$method, start = start, seconds = c(ecm = t1 - t0, curvature = t2 - t1,
      sampling = proc.time()[[3]] - t2), proposal = proposal,
    grid = list(n_nodes = n_nodes, dims = ncol(setup$nodes), cm = cm, plan = plan, u = free_u, lp = free_lp, index = keep,
      params = setup$params))
}

# 獨立提議 (1 - share_t) N(center, S) + share_t t_df(center, S) 的對數密度，少一項 -log |R|（兩個成分共有）。S = R'R
proposal_log_q <- function(prop, u) {
  p <- length(u)
  d <- sum(backsolve(prop$R, u - prop$center, transpose = TRUE)^2)
  df <- prop$df
  a <- log1p(-prop$share_t) - 0.5 * d - 0.5 * p * log(2 * pi)
  b <- log(prop$share_t) + lgamma((df + p) / 2) - lgamma(df / 2) - 0.5 * p * log(df * pi) - 0.5 * (df + p) * log1p(d / df)
  top <- max(a, b)
  if (!is.finite(top)) return(top)
  top + log(exp(a - top) + exp(b - top))
}

# 用預燒前半的抽樣值換掉提議的中心與尺度。鏈是相關的，所以只算「不同的點」的數目 n，
# 新的值 = lam * 抽樣值的 + (1 - lam) * 常態近似的，lam = n / (n + 20 p)。不同的點不到 5 p 個就不換
proposal_adapt <- function(prop, path) {
  p <- ncol(path)
  n <- nrow(unique(path))
  if (n < 5 * p) return(prop)
  lam <- n / (n + 20 * p)
  S <- lam * stats::cov(path) + (1 - lam) * crossprod(prop$R)
  R <- tryCatch(chol((S + t(S)) / 2), error = function(e) NULL)
  if (is.null(R)) return(prop)
  utils::modifyList(prop, list(center = lam * colMeans(path) + (1 - lam) * prop$center, R = R, adapted = TRUE))
}

# 隨機漫步佔的比例，看獨立提議在預燒後半的接受率。獨立提議被接受一次就是一個幾乎獨立的點，
# 接受率夠高時讓它佔大部分。隨機漫步至少留兩成，鏈在尾巴才走得動
proposal_share <- function(hits, tries) {
  if (tries < 20) return(0.5)
  rate <- hits / tries
  if (rate >= 0.2) 0.2 else if (rate >= 0.05) 0.5 else 0.8
}

# 獨立提議的品質與邊際概似。從它獨立抽 n 個點，w = 目標 / 提議（有上界，所以估計的變異數有限）：
#   有效樣本比例 = (sum w)^2 / (n sum w^2)，1 表示後驗就是這個提議
#   log 邊際概似 = log mean(w)，目標含先驗與轉換的 Jacobian，所以是自由尺度上的積分
# 抽樣結束後才抽，前面的抽樣值不受影響
proposal_weights <- function(m, prop, n) {
  lw <- vapply(seq_len(n), \(i) {
    z <- as.numeric(crossprod(prop$R, stats::rnorm(m$p)))
    u <- prop$center + if (stats::runif(1) < prop$share_t) z / sqrt(stats::rchisq(1, prop$df) / prop$df) else z
    v <- m$lp(u)$value
    if (is.finite(v)) v - proposal_log_q(prop, u) else -Inf
  }, numeric(1))
  top <- max(lw)
  w <- exp(lw - top)
  list(n = n, ess = sum(w)^2 / (n * sum(w^2)), log_evidence = top + log(mean(w)) + sum(log(diag(prop$R))),
    mcse = stats::sd(w) / (mean(w) * sqrt(n)))
}

# 格點上的資料擴充掃描。目標是 (參數, 每個人的節點) 的聯合分配：先驗 × prod_i [節點的權重 × 這個人在這個節點的概似]，
# 它對節點加總就是邊際後驗。一次掃描：
#   1. 每個人從 節點 | 參數 抽一個節點（機率就是 E 步的權重，合併過的人各抽各的）
#   2. 積分變數設成抽到的節點的值，其餘區塊照 cond_gibbs() 的步驟更新一輪（積分變數自己的步驟不做）
# 節點每次掃描重抽，所以這是參數上的一個保持邊際後驗的動作。
# 做不了時回傳 NULL（兩個積分變數的 bifactor 化簡、和別的區塊聯合處理的積分變數、Gibbs 沒有對應步驟的區塊）。
# share：掃描佔的比例。一次掃描的成本看人數，一次邊際目標看類數，所以人合併得多時少做：min(0.25, 1.5 類數 / 人數)
# 沿第 j 個座標的切片抽樣（Neal 2003 的 stepping out 與 shrinkage）。寬度是提議在這個座標的兩個標準差，
# 往外最多踏 8 次。回傳新的位置與那裡的邊際後驗
grid_slice <- function(m, u, cur, j, sd) {
  at <- function(x) {
    v <- u
    v[j] <- x
    m$lp(v)
  }
  level <- cur$value - stats::rexp(1)
  w <- 2 * sd[j]
  lo <- u[j] - w * stats::runif(1)
  hi <- lo + w
  left <- floor(8 * stats::runif(1))
  right <- 7 - left
  inside <- function(x) {
    v <- at(x)$value
    is.finite(v) && v > level
  }
  while (left > 0 && inside(lo)) {
    lo <- lo - w
    left <- left - 1
  }
  while (right > 0 && inside(hi)) {
    hi <- hi + w
    right <- right - 1
  }
  repeat {
    x <- lo + (hi - lo) * stats::runif(1)
    new <- at(x)
    if (is.finite(new$value) && new$value > level) break
    if (x < u[j]) lo <- x else hi <- x
    if (hi - lo < 1e-10 * max(1, abs(u[j]))) return(list(u = u, state = cur))
  }
  u[j] <- x
  list(u = u, state = new)
}

grid_da <- function(cm, plan, start, setup, m, cur, lap) {
  share <- getOption("jaba.cond.collapse_da")
  if (isTRUE(share == 0) || isTRUE(m$adaptive)) return(NULL)
  lat <- setup$latent
  if (length(lat) != 1 || !is.null(setup$bifactor) || isTRUE(setup$joint) || is.null(plan[[lat]])) return(NULL)
  if (!all(setdiff(names(plan), lat) %in% setup$params)) return(NULL)
  n_units <- nrow(cur$weights)
  eta <- node_values(setup, n_units)
  collapsed <- !is.null(start$collapse)
  if (collapsed && (dim(eta)[3] != 1 || is.null(setup$pattern))) return(NULL)
  pattern <- if (collapsed) setup$pattern else seq_len(n_units)
  elems <- if (collapsed || is.null(setup$unit_elems)) matrix(seq_along(pattern)) else setup$unit_elems
  if (nrow(elems) != length(pattern) || ncol(elems) != dim(eta)[3] || max(elems) > length(cm$values[[lat]])) return(NULL)
  size <- setup$freq %||% rep(1, n_units)
  steps <- Filter(\(s) s$name == "(augment)" || all(s$vars %in% setup$params) && length(s$vars) > 0, gibbs_steps(cm, plan))
  if (!all(setup$params %in% unlist(lapply(steps, `[[`, "vars")))) return(NULL)
  state <- gibbs_state(cm, plan, cm$values)
  state$n_sweeps <- 0
  # MH 區塊的起始步長：常態近似下每個元素的條件標準差（預設的 0.5 離太遠時，掃描次數少就調不過來）
  csd <- 1 / sqrt(diag(chol2inv(lap$R)))
  for (v in intersect(names(state$step), setup$params)) {
    at <- m$index[[v]]
    if (length(at) == length(state$step[[v]])) state$step[[v]] <- ifelse(is.na(at), state$step[[v]], 1.5 * csd[at])
  }
  n_dim <- dim(eta)[3]
  sweep <- function(state, values, weights) {
    # 每個人抽一個節點：累積機率和一個均勻亂數比
    prob <- weights / size
    node <- rep(1L, length(pattern))
    x <- stats::runif(length(pattern))
    acc <- prob[, 1][pattern]
    for (q in seq_len(ncol(prob) - 1)) {
      node <- node + (x > acc)
      acc <- acc + prob[, q + 1][pattern]
    }
    state$values[setup$params] <- values[setup$params]
    for (d in seq_len(n_dim)) state$values[[lat]][elems[, d]] <- eta[cbind(pattern, node, d)]
    for (s in steps) state <- s$run(state)
    state$aug <- NULL
    state$done <- NULL
    state$n_sweeps <- state$n_sweeps + 1
    state
  }
  # 試跑一次：這個模型的步驟在這裡跑不動就不用這個動作。試跑的結果丟掉，但會用掉亂數
  ok <- tryCatch({
    trial <- sweep(state, m$values_at(m$free_of(start$values)), cur$weights)
    all(is.finite(m$free_of(trial$values)))
  }, error = function(e) FALSE)
  if (!ok) return(NULL)
  list(state = state, sweep = sweep, share = share %||% min(0.25, 1.5 * n_units / length(pattern)),
    reset = \(state) {
      for (k in c("accepted", "tries", "batch_accepted", "batch_tries")) state[[k]] <- lapply(state[[k]], \(x) x * 0)
      state
    },
    accept = \(state) {
      v <- intersect(names(state$tries), setup$params)
      vapply(v, \(k) sum(state$accepted[[k]]) / max(sum(state$tries[[k]]), 1), numeric(1))
    })
}

#' Check the quadrature grid of a marginal sampler
#'
#' Evaluates the marginal posterior again on a finer grid at some of the draws
#' of `cond_gibbs(collapse = TRUE)` and reweights them. If the grid was fine
#' enough, the weights are nearly equal and the posterior means do not move.
#'
#' @param fit The result of `cond_gibbs(collapse = TRUE)`.
#' @param n_nodes Number of nodes per dimension of the finer grid. The default
#'   is two times the number the fit used, plus one.
#' @return A list with `n_nodes` (coarse and fine), `n_draws`, `ess` (the
#'   effective share of the reweighted draws; 1 means the two grids agree),
#'   `sd_log_weight`, and `shift`: for every monitored element, the
#'   reweighted mean minus the mean of the same draws, in posterior standard
#'   deviations. `max_shift` is its largest absolute value.
#' @export
cond_check_grid <- function(fit, n_nodes = NULL) {
  g <- fit$grid
  if (is.null(g) || is.null(fit$start)) stop("jaba.cond: cond_check_grid() needs the result of cond_gibbs(collapse = TRUE)", call. = FALSE)
  coarse <- if (is.numeric(g$n_nodes)) g$n_nodes else round(fit$n_nodes^(1 / g$dims))
  if (is.null(n_nodes)) {
    if (!is.numeric(coarse) || abs(coarse^g$dims - fit$n_nodes) > 0.5) {
      stop("jaba.cond: the grid of this fit is not a regular one; give `n_nodes` for the finer grid", call. = FALSE)
    }
    n_nodes <- 2 * coarse + 1
  }
  fine <- suppressWarnings(ecm_fit(g$cm, g$plan, "map", n_nodes, 1, 1e-6, fit$start$values, FALSE, fit$start$adaptive, 1, NULL,
    FALSE, 1, TRUE))
  ccm <- fine$collapse$cm %||% fine$cm
  cplan <- fine$collapse$plan %||% fine$plan
  setup <- fine$collapse$setup %||% fine$setup
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$start$values
  m <- marginal_frame(ccm, setup, cplan[g$params], fit$start$values)
  if (m$p != ncol(g$u)) stop("jaba.cond: the finer grid changed the free parameters; cannot compare", call. = FALSE)
  lp_fine <- vapply(seq_len(nrow(g$u)), \(i) m$lp(g$u[i, ])$value, numeric(1))
  r <- lp_fine - g$lp
  ok <- is.finite(r)
  w <- numeric(length(r))
  w[ok] <- exp(r[ok] - max(r[ok]))
  x <- fit$draws[g$index, , drop = FALSE]
  shift <- (colSums(w * x) / sum(w) - colMeans(x)) / pmax(apply(fit$draws, 2, stats::sd), 1e-12)
  list(n_nodes = c(coarse = coarse, fine = n_nodes), n_draws = length(r), ess = sum(w)^2 / (length(w) * sum(w^2)),
    sd_log_weight = stats::sd(r[ok]), shift = shift, max_shift = max(abs(shift)))
}

# 自由尺度上的邊際後驗與它的梯度。u 是所有參數區塊接起來的自由向量，固定的元素不動。
# with_jacobian = FALSE 時在無界座標上看原尺度目標（供 ecm_downhill() 檢查原尺度鞍點，排除邊界與 lasso 尖點）
marginal_frame <- function(cm, setup, blocks, values, clamp_far = FALSE, with_jacobian = TRUE) {
  blocks <- lapply(blocks, ecm_filter_block, setup = setup)
  # 適應式格點跟著參數走。每個人的眾數從 ECM 結束時的眾數（格點的中心）出發找，所以放的位置只看參數
  adapt <- if (isTRUE(setup$adaptive) && !is.null(setup$node_array)) {
    if (isTRUE(setup$joint) || isFALSE(setup$latent_block$conjugate)) adapt_setup_numeric else adapt_setup
  }
  if (!is.null(adapt)) {
    X <- apply(setup$node_array, c(1, 3), mean)
    if (isTRUE(setup$joint)) {
      values <- set_joint(setup, values, X)
    } else {
      values[[setup$latent_block$var]][as.vector(setup$latent_block$unit_elems)] <- as.vector(X)
    }
  }
  # setup$stack_cache 存的是一個 ECM 階段裡不變的東西，其中節點的堆疊與算過的結果跟著節點走。
  # 重新放格點之後這些要重算；和節點無關的（式子是不是仿射、相依關係、索引）沿用
  cache <- setup$stack_cache
  setup_at <- function(vals) {
    if (is.null(adapt)) return(setup)
    at <- adapt(cm, setup, vals)
    if (!is.null(cache)) {
      fresh <- new.env(parent = emptyenv())
      for (k in ls(cache, all.names = TRUE)) {
        x <- cache[[k]]
        if (!k %in% c("T", ".stacked") && !(is.list(x) && !is.null(x$snap))) assign(k, x, envir = fresh)
      }
      cache <<- fresh
      at$stack_cache <- fresh
      at$stack_init <- vals
    }
    at
  }
  u_hat <- ecm_pack(blocks, values, ordered_free = TRUE)
  n <- vapply(blocks, block_n_free, numeric(1))
  offset <- cumsum(c(0, n))[seq_along(n)]
  fixed_ok <- unlist(lapply(blocks, \(b) if (block_n_free(b) == b$n_elem) rep_len(b$free %||% TRUE, b$n_elem) else rep(TRUE, block_n_free(b))))
  # ECM 把元素放在界上時（例如斜率的下界 0），自由尺度是無限大。這個元素還是要抽：
  # 從界內一點出發，marginal_laplace() 會把它移到自由尺度上的眾數
  # MH 區塊不會剛好停在界上，會停在 1e-100 這種值，自由尺度是 -230。這種「很遠」的值也可能是真的
  # （資料的單位很大或很小），所以先照原值找眾數，找不到才用 clamp_far 把它們當成在界上（見 grid_start()）
  bounded <- unlist(lapply(blocks, \(b) {
    if (!is.null(b$ordered_tr)) return(b$ordered_tr$is_log)
    rep(b$update %in% grid_updates && length(b$mvn_children) == 0 && any(is.finite(b$support)), block_n_free(b))
  }))
  kink <- unlist(lapply(blocks, \(b) {
    if (b$update == "lasso" && isTRUE(setup$use_prior)) {
      abs(as.numeric(values[[b$var]]) - laplace_args(cm, b, values)$mu) < 1e-8
    } else {
      rep(FALSE, block_n_free(b))
    }
  }))
  far <- bounded & is.finite(u_hat) & abs(u_hat) > 30 & fixed_ok
  edge <- (!is.finite(u_hat) & fixed_ok) | (far & clamp_far)
  if (with_jacobian) {
    edge_sign <- ifelse(is.nan(u_hat[edge]), 0, sign(u_hat[edge]))
    u_hat[edge] <- 4 * edge_sign
    free <- is.finite(u_hat) & fixed_ok
  } else {
    free <- is.finite(u_hat) & fixed_ok & !far & !kink
  }
  # 可以做座標切片的元素：有界的參數（含 ordered 的對數差座標）、共變異數矩陣、機率向量
  soft <- unlist(lapply(blocks, \(b) {
    if (!is.null(b$ordered_tr)) return(b$ordered_tr$is_log)
    rep(b$update %in% c("invwishart", "wishart", "dirichlet") || any(is.finite(b$support)), block_n_free(b))
  }))
  support <- lapply(blocks, \(b) b$support)
  full <- function(v) {
    u <- u_hat
    u[free] <- v
    u
  }
  values_at <- function(v) ecm_unpack(blocks, full(v), values, ordered_free = TRUE)
  # 元素彼此獨立、有期望目標的區塊用 EM 恆等式算梯度；其他區塊（共變異數矩陣、機率向量、
  # 聯合抽的常態區塊）直接差分邊際後驗
  easy <- vapply(blocks, \(b) b$update %in% grid_updates && length(b$mvn_children) == 0, logical(1))
  jac <- function(u) sum(vapply(seq_along(blocks), \(k) {
    e <- offset[k] + seq_len(n[k])
    if (!easy[k]) return(block_log_jacobian(blocks[[k]], u[e]))
    sum(block_elem_log_jacobian(blocks[[k]], u[e])[free[e]])
  }, numeric(1)))
  lp <- function(v) {
    vals <- values_at(v)
    if (is.null(adapt)) {
      o <- ecm_objective(cm, setup, vals)
    } else {
      # 參數離譜到放不了格點（曲率不是正定之類）：當成後驗是 0，這個提議不會被接受
      o <- tryCatch({
        at <- setup_at(vals)
        c(ecm_objective(cm, at, vals), list(setup = at))
      }, error = function(e) list(value = -Inf))
    }
    if (with_jacobian) o$value <- o$value + jac(full(v))
    o
  }
  # 可以一起擾動的元素：同一個區塊、在各自單位裡的同一個位置
  groups <- list()
  for (k in which(easy)) {
    b <- blocks[[k]]
    pos <- b$pos %||% rep(1L, b$n_elem)
    unit <- b$unit %||% seq_len(b$n_elem)
    for (h in sort(unique(pos))) {
      e <- which(pos == h & free[offset[k] + seq_len(n[k])])
      if (length(e) > 0) groups[[length(groups) + 1]] <- list(block = k, index = offset[k] + e, unit = unit[e])
    }
  }
  target <- function(b, vals, weights, at) {
    if (!is.null(b$unit)) expected_unit_target(cm, at, b, vals, weights) else expected_block_target(cm, at, b, vals, weights)
  }
  to_v <- cumsum(free)
  # EM 的恆等式：權重固定、節點固定在 u 的格點上。適應式格點的節點會隨參數動，但積分值不看節點放哪裡
  # （只差數值積分的誤差），所以這還是邊際目標的梯度
  grad <- function(v, h = 1e-4, weights = NULL) {
    u <- full(v)
    at <- setup_at(ecm_unpack(blocks, u, values, ordered_free = TRUE))
    if (is.null(weights) || !is.null(adapt)) weights <- ecm_objective(cm, at, ecm_unpack(blocks, u, values, ordered_free = TRUE))$weights
    g <- numeric(length(u))
    for (gr in groups) {
      b <- blocks[[gr$block]]
      up <- um <- u
      up[gr$index] <- u[gr$index] + h
      um[gr$index] <- u[gr$index] - h
      tp <- target(b, ecm_unpack(blocks, up, values, ordered_free = TRUE), weights, at)
      tm <- target(b, ecm_unpack(blocks, um, values, ordered_free = TRUE), weights, at)
      e_k <- offset[gr$block] + seq_len(n[gr$block])
      loc <- gr$index - offset[gr$block]
      g[gr$index] <- (tp[gr$unit] - tm[gr$unit]) / (2 * h) +
        if (with_jacobian) (block_elem_log_jacobian(b, up[e_k])[loc] - block_elem_log_jacobian(b, um[e_k])[loc]) / (2 * h) else 0
    }
    hard <- which(free & rep(!easy, n))
    for (j in hard) {
      e <- replace(numeric(length(u)), j, h)
      g[j] <- (lp((u + e)[free])$value - lp((u - e)[free])$value) / (2 * h)
    }
    g[free]
  }
  free_of <- function(vals) ecm_pack(blocks, vals, ordered_free = TRUE)[free]
  # 每個區塊的元素在自由參數向量裡的位置（固定的元素是 NA）
  index <- stats::setNames(lapply(seq_along(blocks), \(k) {
    e <- offset[k] + seq_len(n[k])
    ifelse(free[e], cumsum(free)[e], NA_integer_)
  }), vapply(blocks, `[[`, "", "var"))
  list(p = sum(free), u0 = u_hat[free], lp = lp, grad = grad, values_at = values_at, free_of = free_of, index = index,
    pattern = if (all(easy) && is.null(adapt)) tryCatch(marginal_pattern(cm, blocks, offset, n, free), error = function(e) NULL),
    freq = setup$freq, plain = is.null(setup$bifactor), adaptive = !is.null(adapt), n_edge = sum(edge),
    n_far = sum(far), slice = which(soft[free]))
}

# 期望完整資料對數概似（權重固定）的 Hessian 哪些位置可能不是 0：兩個元素出現在同一個宣告的同一列。
# 單位區塊的一列算碰到整個單位。回傳自由參數之間的鄰接矩陣；索引會隨參數值改變的子宣告回傳 NULL
marginal_pattern <- function(cm, blocks, offset, n, free) {
  to_v <- cumsum(free)
  by_decl <- list()
  add <- function(k, b, key, decl) {
    cur <- by_decl[[as.character(decl)]] %||% list()
    cur[[length(cur) + 1]] <- list(block = k, key = key)
    by_decl[[as.character(decl)]] <<- cur
  }
  for (k in seq_along(blocks)) {
    b <- blocks[[k]]
    unit <- b$unit
    e <- cm$elem_of_row[[b$prior_decl]]
    add(k, b, if (is.null(unit)) e else unit[e], b$prior_decl)
    for (ch in b$children) {
      if (isTRUE(ch$dynamic)) return(NULL)
      add(k, b, if (is.null(unit)) ch$elem else ch$unit_row, ch$decl)
    }
  }
  p <- sum(free)
  A <- diag(p) > 0
  members <- function(k, id) {
    b <- blocks[[k]]
    e <- if (is.null(b$unit)) id else which(b$unit == id)
    g <- offset[k] + e
    to_v[g[free[g]]]
  }
  for (entries in by_decl) {
    len <- max(vapply(entries, \(x) length(x$key), numeric(1)))
    keys <- vapply(entries, \(x) as.integer(rep_len(x$key, len)), integer(len))
    keys <- unique(matrix(keys, ncol = length(entries)))
    for (r in seq_len(nrow(keys))) {
      idx <- unlist(lapply(seq_along(entries), \(j) if (!is.na(keys[r, j])) members(entries[[j]]$block, keys[r, j])))
      if (length(idx) > 0) A[idx, idx] <- TRUE
    }
  }
  A
}

# 欄的分組：同一組的兩欄沒有共同的鄰居，所以一次擾動整組，每一列的反應只來自其中一欄
color_columns <- function(A) {
  B <- (A %*% A) > 0
  color <- integer(ncol(A))
  for (j in seq_len(ncol(A))) {
    used <- color[B[, j]]
    k <- 1L
    while (k %in% used) k <- k + 1L
    color[j] <- k
  }
  color
}

# 邊際後驗的 Hessian（Louis 1982 的恆等式）：
#   權重固定時期望完整資料對數概似的 Hessian（稀疏，照上面的分組差分梯度）
#   加上每一類裡完整資料分數在節點事後分配下的變異（分數用對數權重的差分，類的常數不影響變異）
marginal_hessian_louis <- function(m, u, h = 1e-4) {
  if (is.null(m$pattern) || !isTRUE(m$plain)) return(NULL)
  o <- m$lp(u)
  W <- o$weights
  if (!is.matrix(W)) return(NULL)
  # 和很多元素相連的欄（例如所有題目共用的斜率）單獨擾動，它的那一列由對稱補上，
  # 其餘的欄拿掉這些欄之後再分組
  A <- m$pattern
  hub <- rep(FALSE, m$p)
  color <- color_columns(A)
  repeat {
    j <- which.max(colSums(A))
    if (sum(A[, j]) <= 1) break
    A2 <- A
    A2[j, ] <- FALSE
    A2[, j] <- FALSE
    color2 <- color_columns(A2)
    if (max(color2[!hub & seq_len(m$p) != j]) + sum(hub) + 1 >= max(color[!hub]) + sum(hub)) break
    A <- A2
    hub[j] <- TRUE
    color <- color2
  }
  color[hub] <- 0L
  H <- matrix(0, m$p, m$p)
  column <- function(cols) {
    e <- numeric(m$p)
    e[cols] <- h
    (m$grad(u + e, weights = W) - m$grad(u - e, weights = W)) / (2 * h)
  }
  for (k in seq_len(max(color))) {
    cols <- which(color == k)
    d <- column(cols)
    for (j in cols) H[A[, j], j] <- d[A[, j]]
  }
  for (j in which(hub)) H[, j] <- H[j, ] <- column(j)
  live <- W > 0
  logW <- log(W)
  S <- matrix(0, length(W), m$p)
  for (j in seq_len(m$p)) {
    e <- replace(numeric(m$p), j, h)
    s <- (log(m$lp(u + e)$weights) - logW) / h
    s[!live | !is.finite(s)] <- 0
    S[, j] <- s
  }
  w <- as.numeric(W)
  size <- m$freq %||% rep(1, nrow(W))
  G <- rowsum(w * S, rep(seq_len(nrow(W)), ncol(W)), reorder = TRUE)
  H <- H + crossprod(S, w * S) - crossprod(G, G / size)
  (H + t(H)) / 2
}

# 眾數與曲率：Hessian 用梯度的中央差分，再走幾步牛頓把眾數移到自由尺度（含 Jacobian）的眾數
marginal_hessian_dense <- function(m, u, h = 1e-3) {
  H <- vapply(seq_len(m$p), \(j) {
    e <- replace(numeric(m$p), j, h)
    (m$grad(u + e) - m$grad(u - e)) / (2 * h)
  }, numeric(m$p))
  (H + t(H)) / 2
}

# ECM 的點是原尺度的眾數，自由尺度多了 Jacobian，眾數會移動。
# 靠近界的元素（很小的斜率）在 ECM 的點曲率幾乎是 0、梯度是 1，直接走牛頓步會飛出去。
# 所以每一步都要讓邊際後驗變高，不行就加阻尼（Levenberg-Marquardt）。
# 走得遠、加過阻尼或墊過特徵值時，在新的點重算曲率，最多 max_rounds 次
marginal_laplace <- function(m, n_newton = 8, method = c("louis", "dense"), max_rounds = 3) {
  method <- match.arg(method)
  u <- m$u0
  value <- function(x) {
    v <- m$lp(x)$value
    if (is.finite(v)) v else -Inf
  }
  for (round in seq_len(max_rounds)) {
    u_start <- u
    H <- if (method == "louis") marginal_hessian_louis(m, u)
    if (is.null(H)) {
      H <- marginal_hessian_dense(m, u)
      method <- "dense"
    }
    if (!all(is.finite(H))) return(list(failed = TRUE))
    ev <- eigen(-H, symmetric = TRUE)
    # 墊特徵值的底：最大的特徵值不是正的（整個是鞍點）時用絕對值
    floor <- max(abs(ev$values)) * 1e-8
    if (floor == 0) floor <- 1
    # 負的特徵值：這一點不是眾數（鞍點）。回報最負的方向與曲率，給 grid_start() 走出去
    worst <- which.min(ev$values)
    downhill <- if (ev$values[worst] < -1e-6 * max(abs(ev$values))) list(at = u, dir = ev$vectors[, worst], curv = -ev$values[worst])
    floored <- any(ev$values < floor)
    lam <- pmax(ev$values, floor)
    S <- ev$vectors %*% (t(ev$vectors) / lam)
    S <- (S + t(S)) / 2
    sd <- sqrt(diag(S))
    f <- value(u)
    moved <- 0
    damp <- 0
    damped <- FALSE
    for (i in seq_len(n_newton)) {
      g <- m$grad(u)
      if (!all(is.finite(g))) return(list(failed = TRUE))
      gv <- as.numeric(crossprod(ev$vectors, g))
      repeat {
        step <- as.numeric(ev$vectors %*% (gv / (lam + damp)))
        size <- max(abs(step) / sd)
        if (size < 1e-3) break
        f1 <- value(u + step)
        if (f1 >= f - 1e-8 * (1 + abs(f))) break
        damped <- TRUE
        damp <- if (damp == 0) 1e-3 * max(lam) else 10 * damp
      }
      if (size < 1e-3) break
      u <- u + step
      f <- f1
      moved <- moved + size
      damp <- if (damp > 1e-2 * max(lam)) damp / 10 else 0
    }
    if (!is.null(downhill) || !(floored || damped || moved > 1)) break
  }
  if (is.null(downhill) && (floored || damped || moved > 1) && any(u != u_start)) {
    H2 <- if (method == "louis") marginal_hessian_louis(m, u) else NULL
    if (is.null(H2)) H2 <- marginal_hessian_dense(m, u)
    if (all(is.finite(H2))) {
      ev2 <- eigen(-H2, symmetric = TRUE)
      fl2 <- max(abs(ev2$values)) * 1e-8
      if (fl2 == 0) fl2 <- 1
      floored <- any(ev2$values < fl2)
      lam2 <- pmax(ev2$values, fl2)
      S <- ev2$vectors %*% (t(ev2$vectors) / lam2)
      S <- (S + t(S)) / 2
      sd <- sqrt(diag(S))
    }
  }
  # 找到了沒有：剩下的牛頓步不到十分之一個標準差（梯度本身有差分的誤差，要求不到更小）
  left <- max(abs(as.numeric(S %*% m$grad(u))) / sd)
  list(mode = u, cov = S, R = chol(S), method = method, downhill = downhill, rounds = round,
    converged = is.finite(left) && left < 0.1 && !floored)
}

# 從鞍點沿邊際後驗往上彎的方向走出去：步長從 1 / sqrt(曲率) 開始，還在變高就加倍（最多 6 次）。
# 兩個方向取高的。正負對稱的模型兩個方向一樣高，這時兩個點都回傳，由 grid_start() 選
grid_escape <- function(m, downhill) {
  at <- function(t) {
    v <- m$lp(downhill$at + t * downhill$dir)$value
    if (is.finite(v)) v else -Inf
  }
  t <- 1 / sqrt(downhill$curv)
  up <- at(t)
  down <- at(-t)
  tie <- abs(up - down) <= 1e-9 * (1 + abs(up))
  if (!tie && down > up) t <- -t
  best <- max(up, down)
  for (i in 1:6) {
    nxt <- at(2 * t)
    if (nxt <= best) break
    t <- 2 * t
    best <- nxt
  }
  lapply(if (tie) c(t, -t) else t, \(s) m$values_at(downhill$at + s * downhill$dir))
}
