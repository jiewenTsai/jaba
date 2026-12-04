# 逐單位的邊際對數概似、case-wise score、IPC 與 IPCR
#
# 單位：潛在變數（random、sr、marginalize）經由資料連在一起的最小群組。
# 例如每人一個 theta 時單位是人；學生 theta 巢套在學校 u 時單位是學校。
# 每個單位的積分用適應性 Gauss–Hermite：以 Laplace 的眾數為中心、後驗共變異的 Cholesky 為尺度。

#' Case-wise log-likelihoods, scores and individual parameter contributions
#'
#' Splits the marginal log-likelihood of a fitted model into one term per
#' independent unit, and differentiates each term with respect to the outer
#' parameters. A unit is the smallest group of latent variables (`random`,
#' `sr`, `marginalize`) that the data connect. With one latent variable per
#' person the units are the persons; with students nested in schools they are
#' the schools.
#'
#' Each unit's integral is computed by adaptive Gauss–Hermite quadrature: the
#' grid is centered at the unit's Laplace mode and scaled by the Cholesky factor
#' of its posterior covariance, both at the estimates. With `q = 1` this is the
#' Laplace approximation. The scores are exact derivatives of these terms
#' (Fisher's identity with the quadrature weights).
#'
#' @param fit A `jaba_fit` from [jaba_ml()].
#' @param q Gauss–Hermite points per latent dimension of a unit.
#' @param max_points Largest grid per unit (`q^d`); larger grids stop with an
#'   error.
#' @return A list with
#'   * `loglik`: one marginal log-likelihood per unit;
#'   * `loglik_other`: the part of the log-likelihood that belongs to no unit
#'     (data without latent variables), usually 0;
#'   * `loglik_total`, `loglik_fit`: their sum and the fitted value, for a check;
#'   * `scores`: units × outer parameters (on the estimation scale, see
#'     `names(fit$par)`), derivatives of `loglik`;
#'   * `ipc`: individual parameter contributions,
#'     `par + n * H^{-1} score_i`, with H the Hessian of the negative
#'     log-likelihood and n the number of units;
#'   * `eap`, `post_sd`: posterior means and SDs of the latent elements;
#'   * `units`: the latent nodes of each unit.
#' @export
jaba_casewise <- function(fit, q = 7, max_points = 2000) {
  if (!inherits(fit, "jaba_fit")) stop("jaba_casewise: needs a jaba_fit from jaba_ml()", call. = FALSE)
  if (is.null(fit$model$nimble)) stop("jaba_casewise: needs a model built from BUGS code", call. = FALSE)
  model <- fit$model
  obj <- model$obj
  m <- model$nimble
  lay <- model$layers
  latent <- c(lay$random, lay$sr)
  if (length(c(latent, lay$marginalize)) == 0) {
    stop("jaba_casewise: the model has no latent variable (`random`, `sr` or `marginalize`), so it has no units",
      call. = FALSE)
  }
  ul <- unit_labels(m, latent, lay$marginalize, model$idx)
  n_unit <- ul$n_unit
  f_unit <- model$make_unit_f(ul$unit_gid, n_unit)
  k_lat <- length(ul$elem_unit)
  if (k_lat != sum(lengths(obj$env$parList(fit$par)[latent]))) {
    stop("jaba_casewise: latent variables with `map` are not supported", call. = FALSE)
  }

  # 中心與尺度：所有連續潛在變數都用 Laplace，取眾數與 Hessian
  mode <- numeric(0)
  hess <- NULL
  if (k_lat > 0) {
    # sr 變數已被積掉，parList() 給 NA：從 0 開始找眾數
    start <- obj$env$parList(fit$par)
    for (v in latent) start[[v]][is.na(start[[v]])] <- 0
    lap <- RTMB::MakeADFun(model$f, start, random = latent, map = obj$env$map, silent = TRUE)
    lap$fn(fit$par)
    mode <- lap$env$last.par[lap$env$random]
    hess <- lap$env$spHess(lap$env$last.par, random = TRUE)
  }
  gh <- gh_rule(q)
  dims <- tabulate(ul$elem_unit, n_unit)
  if (q^max(dims) > max_points) {
    stop(sprintf(paste0("jaba_casewise: a unit has %d latent dimensions, so the grid would have %d^%d points. ",
      "Use a smaller `q` (q = 1 is the Laplace approximation) or raise `max_points`"), max(dims), q, max(dims)),
      call. = FALSE)
  }
  grids <- lapply(setNames(nm = as.character(unique(dims))), \(d) {
    d <- as.integer(d)
    if (d == 0) return(list(x = matrix(0, 1, 0), lc = 0, ref = 1L))
    x <- as.matrix(expand.grid(rep(list(gh$nodes), d)))
    lw <- rowSums(matrix(log(gh$weights)[as.matrix(expand.grid(rep(list(seq_len(q)), d)))], ncol = d))
    lc <- lw - rowSums(stats::dnorm(x, log = TRUE))
    list(x = x, lc = lc, ref = which.max(lw))
  })
  n_t <- max(vapply(grids, \(g) nrow(g$x), integer(1)))
  u_mat <- matrix(mode, k_lat, n_t)
  log_c <- matrix(-Inf, n_unit, n_t)
  ref <- integer(n_unit)
  log_det <- numeric(n_unit)
  elems <- split(seq_len(k_lat), factor(ul$elem_unit, levels = seq_len(n_unit)))
  for (b in seq_len(n_unit)) {
    g <- grids[[as.character(dims[b])]]
    n_b <- nrow(g$x)
    log_c[b, seq_len(n_b)] <- g$lc
    ref[b] <- g$ref
    e <- elems[[b]]
    if (length(e) == 0) next
    h_b <- as.matrix(hess[e, e])
    l_b <- tryCatch(t(chol(solve(h_b))), error = function(err) diag(1 / sqrt(abs(diag(h_b))), length(e)))
    log_det[b] <- sum(log(diag(l_b)))
    u_mat[e, seq_len(n_b)] <- mode[e] + l_b %*% t(g$x)
  }

  build_pars <- casewise_par_builder(fit, latent)
  # 每個格點的逐單位對數概似
  val_tape <- RTMB::MakeTape(function(th) {
    out <- lapply(seq_len(n_t), \(t) f_unit(build_pars(th, u_mat[, t])))
    do.call(c, out)
  }, fit$par)
  ll_grid <- matrix(val_tape(fit$par), n_unit + 1, n_t)
  a <- log_c + ll_grid[seq_len(n_unit), , drop = FALSE]
  a_ref <- a[cbind(seq_len(n_unit), ref)]
  log_sum <- log(rowSums(exp(a - a_ref)))
  loglik <- log_det + a_ref + log_sum
  post <- exp(a - a_ref - log_sum)
  loglik_other <- ll_grid[n_unit + 1, 1]

  # score：∂/∂θ log Σ_t c_t p(y, u_t | θ) = Σ_t π_t ∂/∂θ log p(y, u_t | θ)，π 固定在估計值
  w_all <- rbind(post, c(1, rep(0, n_t - 1)))
  score_tape <- RTMB::MakeTape(function(th) {
    acc <- 0
    for (t in seq_len(n_t)) acc <- acc + w_all[, t] * f_unit(build_pars(th, u_mat[, t]))
    acc
  }, fit$par)
  jac <- score_tape$jacobian(fit$par)
  labels <- outer_labels(model)
  scores <- jac[seq_len(n_unit), , drop = FALSE]
  colnames(scores) <- labels

  h <- outer_hessian(obj, fit$par)
  ipc <- t(fit$par + n_unit * solve(h, t(scores)))
  colnames(ipc) <- labels

  eap <- rowSums(post[ul$elem_unit, , drop = FALSE] * u_mat)
  post_sd <- sqrt(pmax(rowSums(post[ul$elem_unit, , drop = FALSE] * u_mat^2) - eap^2, 0))
  names(eap) <- names(post_sd) <- ul$elem_name
  units <- data.frame(unit = seq_len(n_unit),
    nodes = vapply(split(ul$unit_nodes, ul$unit_of_node), paste, character(1), collapse = ", "))
  list(loglik = loglik, loglik_other = loglik_other, loglik_total = sum(loglik) + loglik_other,
    loglik_fit = -fit$nll, scores = scores, score_other = jac[n_unit + 1, ], ipc = ipc, eap = eap,
    post_sd = post_sd, units = units, q = q)
}

#' Individual parameter contribution regression
#'
#' Regresses the individual parameter contributions of [jaba_casewise()] on
#' unit-level covariates, one linear model per outer parameter (Arnold,
#' Oberski, Brandmaier & Voelkle, 2020). A covariate effect on a parameter's
#' contributions indicates that the parameter differs with the covariate.
#'
#' @param fit A `jaba_fit` from [jaba_ml()].
#' @param covariates A data frame with one row per unit, in the order of
#'   `jaba_casewise(fit)$units`.
#' @param parameters Which outer parameters (labels or positions); default all.
#' @param casewise Optional result of [jaba_casewise()], to avoid recomputing.
#' @param ... Passed to [jaba_casewise()].
#' @return A data frame with one row per parameter and term: estimate, SE,
#'   t statistic and p-value (ordinary least squares).
#' @export
jaba_ipcr <- function(fit, covariates, parameters = NULL, casewise = NULL, ...) {
  if (is.null(casewise)) casewise <- jaba_casewise(fit, ...)
  ipc <- casewise$ipc
  covariates <- as.data.frame(covariates)
  if (nrow(covariates) != nrow(ipc)) {
    stop(sprintf("jaba_ipcr: `covariates` has %d rows, the model has %d units", nrow(covariates), nrow(ipc)),
      call. = FALSE)
  }
  if (is.null(parameters)) parameters <- colnames(ipc)
  if (is.numeric(parameters)) parameters <- colnames(ipc)[parameters]
  out <- lapply(parameters, \(p) {
    d <- covariates
    d$.ipc <- ipc[, p]
    co <- summary(stats::lm(.ipc ~ ., data = d))$coefficients
    data.frame(parameter = p, term = rownames(co), estimate = co[, 1], se = co[, 2], statistic = co[, 3],
      p_value = co[, 4], row.names = NULL)
  })
  do.call(rbind, out)
}

# Gauss–Hermite 法則（機率論版，對標準常態）：Golub–Welsch
gh_rule <- function(q) {
  if (q == 1) return(list(nodes = 0, weights = 1))
  off <- sqrt(seq_len(q - 1))
  jm <- matrix(0, q, q)
  jm[cbind(seq_len(q - 1), 2:q)] <- off
  jm[cbind(2:q, seq_len(q - 1))] <- off
  e <- base::eigen(jm, symmetric = TRUE)
  ord <- order(e$values)
  list(nodes = e$values[ord], weights = e$vectors[1, ord]^2)
}

# 單位標記：潛在節點經由確定性節點與資料連起來的群組（union-find）。
# 從潛在節點沿邊往下傳；資料或外層參數這類隨機節點不往下傳（它們的值是常數）
unit_labels <- function(m, latent, marginalize, idx) {
  mp <- m$modelDef$maps
  n_g <- length(mp$types)
  is_stoch <- mp$types == "stoch"
  # 每個潛在變數估計的元素（依參數向量的順序）對應的圖節點
  elem_gid <- integer(0)
  elem_name <- character(0)
  for (v in latent) {
    nodes <- m$expandNodeNames(v)
    nodes <- nodes[m$isStoch(nodes)]
    pos_gid <- integer(0)
    pos_name <- character(0)
    for (nd in nodes) {
      sc <- m$expandNodeNames(nd, returnScalarComponents = TRUE)
      pos <- node_index(m, v, sc)
      pos_gid[as.character(pos)] <- m$modelDef$nodeName2GraphIDs(nd)
      pos_name[as.character(pos)] <- sc
    }
    elem_gid <- c(elem_gid, pos_gid[as.character(idx[[v]])])
    elem_name <- c(elem_name, pos_name[as.character(idx[[v]])])
  }
  z_gid <- integer(0)
  if (length(marginalize) > 0) z_gid <- m$modelDef$nodeName2GraphIDs(m$expandNodeNames(marginalize))
  seeds <- unique(c(elem_gid, z_gid))
  is_latent <- seq_len(n_g) %in% seeds
  lab <- rep(NA_integer_, n_g)
  lab[seeds] <- seeds
  parent <- seq_len(n_g)
  find <- function(x) {
    while (parent[x] != x) x <- parent[x]
    x
  }
  ord <- order(mp$edgesFrom)
  vf <- mp$edgesFrom[ord]
  vt <- mp$edgesTo[ord]
  for (e in seq_along(vf)) {
    a <- vf[e]
    if (is.na(lab[a]) || (is_stoch[a] && !is_latent[a])) next
    b <- vt[e]
    ra <- find(lab[a])
    if (is.na(lab[b])) {
      lab[b] <- ra
    } else {
      rb <- find(lab[b])
      if (ra != rb) parent[rb] <- ra
    }
  }
  root <- vapply(seq_len(n_g), \(g) if (is.na(lab[g])) NA_real_ else as.numeric(find(lab[g])), numeric(1))
  # 單位編號依潛在元素出現的順序（每人一個 theta 時，單位 i 就是第 i 人）
  unit_root <- unique(root[c(elem_gid, z_gid)])
  unit_gid <- match(root, unit_root)
  seed_name <- c(elem_name, m$expandNodeNames(marginalize))
  seed_gid <- c(elem_gid, z_gid)
  list(unit_gid = unit_gid, n_unit = length(unit_root), elem_unit = unit_gid[elem_gid], elem_name = elem_name,
    unit_nodes = seed_name, unit_of_node = unit_gid[seed_gid])
}

# 由外層參數 th（可以是 AD）與潛在值 u 組出目標函數的參數清單；有 map 時照因子水準展開
casewise_par_builder <- function(fit, latent) {
  obj <- fit$model$obj
  base <- obj$env$parList(fit$par)
  map <- obj$env$map
  par_names <- names(fit$par)
  lat_len <- vapply(latent, \(v) length(base[[v]]), integer(1))
  lat_off <- cumsum(c(0, lat_len))
  fixed_vars <- setdiff(names(base), latent)
  function(th, u) {
    "[<-" <- RTMB::ADoverload("[<-")
    pl <- base
    for (v in fixed_vars) {
      th_v <- th[par_names == v]
      fm <- map[[v]]
      if (is.null(fm)) {
        pl[[v]] <- th_v
      } else {
        val <- RTMB::AD(base[[v]])
        sel <- !is.na(fm)
        if (any(sel)) val[sel] <- th_v[as.integer(factor(fm[sel]))]
        pl[[v]] <- val
      }
    }
    for (j in seq_along(latent)) pl[[latent[j]]] <- u[lat_off[j] + seq_len(lat_len[j])]
    pl
  }
}

# 適應性 Gauss–Hermite 的目標函數：sr 變數寫成 u = 眾數 + L x，x 在 q 點 GH 格點上用 TMB 的 SR 加總。
# 眾數與 L（每個單位後驗共變異的 Cholesky）在外層參數 par 下由 Laplace 目標函數 model$obj 取得，
# 這一輪內固定（gllamm 的做法）。random 變數仍用 Laplace
adaptive_obj <- function(model, par, q) {
  lap <- model$obj
  lay <- model$layers
  sr <- lay$sr
  lap$fn(par)
  lp <- lap$env$last.par
  rnd <- lap$env$random
  hess <- lap$env$spHess(lp, random = TRUE)
  start <- lap$env$parList(par)
  k_sr <- sum(lengths(start[sr]))
  # 隨機效果在 last.par 裡依參數清單的順序排（不一定是 random 在前、sr 在後）：照名稱取 sr 的位置，依 sr 的順序
  rnd_names <- names(lp)[rnd]
  pos <- unlist(lapply(sr, \(v) which(rnd_names == v)))
  mode <- lp[rnd][pos]
  h_sr <- hess[pos, pos]
  ul <- unit_labels(model$nimble, sr, character(), model$idx)
  elems <- split(seq_len(k_sr), ul$elem_unit)
  # L 是下三角：單位內排第 k 的元素用到 x_1..x_k，所以每筆資料的格點維度由它用到的元素中排最後的決定。
  # 資料多的變數排前面（例如 z1 進 8 題、z2 只進 2 題：z1 在前時 6 題只需 1 維格點）。
  # 排反了 SR 的磁帶會大好幾倍（d07 三層類別 CFA 第 2 輪超過 20 GB，std::bad_alloc）
  m <- model$nimble
  n_dep <- vapply(sr, \(v) {
    nodes <- m$expandNodeNames(v)
    length(m$getDependencies(nodes[m$isStoch(nodes)][1], dataOnly = TRUE))
  }, numeric(1))
  elem_dep <- rep(n_dep, lengths(start[sr]))
  trip <- lapply(elems, \(e) {
    e <- e[order(-elem_dep[e])]
    h_b <- as.matrix(h_sr[e, e])
    l_b <- tryCatch(t(chol(solve(h_b))), error = function(err) diag(1 / sqrt(abs(diag(h_b))), length(e)))
    nz <- which(lower.tri(l_b, diag = TRUE), arr.ind = TRUE)
    data.frame(i = e[nz[, 1]], j = e[nz[, 2]], x = l_b[nz], d = nz[, 1] == nz[, 2])
  })
  trip <- do.call(rbind, trip)
  l_mat <- Matrix::sparseMatrix(i = trip$i, j = trip$j, x = trip$x, dims = c(k_sr, k_sr))
  log_det <- sum(log(trip$x[trip$d]))
  sr_len <- lengths(start[sr])
  sr_off <- cumsum(c(0, sr_len))
  f <- model$f
  f_agq <- function(pars) {
    x_all <- do.call(c, unname(pars[sr]))
    u <- mode + as.vector(l_mat %*% x_all)
    for (j in seq_along(sr)) pars[[sr[j]]] <- u[sr_off[j] + seq_len(sr_len[j])]
    f(pars) - log_det
  }
  gh <- gh_rule(q)
  srq <- structure(list(x = gh$nodes, w = gh$weights / stats::dnorm(gh$nodes), method = "marginal_sr"),
    class = "SR")
  for (v in sr) start[[v]][] <- 0
  RTMB::MakeADFun(f_agq, start, random = c(lay$random, sr),
    integrate = stats::setNames(rep(list(srq), length(sr)), sr), map = lap$env$map, silent = TRUE)
}

# jaba_ml() 的適應性版本：Laplace 起步，再逐輪更新中心
adaptive_ml <- function(model, start = NULL, control = list(), max_rounds = 10, tol = 1e-6, check_q = TRUE) {
  t0 <- proc.time()[["elapsed"]]
  # 從 adaptive 的配適結果重新開始（jaba_ml(fit$model, start = fit$par)）：fit$model$obj 是求積的目標函數，
  # 換回建模時的 Laplace 目標函數（每輪的中心要用它的眾數與曲率）
  if (!is.null(model$laplace_obj)) model$obj <- model$laplace_obj
  base <- model
  base$sr_adaptive <- NULL
  # 讓 jaba_ml() 跳過固定格點的檢查
  base$input$integrate <- list()
  # 不先做 Laplace 估計：θ 資訊少時（例如 LSAT6 的 2PL）Laplace 的外層會發散（a → 1e45），
  # 從那裡開始的求積也救不回來。改成從起始值開始：每輪以目前的估計值找各單位的眾數與曲率，
  # 在那裡放求積點、估計，再換中心，直到概似不再改變
  fit <- list(par = if (is.null(start)) base$obj$par else start)

  ll_path <- numeric()
  prev <- -Inf
  for (r in seq_len(max_rounds)) {
    m_r <- base
    m_r$obj <- adaptive_obj(model, fit$par, model$sr_adaptive)
    if (r == 1 && !is.finite(check_start_objective(m_r, fit$par, "jaba_ml", stop_on_fail = FALSE))) {
      # 起始值下各單位的眾數或曲率壞掉（求積的目標函數是 NaN）：先用 Laplace 估一次，從那裡開始求積
      lap_fit <- tryCatch(suppressWarnings(jaba_ml(base, start = fit$par, control = control)),
        error = function(e) NULL)
      if (!is.null(lap_fit) && is.finite(lap_fit$nll)) {
        message("jaba_ml: the quadrature could not start at the starting values; starting from the Laplace estimate")
        fit$par <- lap_fit$par
        m_r$obj <- adaptive_obj(model, fit$par, model$sr_adaptive)
      }
    }
    if (r > 1 && !is.finite(check_start_objective(m_r, fit$par, "jaba_ml", stop_on_fail = FALSE))) {
      # 新中心下的求積目標函數在上一輪的估計值是 NaN：保留上一輪的結果
      # 常見原因是記憶體：新中心的 L 有非對角項時，SR 的磁帶可能大好幾倍（TMB 印出 std::bad_alloc 後回 NaN）
      msg <- sprintf(paste0("jaba_ml: the quadrature could not be re-centered in round %d (the objective is not ",
        "finite there; if TMB printed std::bad_alloc, memory ran out: use fewer points in `sr_adaptive` or ",
        "latent = list(random = ...)); keeping round %d"), r, r - 1)
      # 第 1 輪的中心是起始值下的眾數：估計值可能離最大概似很遠（d07 實測 −logLik 高 298）
      if (r == 2) {
        warning(msg, ", whose grid is centered at the starting values; the estimate may be far from the ",
          "maximum. Try other `inits`, or more points (`sr_adaptive`)", call. = FALSE)
      } else {
        message(msg)
      }
      break
    }
    fit <- jaba_ml(m_r, start = fit$par, control = control)
    ll_path[paste0("round", r)] <- -fit$nll
    if (!is.finite(fit$nll) || abs(-fit$nll - prev) < tol) break
    prev <- -fit$nll
  }
  # 求積點夠不夠：在估計值用兩倍點數重算一次。差超過 0.01 時（每單位資料少、變異大，例如每人 4 個二元反應、
  # sigma 約 2），用兩倍點數再估一次；點數太多（記憶體）時只提醒
  if (check_q && is.finite(fit$nll)) {
    q <- model$sr_adaptive
    ul <- unit_labels(model$nimble, model$layers$sr, character(), model$idx)
    dim_u <- max(tabulate(ul$elem_unit))
    # 二維以上時點數是 (2q)^d，記憶體吃不消（2 維 GRM 的 20 × 20 點已超過 20 GB）：只在一維時加倍重估，
    # 二維時改用一半的點數比較，差很多就提醒
    if (dim_u > 1) {
      q_low <- max(2, ceiling(q / 2))
      nll_low <- tryCatch(as.numeric(adaptive_obj(model, fit$par, q_low)$fn(fit$par)), error = function(e) NA_real_)
      fit$quad_check <- c(q = q, nll = fit$nll, nll_low = nll_low)
      if (is.finite(nll_low) && abs(nll_low - fit$nll) > 0.05) {
        # 求積誤差大致隨點數幾何遞減：q/2 與 q 的差主要是 q/2 的誤差，q 本身通常小得多
        # （kp08 二維 GRM：8 與 15 點差 0.37，15 點對 RTMB 細格點只差 0.004）
        message(sprintf(paste0("jaba_ml: -logLik is %.4f with %d quadrature points per dimension and %.4f with %d. ",
          "The error with %d points is usually much smaller than this difference; to check, refit with ",
          "sr_adaptive = %d (memory grows with the square of the points)"), fit$nll, q, nll_low, q_low,
          q, q + 5))
      }
    } else if ((2 * q)^dim_u * ul$n_unit <= 4e6) {
      nll_2q <- tryCatch(as.numeric(adaptive_obj(model, fit$par, 2 * q)$fn(fit$par)), error = function(e) NA_real_)
      fit$quad_check <- c(q = q, nll = fit$nll, nll_2q = nll_2q)
      if (is.finite(nll_2q) && abs(nll_2q - fit$nll) > 0.01) {
        message(sprintf(paste0("jaba_ml: with %d quadrature points per dimension -logLik is %.4f, with %d it is %.4f; ",
          "refitting with %d (set sr_adaptive to choose)"), q, fit$nll, 2 * q, nll_2q, 2 * q))
        model_2q <- model
        model_2q$sr_adaptive <- 2 * q
        fit_2q <- tryCatch(adaptive_ml(model_2q, start = fit$par, control = control, max_rounds = max_rounds,
          tol = tol, check_q = FALSE), error = function(e) {
          message("jaba_ml: the refit with ", 2 * q, " points failed (", conditionMessage(e), "); keeping ", q)
          NULL
        })
        if (!is.null(fit_2q)) return(fit_2q)
      }
    } else {
      fit$quad_check <- c(q = q, nll = fit$nll, nll_2q = NA_real_)
    }
  }
  fit$model$sr_adaptive <- model$sr_adaptive
  fit$model$input$integrate <- model$input$integrate
  fit$model$laplace_obj <- model$obj
  fit$adaptive_path <- ll_path
  fit$sec_fit <- proc.time()[["elapsed"]] - t0
  fit
}
