# 引擎主體：BUGS 程式碼 → nimble 剖析（不編譯）→ 向量化 RTMB 目標函數 → MakeADFun
# 使用者介面在 jaba.R（jaba()）；這裡是內部函數
jaba_build <- function(code, constants, data, inits, fixed, random = character(), sr = character(),
                     log_par = character(), bayes = FALSE, sr_grid = seq(-7, 7, 0.2), integrate = NULL,
                     map = list(), silent = TRUE, marginalize = character(), pd_par = character(),
                     dcat_sum_one = FALSE, sr_adaptive = FALSE, nimble_model = NULL) {
  # pd_par：fixed 裡的正定矩陣參數（例如 ibpsi[1:3, 1:3, 1] ~ dwish(...)），用 log-Cholesky 估計：
  #   每個 p × p 節點 p(p + 1)/2 個參數，M = L L'，L 下三角、對角在 log 尺度
  # sr_grid：一個格點向量（所有 sr 變數共用），或以變數名稱命名的格點清單
  # integrate：直接給 MakeADFun 的 integrate 清單（例如 TMB::SR(1:K, discrete = TRUE)），會覆蓋 sr_grid
  # nimble_model：jaba() 自動分層時已經建好的 nimble 模式（list(m =, sec =)），不再重建
  if (is.null(nimble_model)) nimble_model <- make_nimble_model(code, constants, data, inits)
  m <- nimble_model$m
  sec_parse <- nimble_model$sec
  check_layers(m, data, fixed, random, sr, marginalize, log_par, pd_par)
  check_missing(m, data, c(fixed, random, sr, marginalize))
  t_gen <- proc.time()[["elapsed"]]
  mp <- m$modelDef$maps
  decls <- m$modelDef$declInfo
  n_decl <- length(decls)
  vars_est <- c(fixed, random, sr)
  stoch <- lapply(setNames(vars_est, vars_est), \(v) {
    nd <- m$expandNodeNames(v, returnScalarComponents = TRUE)
    # 部分觀測的變數（缺失的共變數放 random／sr）：只有缺失的元素是參數，觀測到的照資料
    nd[m$isStoch(nd) & !m$isData(nd)]
  })
  idx <- lapply(setNames(vars_est, vars_est), \(v) {
    if (length(stoch[[v]]) > 0) return(node_index(m, v, stoch[[v]]))
    # 沒有先驗宣告的外層參數：全部元素都估計，但扣掉有確定性宣告的元素（例如 mi[1] <- 0，mi[2] 估計）
    all_idx <- node_index(m, v, v)
    nd <- m$expandNodeNames(v, returnScalarComponents = TRUE)
    det <- nd[m$isDeterm(nd)]
    if (length(det) == 0) all_idx else setdiff(all_idx, node_index(m, v, det))
  })
  calc_nodes <- m$getDependencies(vars_est)
  if (!bayes) calc_nodes <- setdiff(calc_nodes, m$expandNodeNames(fixed))
  calc_gid <- m$modelDef$nodeName2GraphIDs(calc_nodes)

  # 宣告之間的邊
  # declID 0 的頂點是多變量節點的元素（如 Q[p, j, 1:3] 的 Q[1, 1, 2]）或只在右邊出現的量；
  # 把經過它們的邊接起來：上游宣告 → 元素 → 下游宣告，變成上游宣告 → 下游宣告
  decl_of <- mp$graphID_2_declID
  decl_of[!is.na(decl_of) & decl_of == 0] <- NA
  vf <- mp$edgesFrom
  vt <- mp$edgesTo
  for (pass in 1:5) {
    open_v <- unique(vf[is.na(decl_of[vf])])
    if (length(open_v) == 0) break
    into <- vt %in% open_v
    parents <- split(vf[into], vt[into])
    out <- vf %in% open_v
    if (!any(out)) break
    new_from <- unlist(lapply(seq_along(vf)[out], \(e) parents[[as.character(vf[e])]]))
    new_to <- unlist(lapply(seq_along(vf)[out], \(e) rep(vt[e], length(parents[[as.character(vf[e])]]))))
    vf <- c(vf[!out], new_from)
    vt <- c(vt[!out], new_to)
  }
  e_from <- decl_of[vf]
  e_to <- decl_of[vt]
  keep <- !is.na(e_from) & !is.na(e_to)
  e_from <- e_from[keep]
  e_to <- e_to[keep]
  self_ref <- unique(e_from[e_from == e_to])
  cross <- e_from != e_to
  comps <- scc_topo(n_decl, e_from[cross], e_to[cross])

  # 使用者用 jaba_register() 加的分配與函數覆蓋內建的
  vec_dist <- utils::modifyList(vec_dist, .jaba_reg$dist)
  vec_fun <- utils::modifyList(vec_fun, .jaba_reg$fun)
  cenv <- new.env(parent = environment(jaba_build))
  # 套件內要明確設定 AD 版的 [<-，否則把 AD 值寫進一般陣列時會掉回數值（RTMB 套件內使用的規定）
  assign("[<-", RTMB::ADoverload("[<-"), envir = cenv)
  assign("diag<-", RTMB::ADoverload("diag<-"), envir = cenv)
  for (nm in names(vec_fun)) assign(nm, vec_fun[[nm]], envir = cenv)
  for (nm in names(vec_dist)) assign(paste0(".d_", nm), vec_dist[[nm]], envir = cenv)
  # log-sum-exp（softmax 改存 log 尺度時用，見 link_vars）
  assign(".lse", function(v) Reduce(RTMB::logspace_add, lapply(seq_along(v), \(i) v[i])), envir = cenv)
  # 逐項的 log-sum-exp（向量化版，見 expand_ranges）：每個引數是一個向量，逐元素相加
  assign(".lse_n", function(...) Reduce(RTMB::logspace_add, list(...)), envir = cenv)
  for (nm in names(constants)) assign(nm, constants[[nm]], envir = cenv)
  for (nm in names(data)) assign(nm, m[[nm]], envir = cenv)

  # 邊際化的離散索引節點
  mz <- NULL
  if (length(marginalize) > 1) stop("marginalize: one variable at a time for now")
  if (length(marginalize) == 1) {
    if (marginalize %in% vars_est) stop("marginalize: ", marginalize, " must not be in fixed/random/sr")
    mz <- marg_setup(m, mp, decls, marginalize)
    # Laplace 變數碰到邊際化區塊時，被積函數是各類別的混合（多峰），Laplace 只抓一個峰。
    # 實測（2 類 GMM，隨機截距與斜率放 random）：-logLik 多 170，參數也錯，而且沒有任何警告。
    # sr 沒有這個問題（格點加總對混合一樣準），所以只擋 random
    # 用圖的相依性判斷（經過中間的確定性節點也算；也包括影響 z 先驗的情形）
    lap_in_block <- Filter(\(v) {
      deps <- m$getDependencies(m$expandNodeNames(v), self = FALSE)
      any(!is.na(mz$label[m$modelDef$nodeName2GraphIDs(deps)]))
    }, random)
    if (length(lap_in_block) > 0) {
      stop("marginalize: ", paste(lap_in_block, collapse = ", "), " (in `random`) enter the declarations summed over ",
        marginalize, ". Given the data, the integrand of a Laplace variable is then a mixture over the classes ",
        "and can have several modes, so the Laplace approximation can be badly wrong. Put it in `sr` instead, ",
        "or integrate it analytically (for Gaussian outcomes, a dmnorm with the implied covariance).", call. = FALSE)
    }
  }
  in_block <- function(kk) !is.null(mz) && kk %in% mz$block_decl
  # 一個宣告要用的節點：一般只取 calc_nodes 裡的；邊際化區塊內全取（給定 z 時它們不再是常數）
  # 不是資料、也不估計的隨機節點（例如資料裡的 NA）積分為 1，不算
  keep_gid <- m$modelDef$nodeName2GraphIDs(c(m$getNodeNames(dataOnly = TRUE), unlist(stoch)))
  decl_gids <- function(kk) {
    g <- decls[[kk]]$graphIDs
    if (decls[[kk]]$type != "stoch") return(g)
    if (!in_block(kk)) g <- g[g %in% calc_gid]
    g[g %in% keep_gid]
  }

  chol_map <- lifted_chol_map(decls)
  lv <- link_vars(decls, exclude = c(vars_est, names(data)))

  # 每個宣告的一行程式（向量版與逐列版）
  # acc："ll" 加進 .ll；"grp_vec" 用稀疏矩陣 g_name 按組加進 .lzk；"grp_row" 加進 .lzk[.g]
  stmt_row <- function(d, acc = "ll", g_name = NULL, dcat_dens = NULL) {
    value <- normalize_logistic(subst_lifted_chol(d$valueExpr, chol_map))
    if (acc %in% c("grp_vec", "grp_row")) value <- subst_marg(value, mz)
    target <- d$targetExpr
    if (d$type == "determ" && all.vars(target)[1] %in% names(lv)) {
      # X <- ilogit(E) 改存 X__logit <- E；X <- exp(E) 改存 X__log <- E（見 link_vars）
      return(call("<-", rename_link_target(target, lv), link_value(value, lv)))
    }
    value <- subst_link(value, lv)
    if (length(all.vars(target)) > 1) target <- subst_link(target, lv)
    if (d$type == "determ") return(call("<-", target, value))
    dist <- d$distributionName
    # nimble 標準化後的多變量分配：有 _chol 版本就用它
    if (!dist %in% names(vec_dist) && paste0(dist, "_chol") %in% names(vec_dist)) dist <- paste0(dist, "_chol")
    if (dist == "dcat" && dcat_sum_one) dist <- "dcat_sum_one"
    if (!dist %in% names(vec_dist)) stop("distribution not supported: ", dist, " (add it with jaba_register(dist = list(", dist, " = function(x, ...) ...)))")
    args <- as.list(value)[-1]
    trunc_term <- if (isTRUE(d$truncated)) trunc_log_mass(dist, args, d) else NULL
    drop <- names(args) %in% c("lower_", "upper_") | startsWith(names(args), ".")
    args <- args[!drop]
    # dunif 的密度是 -log(max - min)，不檢查 x 是否在範圍內（不可微）。資料的範圍含待估參數時
    # （y ~ dunif(0, b)），最大化會把範圍縮到 0：直接拒絕
    if (dist == "dunif" && all.vars(target)[1] %in% names(data)) {
      bound_vars <- setdiff(unlist(lapply(list(args$min, args$max), all.vars)), c(names(constants), decl_index_names(d)))
      if (length(bound_vars) > 0) {
        stop("jaba: data with dunif() bounds that depend on unknowns (", paste(bound_vars, collapse = ", "),
          ") is not supported: the likelihood is not differentiable at the largest observation. ",
          deparse(d$code)[1], call. = FALSE)
      }
    }
    # dbern(ilogit(eta))：ilogit 在 eta > 37 時等於 1，y = 0 的 log(1 - p) 變成 -Inf，
    # sr 的格點加總再把它變成 NaN（交叉 2PL 在 a 約 7 時實測）。改在 logit 尺度上算
    # probit（phi）與 cloglog（icloglog）同理：在線性預測值的尺度上算 log p 與 log(1 - p)
    kind <- prob_link_kind(args$prob)
    if (dist %in% c("dbern", "dbin") && !is.na(kind)) {
      eta <- args$prob[[2]]
      dist <- paste0(dist, "_", kind)
      args$prob <- NULL
      args$eta <- eta
    }
    # dpois(exp(eta))：exp 在 eta < -745 時是 0，y > 0 的 log(lambda) 變成 -Inf。改在 log 尺度上算
    lambda <- args$lambda
    if (dist == "dpois" && is.call(lambda) && identical(lambda[[1]], as.name("exp")) && length(lambda) == 2) {
      dist <- "dpois_log"
      args$lambda <- NULL
      args$log_lambda <- lambda[[2]]
    }
    dcall <- as.call(c(list(as.name(paste0(".d_", dist)), x = target), args))
    if (!is.null(dcat_dens)) dcall <- simplify_log_exp(subst_link(dcat_dens, lv))
    dcall <- simplify_log_exp(dcall)
    # T(L, U)：密度除以 F(U) - F(L)
    if (!is.null(trunc_term)) dcall <- call("-", dcall, trunc_term)
    if (acc == "grp_vec") {
      grp_sum <- call("as.vector", call("%*%", as.name(g_name), dcall))
      return(call("<-", as.name(".lzk"), call("+", as.name(".lzk"), grp_sum)))
    }
    if (acc == "grp_row") {
      return(call("<-", quote(.lzk[.g]), call("+", quote(.lzk[.g]), call("sum", dcall))))
    }
    # 逐單位（jaba_casewise()）：每列的密度依所屬單位加進 .llu
    if (acc == "unit_vec") {
      unit_sum <- call("as.vector", call("%*%", as.name(g_name), dcall))
      return(call("<-", as.name(".llu"), call("+", as.name(".llu"), unit_sum)))
    }
    if (acc == "unit_row") {
      return(call("<-", quote(.llu[.u]), call("+", quote(.llu[.u]), call("sum", dcall))))
    }
    call("<-", as.name(".ll"), call("+", as.name(".ll"), call("sum", dcall)))
  }
  # 程式行。unit_gid（每個圖節點所屬的單位，NA 是不屬於任何單位）給了時是逐單位模式：
  # 密度加進長度 n_unit + 1 的 .llu（最後一格放不屬於任何單位的項），給 jaba_casewise() 用
  gen_lines <- function(unit_gid = NULL, n_unit = 0) {
    unit_mode <- !is.null(unit_gid)
    if (unit_mode) unit_gid[is.na(unit_gid)] <- n_unit + 1
    unit_matrix <- function(g) Matrix::sparseMatrix(i = unit_gid[g], j = seq_along(g), x = 1,
      dims = c(n_unit + 1, length(g)))
    lines <- character(0)
    block_lines <- character(0)
    n_vec <- 0
    n_row <- 0
    for (ci in seq_along(comps)) {
      comp <- comps[[ci]]
      if (!is.null(mz) && mz$z_decl %in% comp) {
        if (length(comp) > 1) stop("marginalize: ", mz$z, " is inside a cycle of declarations")
        next
      }
      blk <- any(vapply(comp, in_block, logical(1)))
      single <- length(comp) == 1 && !(comp %in% self_ref)
      k <- comp[1]
      d <- decls[[k]]
      # 設限的 dinterval 宣告另外處理（censor_lines()）
      if (single && identical(d$distributionName, "dinterval")) next
      gids <- decl_gids(k)
      if (single && length(gids) == 0) next
      acc <- if (blk) "grp_vec" else if (unit_mode) "unit_vec" else "ll"
      g_name <- sprintf(if (!blk && unit_mode) ".U%d" else ".G%d", k)
      idx_names <- decl_index_names(d)
      value <- normalize_logistic(subst_lifted_chol(d$valueExpr, chol_map))
      if (blk) value <- subst_marg(value, mz)
      is_dcat <- identical(d$distributionName, "dcat")
      dcat_dens <- NULL
      if (single && is_dcat && all(m$isData(mp$graphID_2_nodeName[gids]))) dcat_dens <- dcat_vec_dens(d, value, cenv, dcat_sum_one)
      # dordlogit 也走同一條路（整行換成向量化的密度呼叫）
      is_ord <- d$distributionName %in% c("dordlogit", "dordprobit")
      if (single && is_ord && all(m$isData(mp$graphID_2_nodeName[gids]))) dcat_dens <- ordlogit_vec_dens(d, value, cenv)
      st <- expand_ranges(stmt_row(d, acc, g_name, dcat_dens), cenv)
      value_parts <- if (!is.null(dcat_dens)) {
        if (is_ord) as.list(dcat_dens)[-1] else list(dcat_dens)
      } else if (d$type == "stoch") as.list(value)[-1] else list(value)
      value_parts <- lapply(value_parts, expand_ranges, env = cenv)
      parts_vec <- all(vapply(value_parts, expr_vectorizable, logical(1))) &&
        expr_vectorizable(d$targetExpr)
      vec_ok <- single && (!is_dcat || !is.null(dcat_dens)) && parts_vec
      # 自我遞迴的決定性宣告（例如沿類別累加的 eta[p, i, k] <- eta[p, i, k - 1] + ...）：
      # 依相依深度分層，同一層的列互不相依，一層一行向量化。層數多（例如長時間序列）時仍逐列
      lev_plan <- NULL
      if (!vec_ok && !blk && length(comp) == 1 && comp %in% self_ref && d$type == "determ" && parts_vec &&
          length(gids) > 1) {
        lev_plan <- row_levels(gids, vf, vt)
        if (max(lev_plan) > 100) lev_plan <- NULL
      }
      if (!is.null(lev_plan)) {
        n_vec <- n_vec + 1
        rows_all <- mp$graphID_2_unrolledIndicesMatrixRow[gids]
        line <- character(0)
        for (lev in sort(unique(lev_plan))) {
          sub <- list()
          um <- d$unrolledIndicesMatrix[rows_all[lev_plan == lev], , drop = FALSE]
          for (ix in idx_names) {
            cname <- sprintf(".i%d_%s_L%d", k, ix, lev)
            assign(cname, as.integer(um[, index_col(d, ix)]), envir = cenv)
            sub[[ix]] <- as.name(cname)
          }
          line <- c(line, paste(deparse(vectorize_expr(st, sub), width.cutoff = 500), collapse = " "))
        }
      } else if (vec_ok) {
        n_vec <- n_vec + 1
        sub <- list()
        rows <- mp$graphID_2_unrolledIndicesMatrixRow[gids]
        if (length(idx_names) > 0) {
          um <- d$unrolledIndicesMatrix[rows, , drop = FALSE]
          for (ix in idx_names) {
            cname <- sprintf(".i%d_%s", k, ix)
            assign(cname, as.integer(um[, index_col(d, ix)]), envir = cenv)
            sub[[ix]] <- as.name(cname)
          }
        }
        if (blk && d$type == "stoch") {
          # 第 r 個節點屬於第 label 組：n_grp × n_rows 的 0/1 稀疏矩陣
          grp_mat <- Matrix::sparseMatrix(i = mz$label[gids], j = seq_along(gids), x = 1,
            dims = c(mz$n_grp, length(gids)))
          assign(g_name, grp_mat, envir = cenv)
        }
        if (!blk && unit_mode && d$type == "stoch") assign(g_name, unit_matrix(gids), envir = cenv)
        line <- paste(deparse(vectorize_expr(st, sub), width.cutoff = 500), collapse = " ")
      } else if (!is.null(mvn <- if (single && d$type == "stoch") mvn_group_plan(d, value, gids, mp, cenv))) {
        # 多變量常態分組：參數式子相同的列一次算
        n_vec <- n_vec + 1
        ukeys <- unique(mvn$keys)
        line <- character(0)
        for (gi in seq_along(ukeys)) {
          members <- which(mvn$keys == ukeys[gi])
          pl <- mvn$plan[members]
          xi <- do.call(rbind, lapply(pl, \(pp) as.matrix(expand.grid(pp$x_idx))))
          xi_name <- sprintf(".xi%d_%d", k, gi)
          assign(xi_name, if (ncol(xi) == 1) xi[, 1] else xi, envir = cenv)
          x_mat <- sprintf("matrix(%s[%s], ncol = %dL, byrow = TRUE)", deparse(mvn$var), xi_name, mvn$dim_x)
          arg_txt <- vapply(pl[[1]]$args, \(a) paste(deparse(a, width.cutoff = 500), collapse = " "), character(1))
          dens <- sprintf(".d_dmnorm_rows(x = %s, %s)", x_mat,
            paste(names(arg_txt), arg_txt, sep = " = ", collapse = ", "))
          if (blk) {
            gname_g <- sprintf(".G%d_%d", k, gi)
            assign(gname_g, Matrix::sparseMatrix(i = mz$label[gids[members]], j = seq_along(members), x = 1,
              dims = c(mz$n_grp, length(members))), envir = cenv)
            line <- c(line, sprintf(".lzk <- .lzk + as.vector(%s %%*%% %s)", gname_g, dens))
          } else if (unit_mode) {
            uname_g <- sprintf(".U%d_%d", k, gi)
            assign(uname_g, unit_matrix(gids[members]), envir = cenv)
            line <- c(line, sprintf(".llu <- .llu + as.vector(%s %%*%% %s)", uname_g, dens))
          } else {
            line <- c(line, sprintf(".ll <- .ll + sum(%s)", dens))
          }
        }
      } else {
        # 逐列：把分量內所有宣告的節點依圖順序排好
        n_row <- n_row + 1
        tab <- do.call(rbind, lapply(comp, \(kk) {
          g <- decl_gids(kk)
          if (length(g) == 0) return(NULL)
          data.frame(gid = g, decl = kk, row = mp$graphID_2_unrolledIndicesMatrixRow[g])
        }))
        if (is.null(tab)) next
        tab <- tab[order(tab$gid), ]
        if (blk) tab$grp <- mz$label[tab$gid]
        if (unit_mode) tab$unit <- unit_gid[tab$gid]
        tname <- sprintf(".rows%d", ci)
        assign(tname, tab, envir = cenv)
        branch <- vapply(comp, \(kk) {
          dd <- decls[[kk]]
          inames <- decl_index_names(dd)
          set_idx <- vapply(inames, \(ix) sprintf("%s <- .um%d[.r, %dL]", ix, kk, index_col(dd, ix)), character(1))
          if (length(inames) > 0) assign(sprintf(".um%d", kk), dd$unrolledIndicesMatrix, envir = cenv)
          body <- paste(c(set_idx, paste(deparse(stmt_row(dd, if (blk) "grp_row" else if (unit_mode) "unit_row" else "ll"), width.cutoff = 500),
            collapse = " ")), collapse = "; ")
          sprintf("if (.k == %dL) { %s }", kk, body)
        }, character(1))
        set_grp <- if (blk) sprintf(" .g <- %s$grp[.q];", tname) else if (unit_mode) sprintf(" .u <- %s$unit[.q];", tname) else ""
        line <- sprintf("for (.q in seq_len(nrow(%s))) { .k <- %s$decl[.q]; .r <- %s$row[.q];%s %s }",
          tname, tname, tname, set_grp, paste(branch, collapse = " else "))
      }
      if (blk) block_lines <- c(block_lines, line) else lines <- c(lines, line)
    }

    # 邊際化：z 的先驗 log p(z_i = k) 當每類的起點，跑區塊，再對 k 做 log-sum-exp
    lines <- c(lines, censor_lines(m, decls, chol_map, lv, cenv, mz, vars_est, unit_gid, n_unit + 1))
    if (!is.null(mz)) {
      dz <- decls[[mz$z_decl]]
      sub <- list()
      z_rows <- mp$graphID_2_unrolledIndicesMatrixRow[mz$z_gid]
      for (ix in decl_index_names(dz)) {
        cname <- sprintf(".iz_%s", ix)
        assign(cname, as.integer(dz$unrolledIndicesMatrix[z_rows, index_col(dz, ix)]), envir = cenv)
        sub[[ix]] <- as.name(cname)
      }
      if (isTRUE(mz$multi)) {
        # 每個屬性節點的 log p(z_ik = 狀態值)，按單位加總成每個聯合狀態的 log 先驗。
        # 機率寫成 ilogit/phi/icloglog(E) 時在 E 的尺度上算（見 dbern_logit 等）
        prob_z <- subst_link(as.list(dz$valueExpr)[["prob"]], lv)
        kind <- prob_link_kind(prob_z)
        dist_z <- if (is.na(kind)) ".d_dbern" else paste0(".d_dbern_", kind)
        arg_z <- if (is.na(kind)) prob_z else prob_z[[2]]
        arg_line <- paste(deparse(vectorize_expr(expand_ranges(arg_z, cenv), sub), width.cutoff = 500), collapse = " ")
        arg_name <- if (is.na(kind)) "prob" else "eta"
        assign(".zA", mz$state_tab, envir = cenv)
        assign(".zAn", mz$state_tab[, mz$attr_of, drop = FALSE], envir = cenv)
        assign(".Gz", Matrix::sparseMatrix(i = mz$label[mz$z_gid], j = seq_along(mz$z_gid), x = 1,
          dims = c(mz$n_grp, length(mz$z_gid))), envir = cenv)
        prior_lines <- c(
          sprintf(".zarg <- %s + numeric(%dL)", arg_line, length(mz$z_gid)),
          sprintf(".lpz <- lapply(seq_len(%dL), function(.kz) as.vector(.Gz %%*%% %s(x = .zAn[.kz, ], size = 1, %s = .zarg)))",
            mz$n_class, dist_z, arg_name))
        start_line <- "  .lzk <- .lpz[[.kz]]"
      } else {
        prob_k <- subst_range(subst_link(as.list(dz$valueExpr)[["prob"]], lv))
        prob_line <- paste(deparse(vectorize_expr(prob_k, sub), width.cutoff = 500), collapse = " ")
        prior_lines <- c(
          sprintf(".pz <- lapply(seq_len(%dL), function(.kz) %s + numeric(%dL))", mz$n_class, prob_line, mz$n_grp),
          ".pz_tot <- Reduce(`+`, .pz)")
        start_line <- "  .lzk <- log(.pz[[.kz]]) - log(.pz_tot)"
      }
      mask <- marg_mask(m, mp, mz, data)
      if (!is.null(mask)) {
        assign(".zmask", mask, envir = cenv)
        start_line <- c(start_line, "  .lzk <- .lzk + .zmask[, .kz]")
      }
      marg_lines <- c(
        prior_lines,
        sprintf(".lzs <- vector(\"list\", %dL)", mz$n_class),
        sprintf("for (.kz in seq_len(%dL)) {", mz$n_class),
        start_line,
        paste0("  ", block_lines),
        "  .lzs[[.kz]] <- .lzk",
        "}",
        ".lz <- Reduce(RTMB::logspace_add, .lzs)",
        if (unit_mode) ".llu <- .llu + as.vector(.Uz %*% .lz)" else ".ll <- .ll + sum(.lz)",
        # 每人的類別後驗機率，obj$report()$post_class 取得（N × K）
        "post_class <- do.call(cbind, lapply(.lzs, function(v) exp(v - .lz)))",
        "RTMB::REPORT(post_class)")
      if (unit_mode) {
        z_first <- mz$z_gid[match(seq_len(mz$n_grp), mz$label[mz$z_gid])]
        assign(".Uz", unit_matrix(z_first), envir = cenv)
      }
      lines <- c(lines, marg_lines)
    }
    list(lines = lines, n_vec = n_vec, n_row = n_row)
  }
  gl <- gen_lines()
  lines <- gl$lines
  n_vec <- gl$n_vec
  n_row <- gl$n_row

  # 參數寫入與 AD 初始化
  model_vars <- setdiff(m$getVarNames(includeLogProb = FALSE), setdiff(names(data), vars_est))
  # 只出現在右邊、沒有宣告的名稱（例如 pi）不是模式變數：不要初始化成 0，讓它從環境取值
  target_vars <- unique(vapply(decls, \(d) all.vars(d$targetExpr)[1], character(1)))
  model_vars <- intersect(model_vars, union(target_vars, vars_est))
  init_vals <- lapply(setNames(model_vars, model_vars), \(v) {
    x <- m[[v]]
    x[is.na(x)] <- 0
    x
  })
  # 連結尺度的決定性變數（見 link_vars）：改存 X__logit／X__log，用同樣形狀的陣列
  lv_used <- intersect(names(lv), model_vars)
  for (v in lv_used) {
    init_vals[[link_name(v, lv)]] <- init_vals[[v]] * 0
    init_vals[[v]] <- NULL
  }
  model_vars <- c(setdiff(model_vars, names(lv)), link_name(lv_used, lv))
  assign(".init", init_vals, envir = cenv)
  assign(".idx", idx, envir = cenv)
  head_lines <- vapply(model_vars, \(v) sprintf("%s <- RTMB::AD(.init[[\"%s\"]])", v, v), character(1))
  # 正定矩陣參數：每個多變量節點一段
  pd_info <- lapply(setNames(pd_par, pd_par), \(v) {
    nodes <- m$expandNodeNames(v)
    lapply(nodes, \(nd) {
      pos <- node_index(m, v, m$expandNodeNames(nd, returnScalarComponents = TRUE))
      p <- round(sqrt(length(pos)))
      lt <- which(lower.tri(diag(p), diag = TRUE))
      list(pos = pos, p = p, lt = lt, dg = which(lt %in% ((seq_len(p) - 1) * (p + 1) + 1)))
    })
  })
  assign(".pd", pd_info, envir = cenv)
  # ddirch 的參數（fixed 裡的機率向量）：每個節點 K 個元素只有 K - 1 個自由度。
  # 逐元素估計時總和不受限制，dcat 又會自己正規化，估計值因此不在單純形上（實測總和 0.84）。
  # 改用加法對數比 p = (exp(th), 1) / sum：K - 1 個參數，Jacobian 是 sum(log p)
  simplex_par <- Filter(\(v) {
    nd <- m$expandNodeNames(v)
    nd <- nd[m$isStoch(nd)]
    length(nd) > 0 && all(vapply(nd, m$getDistribution, character(1)) == "ddirch")
  }, setdiff(fixed, pd_par))
  bad_log <- intersect(simplex_par, log_par)
  if (length(bad_log) > 0) {
    stop("jaba: `", bad_log[1], "` has a ddirch() prior and is estimated on the simplex automatically; ",
      "remove it from `log_par`", call. = FALSE)
  }
  bad_map <- intersect(simplex_par, names(map))
  if (length(bad_map) > 0) stop("jaba: `map` is not supported for the ddirch() parameter `", bad_map[1], "`", call. = FALSE)
  sx_info <- lapply(setNames(simplex_par, simplex_par), \(v) {
    nodes <- m$expandNodeNames(v)
    nodes <- nodes[m$isStoch(nodes)]
    lapply(nodes, \(nd) node_index(m, v, m$expandNodeNames(nd, returnScalarComponents = TRUE)))
  })
  assign(".sx", sx_info, envir = cenv)
  par_lines <- vapply(vars_est, \(v) {
    if (v %in% simplex_par) {
      off <- 0
      blocks <- character(0)
      for (b in seq_along(sx_info[[v]])) {
        n_th <- length(sx_info[[v]][[b]]) - 1
        blocks <- c(blocks, sprintf(paste0(".e <- c(exp(pars[[\"%s\"]][%d:%d]), 1); .s <- .e / sum(.e); ",
          ".jac <- .jac + sum(log(.s)); %s[.sx[[\"%s\"]][[%d]]] <- .s"), v, off + 1, off + n_th, v, v, b))
        off <- off + n_th
      }
      return(paste(blocks, collapse = "; "))
    }
    if (v %in% pd_par) {
      blocks <- vapply(seq_along(pd_info[[v]]), \(b) {
        bi <- pd_info[[v]][[b]]
        n_th <- length(bi$lt)
        off <- (b - 1) * n_th
        # Jacobian（Σ = L Lᵀ，L 的對角在 log 尺度）：p log 2 + Σ_i (p − i + 2) log L_ii，和 Stan 的共變異矩陣轉換相同
        jac_coef <- paste(bi$p - seq_len(bi$p) + 2, collapse = ", ")
        sprintf(paste0(".th <- pars[[\"%s\"]][%d:%d]; ",
          ".jac <- .jac + %d * log(2) + sum(c(%s) * .th[.pd[[\"%s\"]][[%d]]$dg]); ",
          ".th[.pd[[\"%s\"]][[%d]]$dg] <- exp(.th[.pd[[\"%s\"]][[%d]]$dg]); ",
          ".L <- RTMB::AD(matrix(0, %dL, %dL)); .L[.pd[[\"%s\"]][[%d]]$lt] <- .th; ",
          "%s[.pd[[\"%s\"]][[%d]]$pos] <- as.vector(.L %%*%% t(.L))"),
          v, off + 1, off + n_th, bi$p, jac_coef, v, b, v, b, v, b, bi$p, bi$p, v, b, v, v, b)
      }, character(1))
      return(paste(blocks, collapse = "; "))
    }
    if (v %in% log_par) {
      sprintf(".jac <- .jac + sum(pars[[\"%s\"]]); %s[.idx[[\"%s\"]]] <- exp(pars[[\"%s\"]])", v, v, v, v)
    } else {
      sprintf("%s[.idx[[\"%s\"]]] <- pars[[\"%s\"]]", v, v, v)
    }
  }, character(1))
  tail_line <- if (bayes) "-.ll - .jac" else "-.ll"
  code_text <- c("function(pars) {", "  .ll <- 0", "  .jac <- 0", paste0("  ", head_lines),
    paste0("  ", par_lines), paste0("  ", lines), paste0("  ", tail_line), "}")
  f <- eval(parse(text = code_text), envir = cenv)
  sec_gen <- proc.time()[["elapsed"]] - t_gen

  par0 <- lapply(setNames(vars_est, vars_est), \(v) {
    if (v %in% simplex_par) {
      th <- unlist(lapply(sx_info[[v]], \(pos) {
        p <- as.numeric(m[[v]])[pos]
        if (anyNA(p) || any(p <= 0)) {
          stop("jaba: `", v, "` (ddirch) needs positive starting values in `inits`", call. = FALSE)
        }
        log(p[-length(p)] / p[length(p)])
      }))
      return(th)
    }
    if (v %in% pd_par) {
      th <- unlist(lapply(pd_info[[v]], \(bi) {
        mat <- matrix(as.numeric(m[[v]])[bi$pos], bi$p, bi$p)
        low <- t(chol(mat))
        out <- low[bi$lt]
        out[bi$dg] <- log(out[bi$dg])
        out
      }))
      return(th)
    }
    x <- as.numeric(m[[v]])[idx[[v]]]
    # random 與 sr 沒給 inits 時從 0 開始（內層每次評估都會重新找眾數或加總）
    if (v %in% c(random, sr)) x[is.na(x)] <- 0
    if (v %in% log_par) log(x) else x
  })
  check_start(par0, log_par)
  # sr_adaptive：先用 Laplace 錄帶，jaba_ml() 再換成適應性 Gauss–Hermite（見 adaptive_obj()）
  check_latent_support(m, sr, random, sr_grid, sr_adaptive)
  if (is.null(integrate) && !sr_adaptive) check_sr_memory(m, sr, random, sr_grid)
  integ <- NULL
  if (length(sr) > 0 && !sr_adaptive) {
    grids <- lapply(setNames(sr, sr), \(v) sr_grid_of(sr_grid, v))
    integ <- setNames(lapply(grids, \(g) TMB::SR(g)), sr)
  }
  if (!is.null(integrate)) integ <- integrate
  t1 <- proc.time()[["elapsed"]]
  # 錄帶出錯時印出產生的程式，方便找是哪一行
  obj <- withCallingHandlers(
    RTMB::MakeADFun(f, par0, random = if (length(c(random, sr)) > 0) c(random, sr) else NULL,
      integrate = integ, map = map, silent = silent),
    error = function(e) message("jaba: taping failed; generated code:\n", paste(code_text, collapse = "\n")))
  sec_tape <- proc.time()[["elapsed"]] - t1
  # NA 的常數（例如沒建模的共變數）會讓目標函數變 NA：指出是哪個
  if (!is.finite(obj$fn(obj$par))) {
    na_const <- names(constants)[vapply(constants, \(x) is.numeric(x) && anyNA(x), logical(1))]
    na_const <- intersect(na_const, all.vars(code))
    if (length(na_const) > 0) {
      stop("jaba: the objective is NA at the start, and constants ", paste(na_const, collapse = ", "),
        " contain NA. A covariate with missing values must be modeled (x[i] ~ dnorm(...)) and passed as data, ",
        "or the rows with missing values removed.", call. = FALSE)
    }
  }
  # 逐單位的對數概似函數（正號，長度 n_unit + 1），由 jaba_casewise() 依單位標記產生
  make_unit_f <- function(unit_gid, n_unit) {
    gu <- gen_lines(unit_gid, n_unit)
    txt <- c("function(pars) {", "  .ll <- 0", "  .jac <- 0", sprintf("  .llu <- numeric(%dL)", n_unit + 1),
      paste0("  ", head_lines), paste0("  ", par_lines), paste0("  ", gu$lines), "  .llu", "}")
    eval(parse(text = txt), envir = cenv)
  }
  list(obj = obj, model = m, f = f, make_unit_f = make_unit_f, code_text = code_text, sec_parse = sec_parse, sec_gen = sec_gen,
    sec_tape = sec_tape, n_nodes = length(calc_nodes), n_vec = n_vec, n_row = n_row, idx = idx, simplex_par = simplex_par)
}

# 同一個宣告內的相依深度：沒有同宣告父節點的列在第 1 層，其餘是父節點最深一層 + 1。
# nimble 的 graphID 依拓撲排序，所以邊照起點由小到大處理一次就夠
row_levels <- function(gids, vf, vt) {
  inside <- vf %in% gids & vt %in% gids
  ef <- vf[inside]
  et <- vt[inside]
  ord <- order(ef)
  ef <- ef[ord]
  et <- et[ord]
  pos_f <- match(ef, gids)
  pos_t <- match(et, gids)
  lev <- rep(1L, length(gids))
  for (j in seq_along(ef)) {
    lev[pos_t[j]] <- max(lev[pos_t[j]], lev[pos_f[j]] + 1L)
  }
  lev
}

# 這個 R 行程到目前為止的峰值記憶體（Linux）（MB，/proc 的 VmHWM）
peak_mb <- function() {
  if (!file.exists("/proc/self/status")) return(NA_real_)
  st <- readLines("/proc/self/status")
  kb <- as.numeric(gsub("[^0-9]", "", grep("^VmHWM", st, value = TRUE)))
  round(kb / 1024)
}


# 類別定義在模式物件還活著時都要留著（方法是第一次用到才裝進物件，欄位賦值也要查類別）。
# 模式物件被回收時，finalizer 只把類別名稱記進待清單；GC 可能發生在 setClass() 進行中，
# 那時呼叫 removeClass() 會弄壞 methods 的狀態。真正的移除留到下一次建模式前（安全時間點）
.jaba_pending <- new.env(parent = emptyenv())
.jaba_pending$classes <- character()

release_nimble_classes <- function(m, class_new) {
  classes <- sub("^\\.__C__", "", class_new)
  reg.finalizer(as.environment(m), function(e) {
    .jaba_pending$classes <- c(.jaba_pending$classes, classes)
  })
  invisible()
}

remove_pending_classes <- function() {
  classes <- .jaba_pending$classes
  .jaba_pending$classes <- character()
  for (cl in classes) suppressWarnings(try(methods::removeClass(cl, where = globalenv()), silent = TRUE))
  invisible(length(classes))
}

# 解析 BUGS 碼成 nimble 模式（不編譯）
make_nimble_model <- function(code, constants, data, inits) {
  t0 <- proc.time()[["elapsed"]]
  # userEnv 預設是呼叫者的框架；nimble 會把模式留在全域登記，
  # 框架因此回收不了，連帶 obj 與內層帶子一直佔著記憶體（實測每個模式約 1 GB）。改指到 globalenv。
  # nimble 不論 userEnv 為何，每個模式都在 globalenv 定義幾個 R5 類別（.__C__...），methods 的
  # .classTable 也會快取一份；不清掉會留在使用者的工作區，每個模式約 4 MB 回收不了。
  # 模式物件被回收後，下一次建模式時用 removeClass() 連快取一起移除（rm() 清不到快取）
  remove_pending_classes()
  ensure_jaba_dists(code)
  class_before <- ls(globalenv(), all.names = TRUE, pattern = "^\\.__C__")
  m <- tryCatch(suppressMessages(nimble::nimbleModel(code, constants = constants, data = data, inits = inits,
    check = FALSE, calculate = FALSE, userEnv = globalenv())), error = function(e) {
    # nimble 的訊息（「is indexing information provided via 'constants'?」）不好懂：直接說缺了哪個大小
    absent <- setdiff(loop_size_names(code), c(names(data), names(constants)))
    if (length(absent) > 0) {
      stop(sprintf("jaba: the loop size %s is not given; add it to `data`, for example %s = nrow(...)",
        paste(absent, collapse = ", "), absent[1]), call. = FALSE)
    }
    # 變數名稱是 C++ 保留字（int、if、for、double 等）：nimble 拒收
    if (grepl("conflicts with C\\+\\+ keywords", conditionMessage(e))) {
      word <- sub(".*keywords: *([A-Za-z_]+).*", "\\1", conditionMessage(e))
      stop(sprintf("jaba: `%s` cannot be a variable name (it is reserved in C++, which nimble uses); rename it in the code and in `data`, for example %s_ ",
        word, word), call. = FALSE)
    }
    stop(e)
  })
  class_new <- setdiff(ls(globalenv(), all.names = TRUE, pattern = "^\\.__C__"), class_before)
  release_nimble_classes(m, class_new)
  list(m = m, sec = proc.time()[["elapsed"]] - t0)
}

# for 迴圈範圍裡用到的名稱（例如 1:N 的 N）
loop_size_names <- function(code) {
  out <- character()
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (identical(e[[1]], as.name("for"))) out <<- c(out, all.vars(e[[3]]))
    for (a in call_args(e)) walk(a)
  }
  walk(code)
  unique(out)
}

# nimble 節點名稱 → 變數內的線性位置
node_index <- function(m, var, nodes) {
  dims <- dim(m[[var]])
  if (is.null(dims)) dims <- length(m[[var]])
  if (all(nodes == var)) return(seq_len(prod(dims)))
  idx_txt <- sub("^[^[]+\\[(.*)\\]$", "\\1", nodes)
  sub_mat <- do.call(rbind, lapply(strsplit(idx_txt, ","), \(s) as.integer(trimws(s))))
  if (length(dims) == 1) return(as.vector(sub_mat))
  as.vector(1 + (sub_mat - 1) %*% cumprod(c(1, dims[-length(dims)])))
}

# 分層的輸入檢查：名稱存在、各層互斥、log_par／pd_par 屬於 fixed、
# 影響資料的隨機節點都有放進某一層（否則會被當成常數，固定在 inits 的值）
check_layers <- function(m, data, fixed, random, sr, marginalize, log_par, pd_par) {
  var_names <- m$getVarNames(includeLogProb = FALSE)
  var_names <- var_names[!startsWith(var_names, "lifted_")]
  layers <- list(fixed = fixed, random = random, sr = sr, marginalize = marginalize, log_par = log_par,
    pd_par = pd_par)
  for (lay in names(layers)) {
    bad <- setdiff(layers[[lay]], var_names)
    if (length(bad) > 0) {
      stop(sprintf("jaba: `%s` names %s, which is not a variable of the BUGS code. Variables: %s",
        lay, paste(bad, collapse = ", "), paste(sort(setdiff(var_names, names(data))), collapse = ", ")),
        call. = FALSE)
    }
  }
  # 邊際化的變數若有觀測值，那些人的類別已知，不能再對它加總（之前會靜靜地全部加總）
  # 邊際化的變數可以部分觀測（缺失的類別預測變項）：觀測到的單位只取那一類（見 marg_mask()）。
  # 全部觀測到時沒有東西可加總
  obs_marg <- intersect(marginalize, names(data))
  full_marg <- obs_marg[vapply(obs_marg, \(v) !anyNA(data[[v]]), logical(1))]
  if (length(full_marg) > 0) {
    stop(sprintf(paste0("jaba: `marginalize` variable %s is fully observed in `data`, so there is nothing to sum ",
      "over; remove it from `marginalize`"), paste(full_marg, collapse = ", ")), call. = FALSE)
  }
  main <- layers[c("fixed", "random", "sr", "marginalize")]
  for (a in 1:3) {
    for (b in (a + 1):4) {
      both <- intersect(main[[a]], main[[b]])
      if (length(both) > 0) {
        stop(sprintf("jaba: %s is in both `%s` and `%s`; put each variable in one layer",
          paste(both, collapse = ", "), names(main)[a], names(main)[b]), call. = FALSE)
      }
    }
  }
  for (lay in c("log_par", "pd_par")) {
    outside <- setdiff(layers[[lay]], fixed)
    if (length(outside) > 0) {
      stop(sprintf("jaba: `%s` must be a subset of `fixed`; %s is not in `fixed`", lay,
        paste(outside, collapse = ", ")), call. = FALSE)
    }
  }
  both_tr <- intersect(log_par, pd_par)
  if (length(both_tr) > 0) stop("jaba: ", paste(both_tr, collapse = ", "), " is in both `log_par` and `pd_par`",
    call. = FALSE)
  placed <- unlist(main)
  stoch_nodes <- m$getNodeNames(stochOnly = TRUE, includeData = FALSE)
  stoch_vars <- unique(sub("\\[.*$", "", stoch_nodes))
  loose <- setdiff(stoch_vars, c(placed, names(data)))
  # 不影響資料的節點（例如預測用的 y_new）不必分層：它們的密度積分為 1
  affects_data <- vapply(loose, \(v) length(m$getDependencies(v, dataOnly = TRUE, downstream = TRUE)) > 0,
    logical(1))
  loose <- loose[affects_data]
  if (length(loose) > 0) {
    stop(sprintf(paste0("jaba: %s has a prior in the BUGS code but is in no layer, so it would be held ",
      "at its inits value. Put it in `fixed`, `random`, `sr` or `marginalize`, or pass it in `constants` ",
      "if it is meant to be known"), paste(loose, collapse = ", ")), call. = FALSE)
  }
  # 只有部分元素有先驗的變數（b[1] ~ dnorm(...)，但模型也用到 b[2]）：沒有先驗的元素不是節點，
  # 會靜靜地固定在 inits 的值，印出來卻還是「estimated」
  rhs_only <- setdiff(m$getNodeNames(includeRHSonly = TRUE), m$getNodeNames())
  rhs_only <- rhs_only[!m$isData(rhs_only)]
  rhs_var <- sub("\\[.*$", "", rhs_only)
  half <- rhs_only[rhs_var %in% intersect(placed, stoch_vars)]
  if (length(half) > 0) {
    stop(sprintf(paste0("jaba: %s %s used in the model but %s no prior, while other elements of %s do. ",
      "Without a prior it would be held at its inits value. Give every element a prior (for example in a loop), ",
      "or pass the known elements as data"), paste(head(half, 5), collapse = ", "),
      if (length(half) > 1) "are" else "is", if (length(half) > 1) "have" else "has",
      paste(unique(sub("\\[.*$", "", half)), collapse = ", ")), call. = FALSE)
  }
  # 決定性變數也一樣：mu[1] <- a，但模型也用到 mu[2]。沒有定義的元素會是 0（實測：收斂碼 0、沒有警告）
  determ_nodes <- m$getNodeNames(determOnly = TRUE)
  determ_vars <- unique(sub("\\[.*$", "", determ_nodes))
  determ_vars <- determ_vars[!startsWith(determ_vars, "lifted_")]
  # 其餘元素是待估參數（a[1] <- 1 而 a[2:J] 在 fixed）的不算
  half_d <- rhs_only[rhs_var %in% setdiff(determ_vars, c(names(data), placed))]
  if (length(half_d) > 0) {
    stop(sprintf(paste0("jaba: %s %s used in the model but never defined, while other elements of %s are ",
      "defined with <-. Undefined elements would be 0. Define every element that is used (for example in a ",
      "loop), or pass the known elements as data"), paste(head(half_d, 5), collapse = ", "),
      if (length(half_d) > 1) "are" else "is", paste(unique(sub("\\[.*$", "", half_d)), collapse = ", ")),
      call. = FALSE)
  }
  invisible(TRUE)
}

# 潛在變數節點的支撐：分配本身（正值分配、dbeta、dunif）與 T(L, U) 的界
# T() 的界不是常數時 lo/hi 是 NA（有界，但不知道在哪）
node_support <- function(m, nd) {
  dist <- m$getDistribution(nd)
  lo <- -Inf
  hi <- Inf
  if (dist %in% positive_dists) lo <- 0
  if (dist == "dbeta") {
    lo <- 0
    hi <- 1
  }
  if (dist == "dunif") {
    lo <- tryCatch(as.numeric(m$getParam(nd, "min")), error = function(e) NA_real_)
    hi <- tryCatch(as.numeric(m$getParam(nd, "max")), error = function(e) NA_real_)
  }
  di <- tryCatch(m$getDeclInfo(nd)[[1]], error = function(e) NULL)
  truncated <- !is.null(di) && isTRUE(di$truncated)
  if (truncated) {
    va <- as.list(di$valueExpr)
    bound_of <- function(b) {
      if (is.null(b)) return(NULL)
      if (is.numeric(b)) return(as.numeric(b))
      NA_real_
    }
    tl <- bound_of(va$lower_)
    tu <- bound_of(va$upper_)
    if (!is.null(tl)) lo <- if (is.na(tl)) NA_real_ else max(lo, tl)
    if (!is.null(tu)) hi <- if (is.na(tu)) NA_real_ else min(hi, tu)
  }
  list(dist = dist, lo = lo, hi = hi, truncated = truncated)
}

# 潛在變數的支撐：
# - 固定格點的 sr：格點要落在支撐內（含 T() 的界），否則格點加總在支撐外也加了密度
#   （T(dnorm(0, 1), 0, ) 的密度式在負值也是正的：實測 -logLik 41.05，正確值 48.92）
# - random（Laplace）與適應性求積：在整條實數線上積分。T() 截斷與 dunif 的密度式在支撐外不是 0，
#   積出來是錯的：拒絕
check_latent_support <- function(m, sr, random, sr_grid, sr_adaptive) {
  stoch_nodes <- function(v) {
    nodes <- m$expandNodeNames(v)
    nodes[m$isStoch(nodes) & !m$isData(nodes)]
  }
  whole_line <- c(random, if (sr_adaptive) sr)
  for (v in whole_line) {
    for (nd in stoch_nodes(v)) {
      sp <- node_support(m, nd)
      if (sp$truncated || sp$dist == "dunif") {
        how <- if (v %in% random) "the Laplace approximation" else "adaptive quadrature"
        what <- if (sp$truncated) sprintf("a truncated %s prior, T()", sp$dist) else "a dunif() prior"
        stop(sprintf(paste0("jaba: `%s` has %s; %s integrates over the whole real line, where this density is ",
          "not zero outside its range, so the likelihood would be wrong. Put `%s` in `sr` with a fixed grid ",
          "inside its range (latent = list(sr = \"%s\"), sr_grid = ...), or write it as a transformation of an ",
          "unbounded variable"), v, what, how, v, v), call. = FALSE)
      }
    }
  }
  if (sr_adaptive) return(invisible(TRUE))
  for (v in sr) {
    grid <- sr_grid_of(sr_grid, v)
    if (is.null(grid)) next
    for (nd in stoch_nodes(v)) {
      sp <- node_support(m, nd)
      if (is.na(sp$lo) || is.na(sp$hi)) {
        stop(sprintf(paste0("jaba: `%s` has a truncation T() whose bounds are not constants; the sr grid cannot ",
          "be checked against them. Give the bounds as numbers"), v), call. = FALSE)
      }
      if (min(grid) < sp$lo || max(grid) > sp$hi) {
        stop(sprintf(paste0("jaba: the sr grid [%g, %g] for `%s` goes outside the support [%g, %g] of its ",
          "%s prior%s; give `sr_grid` inside the support"), min(grid), max(grid), v, sp$lo, sp$hi, sp$dist,
          if (sp$truncated) " with T()" else ""), call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

# sr 和 random 混用時的記憶體預估
# 只有 sr 時，記憶體隨資料筆數成長，和格點數無關（2PL 實測每筆約 90 bytes）。
# sr 和 random 混用時，內層 Laplace 的 Hessian 要在每個 sr 單位的每個格點上算一次，
# 記憶體約為 sr 單位數 × 格點數 × (n + r²) × 280 bytes，n 是一個 sr 單位的資料筆數，
# r 是它碰到的 random 元素數（實測：交叉 2PL r = J，巢狀 θ 在學校效果下 r = 1；
# P 100–2000、J 10–20、Q 30–120，常數 250–330 bytes）
sr_memory_gb <- function(m, sr, random, sr_grid, n_probe = 20) {
  if (length(sr) == 0 || length(random) == 0) return(0)
  random_nodes <- m$expandNodeNames(random, returnScalarComponents = TRUE)
  total <- 0
  for (v in sr) {
    grid <- sr_grid_of(sr_grid, v)
    if (is.null(grid)) next
    n_grid <- length(grid) - 1
    nodes <- m$expandNodeNames(v)
    probe <- unique(nodes[round(seq(1, length(nodes), length.out = min(n_probe, length(nodes))))])
    cost <- vapply(probe, \(nd) {
      deps <- m$getDependencies(nd, self = FALSE, stochOnly = TRUE)
      parents <- m$getParents(c(nd, deps), stochOnly = TRUE)
      parents <- m$expandNodeNames(parents, returnScalarComponents = TRUE)
      r <- length(intersect(parents, random_nodes))
      length(deps) + r^2
    }, numeric(1))
    total <- total + length(nodes) * n_grid * mean(cost) * 280
  }
  total / 1024^3
}

# 可用記憶體（GB，Linux 的 MemAvailable）；讀不到時回傳 NA
available_gb <- function() {
  if (!file.exists("/proc/meminfo")) return(NA_real_)
  info <- readLines("/proc/meminfo")
  kb <- as.numeric(gsub("[^0-9]", "", grep("^MemAvailable", info, value = TRUE)))
  if (length(kb) == 0) return(NA_real_)
  kb / 1024^2
}

# 預估超過可用記憶體的一半（讀不到時超過 8 GB）就警告；TMB 在記憶體不足時只會回傳 NaN
check_sr_memory <- function(m, sr, random, sr_grid) {
  need <- sr_memory_gb(m, sr, random, sr_grid)
  avail <- available_gb()
  limit <- if (is.na(avail)) 8 else avail / 2
  if (need > limit) {
    avail_txt <- if (is.na(avail)) "" else sprintf("; about %.1f GB is available", avail)
    warning(sprintf(paste0("jaba: the Laplace layer (`random`) sits on top of the sr layer, which needs about ",
      "%.1f GB%s. If memory runs out, TMB returns NaN and the fit fails. Use a coarser or narrower `sr_grid`, ",
      "or move `%s` to `random`."), need, avail_txt, paste(sr, collapse = "`, `")), call. = FALSE)
  }
  invisible(need)
}

# 起始值檢查：缺 inits 的會是 NA；log_par 需要正的起始值
check_start <- function(par0, log_par) {
  for (v in names(par0)) {
    x <- par0[[v]]
    if (any(is.na(x))) {
      stop(sprintf("jaba: `%s` has missing starting values; give them in `inits`%s", v,
        if (v %in% log_par) " (positive, because it is in `log_par`)" else ""), call. = FALSE)
    }
    if (any(!is.finite(x))) {
      stop(sprintf("jaba: `%s` has a non-finite starting value%s", v,
        if (v %in% log_par) "; `log_par` variables need positive inits" else ""), call. = FALSE)
    }
  }
  invisible(TRUE)
}

# 截斷 T(L, U) 的 log(F(U) - F(L))。L、U 可以是常數或式子；F(-Inf) = 0、F(Inf) = 1 直接代入。
# t 分配沒有 AD 版的累積分配函數，只接受以位置參數為界的半邊截斷（半 t 先驗），此時是 log(1/2)
trunc_log_mass <- function(dist, args, d) {
  lo <- args$lower_
  hi <- args$upper_
  is_const <- function(b, val) is.numeric(b) && length(b) == 1 && b == val
  lo_none <- is_const(lo, -Inf) || (is_const(lo, 0) && dist %in% c("dgamma", "dexp", "dexp_nimble", "dweib", "dlnorm", "dbeta"))
  hi_none <- is_const(hi, Inf) || (is_const(hi, 1) && dist == "dbeta")
  if (dist %in% c("dt", "dt_nonstandard")) {
    if (lo_none && hi_none) return(NULL)
    same_mu <- function(b) identical(b, args$mu)
    if ((same_mu(lo) && hi_none) || (lo_none && same_mu(hi))) return(log(0.5))
    stop("jaba: T() on dt() is supported only as a half-t at its location (e.g. dt(0, 1, 3) T(0, )): ",
      deparse(d$code)[1], call. = FALSE)
  }
  cdf <- function(q) dist_cdf(dist, args, q, d, "T()")
  if (lo_none && hi_none) return(NULL)
  mass <- if (lo_none) cdf(hi) else if (hi_none) call("-", 1, cdf(lo)) else call("-", cdf(hi), cdf(lo))
  call("log", mass)
}

# 累積分配函數 F(q) 的式子（截斷與設限共用）
dist_cdf <- function(dist, args, q, d, what) {
  switch(dist,
    dnorm = call("pnorm", q, args$mean, args$sd),
    dlnorm = call("pnorm", call("log", q), args$meanlog, args$sdlog),
    dlogis = call("plogis", q, args$location, args$scale),
    dgamma = as.call(list(as.name("pgamma"), q, args$shape, scale = args$scale)),
    dexp = , dexp_nimble = call("pexp", q, args$rate),
    dweib = call("pweibull", q, args$shape, args$scale),
    dbeta = call("pbeta", q, args$shape1, args$shape2),
    dshash = call("pnorm", call("sinh", call("-", call("*", args$tau, call("asinh",
      call("/", call("-", q, args$mu), args$sigma))), args$nu))),
    stop("jaba: ", what, " is not supported for ", dist, ": ", deparse(d$code)[1], call. = FALSE))
}

# 設限資料（JAGS／nimble 的 dinterval）：
#   y[i] ~ dnorm(mu[i], sd = s)
#   c[i] ~ dinterval(y[i], cut[i, 1:2])
# y 觀測到的列照常算密度（dinterval 的機率是 1）；y 是 NA 的列換成區間機率
# log(F(上界) - F(下界))，界限由觀測的 c 與 cut 決定（nimble 的定義：c = 0 若 y <= cut[1]，
# c = k 若 cut[k] < y <= cut[k + 1]，c = K 若 y > cut[K]）。左設限、右設限、區間設限分三行向量化
censor_lines <- function(m, decls, chol_map, lv, cenv, mz, vars_est, unit_gid = NULL, unit_dim = 0) {
  out <- character(0)
  dk <- which(vapply(decls, \(d) identical(d$distributionName, "dinterval"), logical(1)))
  for (k in dk) {
    d <- decls[[k]]
    args <- as.list(d$valueExpr)[-1]
    t_expr <- args[[1]]
    c_expr <- args[[2]]
    y_var <- all.vars(t_expr)[1]
    if (!is.call(t_expr) || !identical(t_expr[[1]], as.name("["))) {
      stop("jaba: dinterval() needs an indexed variable as its first argument: ", deparse(d$code)[1], call. = FALSE)
    }
    yk <- which(vapply(decls, \(dd) dd$type == "stoch" && identical(all.vars(dd$targetExpr)[1], y_var), logical(1)))
    if (length(yk) != 1) stop("jaba: dinterval(): `", y_var, "` needs exactly one `~` declaration", call. = FALSE)
    if (y_var %in% vars_est) stop("jaba: the censored variable `", y_var, "` must be data, not in a layer", call. = FALSE)
    dy <- decls[[yk]]
    y_tgt <- dy$targetExpr
    y_idx <- as.list(y_tgt)[-(1:2)]
    if (!all(vapply(y_idx, is.name, logical(1))) || length(y_idx) != length(t_expr) - 2) {
      stop("jaba: dinterval(): write `", y_var, "` with loop indices only (", deparse(y_tgt), ")", call. = FALSE)
    }
    if (!is.null(mz) && k %in% mz$block_decl) stop("jaba: dinterval() inside a marginalized block is not supported")
    # 每列：t 對應的節點是否缺失、觀測的區間與界限
    um <- d$unrolledIndicesMatrix
    idx_names <- decl_index_names(d)
    env_vals <- new.env(parent = cenv)
    for (v in setdiff(all.vars(c(t_expr, c_expr, d$targetExpr)), idx_names)) {
      if (!exists(v, envir = cenv, inherits = FALSE)) assign(v, m[[v]], envir = env_vals)
    }
    rows <- lapply(seq_len(max(nrow(um), 1)), \(r) {
      for (ix in idx_names) assign(ix, um[r, index_col(d, ix)], envir = env_vals)
      y_node <- paste0(y_var, "[", paste(vapply(as.list(t_expr)[-(1:2)], \(e) eval(e, env_vals), numeric(1)),
        collapse = ", "), "]")
      list(na = !m$isData(y_node), cval = eval(d$targetExpr, env_vals), cuts = eval(c_expr, env_vals), node = y_node)
    })
    na_rows <- which(vapply(rows, `[[`, logical(1), "na"))
    if (length(na_rows) == 0) next
    lo <- vapply(rows[na_rows], \(r) if (r$cval == 0) -Inf else r$cuts[r$cval], numeric(1))
    hi <- vapply(rows[na_rows], \(r) if (r$cval >= length(r$cuts)) Inf else r$cuts[r$cval + 1], numeric(1))
    if (anyNA(c(lo, hi))) stop("jaba: dinterval(): the observed `", all.vars(d$targetExpr)[1], "` must be data without NA where `", y_var, "` is missing", call. = FALSE)
    # y 的分配與參數，y 的索引換成 dinterval 裡 t 的下標
    yv <- subst_link(normalize_logistic(subst_lifted_chol(dy$valueExpr, chol_map)), lv)
    y_dist <- dy$distributionName
    sub_y <- setNames(as.list(t_expr)[-(1:2)], vapply(y_idx, as.character, character(1)))
    y_args <- lapply(as.list(yv)[-1], \(e) do.call(substitute, list(e, sub_y)))
    group <- ifelse(is.infinite(lo), "left", ifelse(is.infinite(hi), "right", "interval"))
    for (gname in unique(group)) {
      sel <- na_rows[group == gname]
      sub <- list()
      for (ix in idx_names) {
        cname <- sprintf(".ci%d_%s_%s", k, ix, gname)
        assign(cname, as.integer(um[sel, index_col(d, ix)]), envir = cenv)
        sub[[ix]] <- as.name(cname)
      }
      lo_name <- as.name(sprintf(".clo%d_%s", k, gname))
      hi_name <- as.name(sprintf(".chi%d_%s", k, gname))
      assign(as.character(lo_name), lo[group == gname], envir = cenv)
      assign(as.character(hi_name), hi[group == gname], envir = cenv)
      f_hi <- dist_cdf(y_dist, y_args, hi_name, dy, "dinterval()")
      f_lo <- dist_cdf(y_dist, y_args, lo_name, dy, "dinterval()")
      mass <- switch(gname, left = f_hi, right = call("-", 1, f_lo), interval = call("-", f_hi, f_lo))
      st <- call("<-", as.name(".ll"), call("+", as.name(".ll"), call("sum", call("log", mass))))
      if (!is.null(unit_gid)) {
        u_name <- sprintf(".Uc%d_%s", k, gname)
        y_gid <- m$modelDef$nodeName2GraphIDs(vapply(rows[sel], `[[`, character(1), "node"))
        assign(u_name, Matrix::sparseMatrix(i = unit_gid[y_gid], j = seq_along(sel), x = 1,
          dims = c(unit_dim, length(sel))), envir = cenv)
        st <- call("<-", as.name(".llu"), call("+", as.name(".llu"),
          call("as.vector", call("%*%", as.name(u_name), call("log", mass)))))
      }
      if (length(idx_names) > 0) st <- vectorize_expr(st, sub)
      out <- c(out, paste(deparse(st, width.cutoff = 500), collapse = " "))
    }
  }
  out
}

# 資料裡的 NA。只有「沒有下游的純量反應」可以直接略過（等於 FIML 下刪掉那一格）。
# 其他情形之前會讓目標函數變 NA 而沒有說明：
#   - 多變量節點（dmnorm 的一列）部分缺失；
#   - 缺失的元素還影響其他節點（缺失的共變數或中介變數）。
check_missing <- function(m, data, layer_vars) {
  for (nm in setdiff(names(data), layer_vars)) {
    x <- data[[nm]]
    if (!is.numeric(x) || !anyNA(x)) next
    nodes <- m$expandNodeNames(nm)
    if (length(nodes) == 0) next
    stoch <- m$isStoch(nodes)
    if (!any(stoch)) {
      stop("jaba: data `", nm, "` has missing values but is not modeled (no `", nm, " ~ ...` declaration). ",
        "Model it, or remove the rows with missing values.", call. = FALSE)
    }
    multi <- nodes[stoch & m$isMultivariate(nodes)]
    part <- multi[vapply(multi, \(nd) {
      v <- m[[nd]]
      anyNA(v) && !all(is.na(v))
    }, logical(1))]
    if (length(part) > 0) {
      stop("jaba: multivariate data node ", part[1], " is partly missing; this is not supported. ",
        "Write the rows as conditional univariate declarations, or remove them.", call. = FALSE)
    }
    na_nodes <- nodes[stoch & !m$isData(nodes)]
    if (length(na_nodes) == 0) next
    deps <- m$getDependencies(na_nodes, self = FALSE, stochOnly = TRUE)
    # 設限：缺失值只連到 dinterval 節點，由 censor_lines() 換成區間機率
    if (length(deps) > 0) deps <- deps[m$getDistribution(deps) != "dinterval"]
    if (length(deps) > 0) {
      stop("jaba: missing values of `", nm, "` (for example ", na_nodes[1], ") affect other nodes (",
        deps[1], "). Put `", nm, "` in `random` or `sr` so its missing elements are integrated out, ",
        "or remove the rows.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

# 支撐為正的分配（預設下界、sr 格點的支撐檢查）
positive_dists <- c("dgamma", "dexp", "dlnorm", "dinvgamma", "dweib", "dchisq", "dpar", "dhalfflat", "dpc_sd", "dpc_prec")

# sr 變數 v 的格點：一個向量給所有 sr 變數共用，或以變數名稱命名的清單（缺了就說明）
sr_grid_of <- function(sr_grid, v) {
  if (!is.list(sr_grid)) return(sr_grid)
  g <- sr_grid[[v]]
  if (is.null(g)) stop("jaba: `sr_grid` is a named list without an entry for `", v, "`", call. = FALSE)
  g
}

# 呼叫的引數，去掉空的（例如 T(dnorm(0, 1), 0, ) 留空的上界）；空引數不能當成值傳遞
call_args <- function(e) {
  args <- as.list(e)[-1]
  if (length(args) == 0) return(args)
  args[as.character(args) != ""]
}

# 部分觀測的邊際化變數：觀測到的單位只保留和觀測值相符的類別（聯合狀態）。
# 回傳 n_grp × n_class 的 0／-1e12 矩陣，加在每一類的 log 項上；沒有觀測值時回傳 NULL。
# 用很大的有限負數而不是 -Inf：兩個 -Inf 做 logspace_add 在帶子上是 NaN
marg_mask <- function(m, mp, mz, data) {
  zv_all <- data[[mz$z]]
  if (is.null(zv_all) || all(is.na(zv_all))) return(NULL)
  nodes <- mp$graphID_2_nodeName[mz$z_gid]
  zv <- as.vector(zv_all)[node_index(m, mz$z, nodes)]
  # 觀測值不在可能的類別裡（例如 dcat 的 0）：每一類都被遮掉，目標函數是 5e12 而收斂碼是 0。直接停
  ok_vals <- if (isTRUE(mz$multi)) c(0, 1) else seq_len(mz$n_class)
  bad_obs <- !is.na(zv) & !zv %in% ok_vals
  if (any(bad_obs)) {
    stop(sprintf(paste0("jaba: observed values of `%s` must be %s; found %s"), mz$z,
      if (isTRUE(mz$multi)) "0 or 1" else sprintf("class numbers 1 to %d", mz$n_class),
      paste(head(unique(zv[bad_obs]), 5), collapse = ", ")), call. = FALSE)
  }
  mask <- matrix(0, mz$n_grp, mz$n_class)
  grp <- mz$label[mz$z_gid]
  for (j in which(!is.na(zv))) {
    if (isTRUE(mz$multi)) {
      bad <- mz$state_tab[, mz$attr_of[j]] != zv[j]
    } else {
      bad <- seq_len(mz$n_class) != zv[j]
    }
    mask[grp[j], bad] <- -1e12
  }
  mask
}
