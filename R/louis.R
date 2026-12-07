# 結構化 Laplace（Louis Hessian ＋ adjoint 梯度）：適應性求積（lse）路徑上的 Laplace 層，不經 TMB 的稀疏 Hessian 磁帶。
#
# 目標函數（和 adaptive_obj_atomic(inline = TRUE) 相同）：
#   J(ψ, φ) = −Σ_p [log|L_p| + log Σ_t c_pt exp(a_pt)] − o(ψ, φ)，a_pt = Σ_{r ∈ p} ℓ_rt(ψ_b(r), φ)
# 每個單位 p（θ 的求積單位）的對數概似拆成「列單位」r = (p, b)：只讀 Laplace 變數的第 b 個區塊。
# o 是其他所有項（區塊的先驗、外層參數的先驗），和 θ 無關。外層值 φ 下的 Laplace 近似：
#   F(φ) = J(ψ̂, φ) + ½ log det H − (k / 2) log 2π，H = ∇²_ψ J（Louis (1982) 的恆等式用在求積混合上）：
#   H = −Σ_b Σ_pt π_pt S_rt − crossprod(√π (D − Ḡ)) − ∇²_ψ o
# 外層梯度用 adjoint（Margossian et al. 2020）：dF/dφ = ∂J/∂φ + ½ tr(W ∂H/∂φ) − J_φψ W v，W = H⁻¹，v = ½ ∇_ψ log det H。
# tr(W ∂H) 拆成四項（t1 到 t4），只有 t2 要三階導數。原型與推導：bench/elgm/tppcm/、lab-log E01–E12。
#
# 逐列的導數用「區塊內座標」z 取得：每個區塊的元素依序編號 1..C，z_c 同時移動所有區塊的第 c 個元素。
# 每一列只讀一個區塊，所以對 z 的 Jacobian 與 Hessian 就是那一列對自己區塊的導數（著色，Curtis–Powell–Reid）。
# 基準點 x0 與 θ 節點用 RTMB 的 DataEval 從環境取，換值只要 force.update，不重錄磁帶。
#
# 條件（louis_plan()）：每個列單位只讀一個區塊；外層參數若出現在列單位裡，只能屬於一個區塊（例如題目的斜率），
# 不能出現在不讀區塊的列（例如 θ 的變異數）；Laplace 變數沒有 map；區塊不超過 louis_max_block 個元素。

# laplace_engine 與 louis_max_block 的檢查。control 是 jaba_ml()／jaba_elgm() 的 control
louis_control <- function(control) {
  engine <- control$laplace_engine %||% "auto"
  if (!is.character(engine) || length(engine) != 1 || !engine %in% c("auto", "tmb", "louis")) {
    stop("control$laplace_engine must be \"auto\", \"tmb\" or \"louis\"", call. = FALSE)
  }
  max_block <- control$louis_max_block %||% 12
  if (!is.numeric(max_block) || length(max_block) != 1 || !is.finite(max_block) || max_block < 1) {
    stop("control$louis_max_block must be a positive number", call. = FALSE)
  }
  n_is <- control$laplace_is %||% 0
  if (!is.numeric(n_is) || length(n_is) != 1 || !is.finite(n_is) || n_is < 0) {
    stop("control$laplace_is must be a number of draws (0 = no correction)", call. = FALSE)
  }
  if (n_is > 0 && n_is < 20) stop("control$laplace_is: use at least 20 draws (400 is a usual choice)", call. = FALSE)
  list(engine = engine, max_block = as.integer(max_block), n_is = 4L * as.integer(ceiling(n_is / 4)))
}

# jaba 自己的 control 選項：傳給 nlminb 之前拿掉
jaba_control_names <- c("laplace_engine", "louis_max_block", "laplace_is")
strip_jaba_control <- function(control) control[setdiff(names(control), jaba_control_names)]

# 結構檢查與列單位的配置。回傳 list(ok, why, ...)；ok = FALSE 時 why 說明原因
louis_plan <- function(model, start, lap, max_block) {
  fail <- function(why) list(ok = FALSE, why = why)
  ir <- model$ir
  lay <- model$layers
  sr <- lay$sr
  if (length(lay$random) == 0) return(fail("there is no Laplace layer"))
  if (length(lay$marginalize) > 0) return(fail("the model marginalizes a discrete variable"))
  if (is.null(model$make_unit_f) || is.null(ir)) return(fail("it was not built from BUGS code"))
  map <- eng_map(lap)
  nm_other <- setdiff(names(start), sr)
  rnd <- intersect(nm_other, lay$random)
  if (any(rnd %in% names(map))) return(fail("a Laplace variable has a `map`"))
  len <- lengths(start[nm_other])
  off <- stats::setNames(cumsum(c(0, len))[seq_along(nm_other)], nm_other)
  pos_of <- function(v) off[[v]] + seq_len(len[[v]])
  n_x <- sum(len)
  psi_x <- as.integer(unlist(lapply(rnd, pos_of), use.names = FALSE))
  k <- length(psi_x)
  # Laplace 變數的區塊：沿決定性的列連起來、讀同一筆資料的元素在同一塊（unit_labels() 的 union-find）
  ul_psi <- unit_labels(ir, rnd, character(), model$idx)
  if (length(ul_psi$elem_gid) != k || anyNA(ul_psi$elem_gid)) {
    return(fail("some elements of the Laplace variables have no distribution of their own"))
  }
  blk_psi <- ul_psi$elem_unit
  n_blk <- ul_psi$n_unit
  size_psi <- tabulate(blk_psi, n_blk)
  if (max(size_psi) > max_block) {
    return(fail(sprintf("a Laplace block has %d elements (louis_max_block = %d)", max(size_psi), max_block)))
  }
  ul_sr <- sr_unit_info(model)$ul
  n_unit <- ul_sr$n_unit
  n_g <- ir_n_rows(ir)
  stoch <- ir$row_stoch
  p_g <- ul_sr$unit_gid
  b_g <- ul_psi$unit_gid
  length(p_g) <- n_g
  length(b_g) <- n_g
  lse_g <- stoch & !is.na(p_g)
  key <- paste(p_g, b_g)
  keys <- unique(key[lse_g])
  ru_gid <- rep(NA_integer_, n_g)
  ru_gid[lse_g] <- match(key[lse_g], keys)
  n_lse <- length(keys)
  first <- match(seq_len(n_lse), ru_gid)
  ru_p <- p_g[first]
  ru_b <- b_g[first]
  list(ok = TRUE, nm_other = nm_other, len = len, n_x = n_x, rnd = rnd, psi_x = psi_x, k = k, blk_psi = blk_psi,
    n_blk = n_blk, n_unit = n_unit, ru_gid = ru_gid, n_lse = n_lse, ru_p = ru_p, ru_b = ru_b, map = map)
}

# acc[idx] 加上 val（idx 可重複）
add_at <- function(acc, idx, val) {
  if (length(idx) == 0) return(acc)
  s <- rowsum(val, idx, reorder = FALSE)
  at <- as.integer(rownames(s))
  acc[at] <- acc[at] + s[, 1]
  acc
}

# x 的第 j 個元素屬於哪個變數
louis_var_of <- function(plan, j) plan$nm_other[findInterval(j - 0.5, cumsum(c(0, plan$len)))]

# 外層參數在列單位裡的分布（數值的稀疏樣式，不用 DataEval，所以沒有假的相依）。
# 外層元素只能屬於一個區塊；回傳每個區塊的元素（Laplace 在前、外層在後），或失敗原因
louis_blocks <- function(plan, f_rows, unpack, x0, u1) {
  tp <- RTMB::MakeTape(function(x) f_rows(unpack(x, u1))[seq_len(plan$n_lse)], x0)
  pat <- tp$jacfun(sparse = TRUE)(x0)
  pat <- methods::as(pat, "TsparseMatrix")
  r <- pat@i + 1L
  j <- pat@j + 1L
  is_psi <- j %in% plan$psi_x
  psi_pos <- match(j, plan$psi_x)
  # Laplace 元素：只能被自己區塊的列讀到
  bad_psi <- is_psi & (is.na(plan$ru_b[r]) | plan$blk_psi[psi_pos] != plan$ru_b[r])
  if (any(bad_psi)) {
    return(list(ok = FALSE, why = "a row of the model reads Laplace elements from two blocks"))
  }
  phi_r <- r[!is_psi]
  phi_j <- j[!is_psi]
  if (any(is.na(plan$ru_b[phi_r]))) {
    v <- louis_var_of(plan, phi_j[is.na(plan$ru_b[phi_r])][1])
    return(list(ok = FALSE, why = sprintf("the outer parameter %s enters the quadrature units outside the Laplace blocks", v)))
  }
  blk_of_phi <- tapply(plan$ru_b[phi_r], phi_j, \(b) if (length(unique(b)) == 1) b[1] else NA_integer_)
  if (anyNA(blk_of_phi)) {
    v <- louis_var_of(plan, as.integer(names(blk_of_phi)[is.na(blk_of_phi)][1]))
    return(list(ok = FALSE, why = sprintf("the outer parameter %s is read by more than one Laplace block", v)))
  }
  phi_l <- as.integer(names(blk_of_phi))
  phi_blk <- as.integer(blk_of_phi)
  blocks <- lapply(seq_len(plan$n_blk), \(b) as.integer(c(plan$psi_x[plan$blk_psi == b], phi_l[phi_blk == b])))
  list(ok = TRUE, blocks = blocks, phi_l = phi_l, n_psi_blk = tabulate(plan$blk_psi, plan$n_blk))
}

# 外層參數（obj$par）和完整向量 x（nm_other 依序攤平）的對應，照 map（NA 固定在起始值，相同水準共用一個值）
louis_expander <- function(plan, start, par) {
  idx <- integer(plan$n_x)
  p0 <- 0
  off <- cumsum(c(0, plan$len))
  for (j in seq_along(plan$nm_other)) {
    v <- plan$nm_other[j]
    if (v %in% plan$rnd) next
    pos <- off[j] + seq_len(plan$len[[j]])
    f <- plan$map[[v]]
    if (is.null(f)) {
      idx[pos] <- p0 + seq_along(pos)
      p0 <- p0 + length(pos)
    } else {
      lev <- as.integer(f)
      n_lev <- length(unique(lev[!is.na(lev)]))
      idx[pos] <- ifelse(is.na(lev), 0L, p0 + lev)
      p0 <- p0 + n_lev
    }
  }
  if (p0 != length(par)) stop("louis: the outer parameters do not match obj$par", call. = FALSE)
  x_tmpl <- unlist(lapply(plan$nm_other, \(v) as.vector(start[[v]])), use.names = FALSE)
  list(idx = idx, x_tmpl = x_tmpl)
}

# 結構化 Laplace 的目標函數物件（取代 adaptive_obj_atomic(inline = TRUE) 的 TMB 物件）。
# 介面和 jaba 用到的 TMB 物件部分相同：fn、gr、par、env（parList、map、random = integer(0)）
louis_obj <- function(model, par, q, lap, lp, hess, start, pos, mode, max_block = 12, plan = NULL) {
  lay <- model$layers
  sr <- lay$sr
  if (is.null(plan)) plan <- louis_plan(model, start, lap, max_block)
  if (!plan$ok) stop("louis: ", plan$why, call. = FALSE)
  ul <- sr_unit_info(model)$ul
  n_unit <- ul$n_unit
  uq <- unit_quadrature(mode, hess[pos, pos], ul$elem_unit, n_unit, q)
  u_mat <- uq$u_mat
  log_c <- uq$log_c
  n_t <- uq$n_t
  log_det_u <- sum(uq$log_det)
  nm_other <- plan$nm_other
  len <- plan$len
  off <- cumsum(c(0, len))
  sr_len <- lengths(start[sr])
  sr_off <- cumsum(c(0, sr_len))
  n_x <- plan$n_x
  n_lse <- plan$n_lse
  f_rows <- model$make_unit_f(plan$ru_gid, n_lse)
  unpack <- function(x, u) {
    "[<-" <- RTMB::ADoverload("[<-")
    pl <- start
    for (j in seq_along(nm_other)) {
      val <- RTMB::AD(start[[nm_other[j]]])
      val[] <- x[off[j] + seq_len(len[[j]])]
      pl[[nm_other[j]]] <- val
    }
    for (j in seq_along(sr)) {
      val <- RTMB::AD(start[[sr[j]]])
      val[] <- u[sr_off[j] + seq_len(sr_len[j])]
      pl[[sr[j]]] <- val
    }
    pl
  }
  ex <- louis_expander(plan, start, par)
  cur <- eng_par_list(lap, par, lp)
  x_now <- unlist(lapply(nm_other, \(v) as.vector(cur[[v]])), use.names = FALSE)
  bl <- louis_blocks(plan, f_rows, unpack, x_now, u_mat[, 1])
  if (!bl$ok) stop("louis: ", bl$why, call. = FALSE)
  blocks <- bl$blocks
  n_cc <- max(lengths(blocks))
  psi_x <- plan$psi_x
  k <- plan$k
  xl <- c(psi_x, bl$phi_l)
  n_xl <- length(xl)
  xl_of_x <- match(seq_len(n_x), xl)
  # 每個列單位的區塊內座標 c 對到 x_L 的哪一欄；區塊裡 Laplace 元素的區塊內位置
  ru_b <- plan$ru_b
  ru_p <- plan$ru_p
  cmap <- matrix(NA_integer_, n_lse, n_cc)
  for (cc in seq_len(n_cc)) {
    e_c <- vapply(blocks, \(e) if (length(e) >= cc) e[cc] else NA_integer_, integer(1))
    cmap[, cc] <- xl_of_x[e_c[ru_b]]
  }
  rows_c <- lapply(seq_len(n_cc), \(cc) which(!is.na(cmap[, cc])))
  # 每個區塊內座標要移動的 x 元素
  col_idx <- lapply(seq_len(n_cc), \(cc) {
    unlist(lapply(blocks, \(e) if (length(e) >= cc) e[cc] else integer(0)), use.names = FALSE)
  })
  psi_loc <- lapply(seq_len(plan$n_blk), \(b) seq_len(bl$n_psi_blk[b]))
  agg_p <- Matrix::sparseMatrix(i = ru_p, j = seq_len(n_lse), x = 1, dims = c(n_unit, n_lse))

  # 磁帶：區塊內座標 z → 列單位的對數概似；θ 節點 u 與基準點 x0 用 DataEval 換
  le <- new.env(parent = emptyenv())
  le$x <- x_now
  le$u <- u_mat[, 1]
  le$omega <- matrix(0, n_lse, n_cc * n_cc)
  f_loc <- function(z) {
    "[<-" <- RTMB::ADoverload("[<-")
    x <- RTMB::DataEval(function(d) le$x, z[1])
    u <- RTMB::DataEval(function(d) le$u, z[1])
    for (cc in seq_len(n_cc)) x[col_idx[[cc]]] <- x[col_idx[[cc]]] + z[cc]
    f_rows(unpack(x, u))[seq_len(n_lse)]
  }
  z0 <- numeric(n_cc)
  tp_l <- RTMB::MakeTape(f_loc, z0)
  tp_j <- tp_l$jacfun()
  tp_h <- tp_j$jacfun()
  # t2 = ∇ Σ_r tr(Ω_r S_r)：每列一個輸出，對 z 再微分一次（逐列，因為各區塊共用 z）。
  # 錄這條磁帶最貴（1000 × 30 約 23 秒），第一次算梯度時才錄
  gt <- new.env(parent = emptyenv())
  build_grad_tapes <- function() {
    tp_tau <- RTMB::MakeTape(function(z) {
      hm <- RTMB::DataEval(function(d) le$omega, z[1])
      sm <- tp_h(z)
      rowSums(matrix(sm, n_lse, n_cc * n_cc) * hm)
    }, z0)
    gt$tp_t2 <- tp_tau$jacfun()
  }
  # o：其他所有項，輸入是完整的 x（θ 節點用哪一個都一樣，o 和 θ 無關）
  tp_o <- RTMB::MakeTape(function(x) f_rows(unpack(x, u_mat[, 1]))[n_lse + 1], x_now)
  tp_o$simplify("eliminate")
  tp_og <- tp_o$jacfun()
  tp_oh <- tp_og$jacfun()
  le$w_o <- matrix(0, n_x, n_x)
  tp_ot <- RTMB::MakeTape(function(x) {
    wm <- RTMB::DataEval(function(d) le$w_o, x[1])
    sum(matrix(tp_oh(x), n_x, n_x) * wm)
  }, x_now)$jacfun()
  set_point <- function(x, t) {
    le$x <- x
    le$u <- u_mat[, t]
    for (tp in c(list(tp_l, tp_j, tp_h), gt$tp_t2)) tp$force.update()
  }
  # 函數值與內層 Newton 只要每個區塊的 Σ_r π_rt S_r：純量 Σ_r w_r ℓ_r（權重 w 用 DataEval 換）對 x_L 的 Hessian
  # 是區塊對角，稀疏 Hessian 用著色，掃描次數約等於區塊大小，不取回逐列的 Hessian（原型 E08 的做法；
  # 區塊共用 z 時加權和會混在一起，所以這裡的輸入是 x_L 本身）。列只讀 x_L，其餘元素用常數即可
  le$w <- numeric(n_lse)
  f_w <- function(y) {
    "[<-" <- RTMB::ADoverload("[<-")
    x <- RTMB::AD(x_now)
    x[xl] <- y
    u <- RTMB::DataEval(function(d) le$u, y[1])
    w <- RTMB::DataEval(function(d) le$w, y[1])
    sum(w * f_rows(unpack(x, u))[seq_len(n_lse)])
  }
  tp_wh <- RTMB::MakeTape(f_w, x_now[xl])$jacfun()$jacfun(sparse = TRUE)

  inc <- is.finite(log_c)
  lc0 <- ifelse(inc, log_c, -Inf)
  row_of <- function(t) (t - 1) * n_unit + ru_p
  # 一次走過所有節點：a（單位 × 節點）、D（(單位, 節點) × x_L）、逐列 Hessian（need_s 時）
  eval_x <- function(x, need_s = TRUE) {
    a <- matrix(0, n_unit, n_t)
    d_mat <- matrix(0, n_unit * n_t, n_xl)
    s_list <- if (need_s) vector("list", n_t)
    for (t in seq_len(n_t)) {
      set_point(x, t)
      ll <- tp_l(z0)
      a[, t] <- as.vector(agg_p %*% ll)
      jm <- matrix(tp_j(z0), n_lse, n_cc)
      for (cc in seq_len(n_cc)) {
        r <- rows_c[[cc]]
        d_mat[cbind(row_of(t)[r], cmap[r, cc])] <- jm[r, cc]
      }
      if (need_s) s_list[[t]] <- matrix(tp_h(z0), n_lse, n_cc * n_cc)
    }
    a <- a + lc0
    mx <- apply(a, 1, max)
    m_p <- mx + log(rowSums(exp(a - mx)))
    pi_m <- exp(a - m_p)
    pi_v <- as.vector(pi_m)
    g_bar <- rowsum(pi_v * d_mat, rep(seq_len(n_unit), n_t), reorder = TRUE)
    dc <- d_mat - g_bar[rep(seq_len(n_unit), n_t), , drop = FALSE]
    o_val <- tp_o(x)
    o_g <- as.vector(tp_og(x))
    j_val <- -(log_det_u + sum(m_p)) - o_val
    g_x <- -o_g
    g_x[xl] <- g_x[xl] - colSums(pi_v * d_mat)
    list(x = x, a = a, m_p = m_p, pi_m = pi_m, pi_v = pi_v, d_mat = d_mat, dc = dc, s_list = s_list, j = j_val,
      g = g_x, o_g = o_g)
  }
  # x_L × x_L 的 Hessian（Louis），加上 o 的 Hessian。逐列 Hessian 沒算時用加權和的稀疏 Hessian 磁帶
  hess_xl <- function(ev) {
    h_bd <- matrix(0, n_xl, n_xl)
    if (is.null(ev$s_list)) {
      for (t in seq_len(n_t)) {
        le$u <- u_mat[, t]
        le$w <- ev$pi_m[cbind(ru_p, t)]
        tp_wh$force.update()
        h_bd <- h_bd + as.matrix(tp_wh(ev$x[xl]))
      }
    }
    for (t in seq_along(ev$s_list)) {
      w_r <- ev$pi_m[cbind(ru_p, t)]
      sw <- rowsum(w_r * ev$s_list[[t]], ifelse(is.na(ru_b), 0L, ru_b), reorder = TRUE)
      blk_ids <- as.integer(rownames(sw))
      for (ib in seq_along(blk_ids)) {
        b <- blk_ids[ib]
        if (b == 0) next
        e <- xl_of_x[blocks[[b]]]
        m <- length(e)
        hb <- matrix(sw[ib, ], n_cc, n_cc)[seq_len(m), seq_len(m)]
        h_bd[e, e] <- h_bd[e, e] + hb
      }
    }
    o_h <- matrix(tp_oh(ev$x), n_x, n_x)
    h <- -h_bd - crossprod(sqrt(ev$pi_v) * ev$dc) - o_h[xl, xl]
    list(h = (h + t(h)) / 2, o_h = o_h)
  }

  memo <- new.env(parent = emptyenv())
  memo$psi <- x_now[psi_x]
  memo$key <- NULL
  inner_tol <- 1e-8
  x_of <- function(p) {
    x <- ex$x_tmpl
    sel <- ex$idx > 0
    x[sel] <- p[ex$idx[sel]]
    x
  }
  # 內層：ψ 的 Newton（Louis Hessian），步長減半保證 J 下降。逐列 Hessian 最貴：Hessian 固定沿用，
  # 中間步只算函數值與梯度；收斂變慢（|g| 沒有降到上一步的十分之一）或步長失敗時才重算。
  # 離眾數遠時 Hessian 可能不正定：Cholesky 失敗或步長不是下降方向時，對角加 ridge（Levenberg 式阻尼），
  # 逐次放大。起點的 J 不是有限值時，改從建物件時的 ψ，再從 0 開始（TMB 的內層也會換起點重試）。
  # |g| 沒降到 inner_tol 就算失敗（回 NaN），不在沒收斂的點回函數值。options(jaba.louis_debug = TRUE) 印出原因
  psi_build <- x_now[psi_x]
  newton_step <- function(h_psi, g_psi, tau = 0) {
    scale <- max(abs(diag(h_psi)), 1)
    for (attempt in seq_len(12)) {
      h_try <- if (tau > 0) h_psi + diag(tau * scale, k) else h_psi
      r <- tryCatch(chol(h_try), error = function(e) NULL)
      if (!is.null(r)) {
        step <- backsolve(r, forwardsolve(t(r), g_psi))
        if (all(is.finite(step)) && sum(step * g_psi) > 0) return(list(step = step, tau = tau))
      }
      tau <- if (tau == 0) 1e-8 else tau * 10
    }
    NULL
  }
  louis_fail <- function(why) {
    if (isTRUE(getOption("jaba.louis_debug"))) message("louis inner: ", why)
    list(ok = FALSE, why = why)
  }
  inner <- function(p) {
    key <- as.numeric(p)
    if (!is.null(memo$key) && identical(memo$key, key)) return(memo$st)
    x <- x_of(p)
    ev <- NULL
    for (psi0 in list(memo$psi, psi_build, numeric(k))) {
      x[psi_x] <- psi0
      ev <- eval_x(x, need_s = FALSE)
      if (is.finite(ev$j) && all(is.finite(ev$g[psi_x]))) break
    }
    st <- if (!is.finite(ev$j) || !all(is.finite(ev$g[psi_x]))) {
      louis_fail("the objective is not finite at any starting point")
    } else {
      inner_newton(ev)
    }
    if (st$ok) memo$psi <- st$ev$x[psi_x]
    memo$key <- key
    memo$st <- st
    st
  }
  inner_newton <- function(ev) {
    hh <- hess_xl(ev)
    fresh <- TRUE
    tau <- 0
    g_prev <- Inf
    for (it in seq_len(200)) {
      g_psi <- ev$g[psi_x]
      g_max <- max(abs(g_psi))
      if (g_max < inner_tol) {
        if (!fresh) hh <- hess_xl(ev)
        return(list(ok = TRUE, ev = ev, h = hh$h, o_h = hh$o_h, iters = it))
      }
      if (!fresh && g_max > 0.1 * g_prev) {
        hh <- hess_xl(ev)
        fresh <- TRUE
      }
      ns <- newton_step(hh$h[seq_len(k), seq_len(k)], g_psi, tau)
      if (is.null(ns)) return(louis_fail(sprintf("no descent step (|g| %.3g)", g_max)))
      lam <- 1
      improved <- FALSE
      for (half in seq_len(30)) {
        x_new <- ev$x
        x_new[psi_x] <- ev$x[psi_x] - lam * ns$step
        ev_new <- eval_x(x_new, need_s = FALSE)
        if (is.finite(ev_new$j) && all(is.finite(ev_new$g[psi_x])) && ev_new$j <= ev$j + 1e-10 * abs(ev$j)) {
          improved <- TRUE
          break
        }
        lam <- lam / 2
      }
      if (!improved) {
        if (!fresh) {
          hh <- hess_xl(ev)
          fresh <- TRUE
          next
        }
        # Hessian 剛重算過仍走不下去：加大阻尼（步長往梯度方向轉、變短）
        tau <- if (ns$tau == 0) 1e-4 else ns$tau * 100
        if (tau > 1e8) return(louis_fail(sprintf("the line search failed (|g| %.3g)", g_max)))
        next
      }
      tau <- if (ns$tau > 0) ns$tau / 100 else 0
      if (tau < 1e-8) tau <- 0
      g_prev <- g_max
      ev <- ev_new
      fresh <- FALSE
    }
    louis_fail(sprintf("no convergence in 200 steps (|g| %.3g)", max(abs(ev$g[psi_x]))))
  }
  fn <- function(p = obj$par) {
    st <- inner(p)
    if (!st$ok) return(NaN)
    h_psi <- st$h[seq_len(k), seq_len(k)]
    ld <- determinant(h_psi, logarithm = TRUE)
    if (ld$sign <= 0) {
      louis_fail("the Hessian at the inner mode is not positive definite")
      return(NaN)
    }
    st$ev$j + 0.5 * as.numeric(ld$modulus) - k / 2 * log(2 * pi)
  }
  gr <- function(p = obj$par) {
    st <- inner(p)
    if (!st$ok) return(matrix(NaN, 1, length(p)))
    # 梯度要逐列的 Hessian：在內層眾數補算一次（同一點，π 與 D 不變）
    if (is.null(st$ev$s_list)) {
      st$ev <- eval_x(st$ev$x)
      memo$st <- st
    }
    ev <- st$ev
    x <- ev$x
    if (is.null(gt$tp_t2)) build_grad_tapes()
    h_psi <- st$h[seq_len(k), seq_len(k)]
    w <- solve(h_psi)
    dc_psi <- ev$dc[, seq_len(k), drop = FALSE]
    wdc <- dc_psi %*% w
    kappa <- rowSums(wdc * dc_psi)
    # W 在每個區塊的 Laplace 部分（區塊內座標，外層的位置補 0）
    w_pad <- matrix(0, plan$n_blk, n_cc * n_cc)
    for (b in seq_len(plan$n_blk)) {
      e <- blocks[[b]][seq_len(bl$n_psi_blk[b])]
      m <- length(e)
      wb <- matrix(0, n_cc, n_cc)
      wb[seq_len(m), seq_len(m)] <- w[match(e, psi_x), match(e, psi_x)]
      w_pad[b, ] <- as.vector(wb)
    }
    has_b <- !is.na(ru_b)
    w_rows <- matrix(0, n_lse, n_cc * n_cc)
    w_rows[has_b, ] <- w_pad[ru_b[has_b], ]
    tau <- matrix(0, n_unit, n_t)
    t2 <- numeric(n_xl)
    t4 <- numeric(n_xl)
    for (t in seq_len(n_t)) {
      s_t <- ev$s_list[[t]]
      pi_r <- ev$pi_m[cbind(ru_p, t)]
      tau[, t] <- as.vector(agg_p %*% rowSums(s_t * w_rows))
      # U_r：π_rt (W d_pt) 在列的區塊上（區塊內座標）
      u_r <- matrix(0, n_lse, n_cc)
      wdc_t <- wdc[row_of(t), , drop = FALSE]
      for (cc in seq_len(n_cc)) {
        r <- rows_c[[cc]]
        col <- cmap[r, cc]
        is_psi_col <- col <= k
        r <- r[is_psi_col]
        u_r[r, cc] <- pi_r[r] * wdc_t[cbind(r, cmap[r, cc])]
      }
      sv <- matrix(0, n_lse, n_cc)
      for (dd in seq_len(n_cc)) sv <- sv + s_t[, (dd - 1) * n_cc + seq_len(n_cc), drop = FALSE] * u_r[, dd]
      le$omega <- pi_r * w_rows
      set_point(x, t)
      t2m <- matrix(gt$tp_t2(z0), n_lse, n_cc)
      for (cc in seq_len(n_cc)) {
        r <- rows_c[[cc]]
        t2 <- add_at(t2, cmap[r, cc], t2m[r, cc])
        t4 <- add_at(t4, cmap[r, cc], 2 * sv[r, cc])
      }
    }
    tau_v <- as.vector(tau)
    t1 <- colSums(ev$pi_v * tau_v * ev$dc)
    t3 <- colSums(ev$pi_v * kappa * ev$dc)
    # o 的三階項：∂ tr(W ∇²_ψ o)
    w_o <- matrix(0, n_x, n_x)
    w_o[psi_x, psi_x] <- w
    le$w_o <- w_o
    tp_ot$force.update()
    t_o <- as.vector(tp_ot(x))
    tr_full <- t_o * -1
    tr_full[xl] <- tr_full[xl] - (t1 + t2 + t3 + t4)
    v <- 0.5 * tr_full[psi_x]
    s <- as.vector(w %*% v)
    # J_xψ s：x_L 的列用 Louis 矩陣，其他外層元素只有 o
    jx_s <- -as.vector(st$o_h[, psi_x, drop = FALSE] %*% s)
    jx_s[xl] <- as.vector(st$h[, seq_len(k), drop = FALSE] %*% s)
    g_x <- ev$g + 0.5 * tr_full - jx_s
    sel <- ex$idx > 0
    g_par <- as.vector(rowsum(g_x[sel], ex$idx[sel], reorder = TRUE))
    matrix(g_par, 1)
  }
  # ψ 層 Laplace 的重要性抽樣修正（jaba_elgm(control = list(laplace_is = M))；原型 E19、E21、E23–E25）。
  # 在外層值 p、目前的 θ 中心：log ∫ exp(−J(ψ)) dψ = Laplace + c，c = log mean_m exp(−J(ψ_m) + J(ψ̂) + |ε_m|²/2)，
  # ψ_m = ψ̂ + δ + H⁻¹ᐟ² ε_m（提議分配 N(ψ̂ + δ, H⁻¹)；Kuk 1999；Skaug & Fournier 2006 式 13、14）。
  # 180 維的提議直接放在 ψ̂，權重很不均（E19：ESS/M 0.4% 到 2.5%）。平移 δ 先由逐區塊的條件 IS 估
  # （其他區塊固定在 ψ̂，提議 N(ψ̂_b, H_bb⁻¹)），ESS 約提高 3 倍（E23）。每列只讀一個區塊，所以所有區塊的
  # 抽樣可以放進同一次求值，再逐區塊換掉那個區塊的列（a 只改那些單位）
  ll_all <- function(x) {
    ll <- matrix(0, n_lse, n_t)
    for (t in seq_len(n_t)) {
      set_point(x, t)
      ll[, t] <- tp_l(z0)
    }
    ll
  }
  lse_rows <- function(a) {
    mx <- apply(a, 1, max)
    mx + log(rowSums(exp(a - mx)))
  }
  log_mean_w <- function(lw) {
    lw[!is.finite(lw)] <- -Inf
    top <- max(lw)
    if (!is.finite(top)) return(list(c = NA_real_, ess = 0, w = rep(0, length(lw))))
    w <- exp(lw - top)
    list(c = top + log(mean(w)), ess = sum(w)^2 / sum(w^2) / length(w), w = w / sum(w))
  }
  blk_psi <- lapply(seq_len(plan$n_blk), \(b) match(blocks[[b]][psi_loc[[b]]], psi_x))
  blk_rows <- lapply(seq_len(plan$n_blk), \(b) which(ru_b == b))
  is_corr <- function(p, eps_blk, eps_full) {
    st <- inner(p)
    if (!st$ok) return(NULL)
    x_hat <- st$ev$x
    psi_hat <- x_hat[psi_x]
    h_psi <- st$h[seq_len(k), seq_len(k)]
    r_full <- tryCatch(chol(h_psi), error = function(e) NULL)
    r_blk <- lapply(blk_psi, \(i) tryCatch(chol(h_psi[i, i, drop = FALSE]), error = function(e) NULL))
    if (is.null(r_full) || any(vapply(r_blk, is.null, logical(1)))) return(NULL)
    ll_hat <- ll_all(x_hat)
    a_hat <- as.matrix(agg_p %*% ll_hat) + lc0
    m_hat <- lse_rows(a_hat)
    o_hat <- as.numeric(tp_o(x_hat))
    j_hat <- -(log_det_u + sum(m_hat)) - o_hat
    n_b <- plan$n_blk
    m_b <- ncol(eps_blk)
    lw_b <- matrix(-Inf, n_b, m_b)
    d_draw <- matrix(0, k, m_b)
    for (m in seq_len(m_b)) {
      d <- numeric(k)
      for (b in seq_len(n_b)) {
        i <- blk_psi[[b]]
        d[i] <- backsolve(r_blk[[b]], eps_blk[i, m])
      }
      d_draw[, m] <- d
      x_m <- x_hat
      x_m[psi_x] <- psi_hat + d
      ll_m <- ll_all(x_m)
      for (b in seq_len(n_b)) {
        i <- blk_psi[[b]]
        r <- blk_rows[[b]]
        pu <- ru_p[r]
        a_b <- a_hat[pu, , drop = FALSE] - ll_hat[r, , drop = FALSE] + ll_m[r, , drop = FALSE]
        x_b <- x_hat
        x_b[psi_x[i]] <- psi_hat[i] + d[i]
        dj <- -(sum(lse_rows(a_b)) - sum(m_hat[pu])) - (as.numeric(tp_o(x_b)) - o_hat)
        lw_b[b, m] <- -dj + 0.5 * sum(eps_blk[i, m]^2)
      }
    }
    delta <- numeric(k)
    ess_blk <- numeric(n_b)
    for (b in seq_len(n_b)) {
      lm <- log_mean_w(lw_b[b, ])
      ess_blk[b] <- lm$ess
      if (lm$ess > 0) delta[blk_psi[[b]]] <- as.vector(d_draw[blk_psi[[b]], , drop = FALSE] %*% lm$w)
    }
    m_f <- ncol(eps_full)
    lw <- numeric(m_f)
    for (m in seq_len(m_f)) {
      x_m <- x_hat
      x_m[psi_x] <- psi_hat + delta + backsolve(r_full, eps_full[, m])
      ll_m <- ll_all(x_m)
      j_m <- -(log_det_u + sum(lse_rows(as.matrix(agg_p %*% ll_m) + lc0))) - as.numeric(tp_o(x_m))
      lw[m] <- -(j_m - j_hat) + 0.5 * sum(eps_full[, m]^2)
    }
    lm <- log_mean_w(lw)
    list(c = lm$c, ess = lm$ess, ess_blk = min(ess_blk))
  }
  env <- new.env()
  env$map <- plan$map[setdiff(names(plan$map), sr)]
  env$random <- integer(0)
  # parList(x)：外層值 x 與那裡的內層眾數（先求一次內層）；parList(x, full) 的 full 是 x_L 的完整向量
  env$parList <- function(x = obj$par, par = NULL) {
    full <- if (!is.null(par) && length(par) == n_x) par else {
      inner(x)
      xx <- x_of(x)
      xx[psi_x] <- memo$psi
      xx
    }
    pl <- start[nm_other]
    for (j in seq_along(nm_other)) pl[[nm_other[j]]][] <- full[off[j] + seq_len(len[[j]])]
    pl
  }
  # 換 θ 的求積中心（各單位的眾數與 Hessian），磁帶不重錄（節點用 DataEval 取）。
  # with_centre() 換中心、算 f()、再換回來：ELGM 的節點各自重新放點時用（louis_recentred()）
  set_centre <- function(mode_new, h_new) {
    uq_new <- unit_quadrature(mode_new, h_new, ul$elem_unit, n_unit, q)
    if (uq_new$n_t != n_t) stop("louis: the number of quadrature points changed", call. = FALSE)
    u_mat <<- uq_new$u_mat
    log_c <<- uq_new$log_c
    log_det_u <<- sum(uq_new$log_det)
    inc <<- is.finite(log_c)
    lc0 <<- ifelse(inc, log_c, -Inf)
    memo$key <- NULL
    invisible(uq_new$n_fallback)
  }
  with_centre <- function(mode_new, h_new, f) {
    saved <- list(u_mat = u_mat, log_c = log_c, log_det_u = log_det_u, inc = inc, lc0 = lc0, key = memo$key,
      st = memo$st)
    on.exit({
      u_mat <<- saved$u_mat
      log_c <<- saved$log_c
      log_det_u <<- saved$log_det_u
      inc <<- saved$inc
      lc0 <<- saved$lc0
      memo$key <- saved$key
      memo$st <- saved$st
    })
    set_centre(mode_new, h_new)
    f()
  }
  obj <- list(par = par, fn = fn, gr = gr, env = env, n_fallback = uq$n_fallback, jaba_laplace = TRUE,
    jaba_hess_compress = FALSE, with_centre = with_centre, is_corr = is_corr, jaba_louis = list(n_block = plan$n_blk,
      block_size = max(lengths(blocks)), k = k, n_outer_in_blocks = length(bl$phi_l), n_row_units = n_lse))
  obj$fn(par)
  obj
}

is_louis <- function(obj) !is.null(obj$jaba_louis)

# adaptive_obj() 的分派：結構化 Laplace 或 TMB。回傳 NULL 時用 TMB。
# laplace_engine = "auto"：Laplace 區塊積掉 θ 之後是稠密的（TMB 要用壓縮的 Hessian 磁帶，見
# eng_with_hess_compress()）、元素至少 20 個、結構合格時用 louis。元素少時 TMB 比較快（2026-12-07 實測 TPPCM
# 200 人 5 題：15 個元素 TMB 0.05 秒、louis 0.25 秒一次 fn + gr；30 個元素 TMB 1.2 秒、louis 0.3 秒）
louis_dispatch <- function(model, par, q, lap, lp, hess, start, pos, mode) {
  engine <- model$laplace_engine %||% "auto"
  if (engine == "tmb") return(NULL)
  forced <- engine == "louis"
  why_not <- function(why) {
    if (forced) stop("jaba: laplace_engine = \"louis\" cannot be used here: ", why, call. = FALSE)
    NULL
  }
  if (length(model$layers$random) == 0) return(why_not("there is no Laplace layer"))
  if (!forced) {
    if (!identical(model$quad_tape, "lse")) return(NULL)
    idx <- setdiff(seq_len(nrow(hess)), pos)
    if (length(idx) < 20 || !eng_dense_block(hess, idx, pos)) return(NULL)
  }
  plan <- louis_plan(model, start, lap, model$louis_max_block %||% 12L)
  if (!plan$ok) return(why_not(plan$why))
  tryCatch(louis_obj(model, par, q, lap, lp, hess, start, pos, mode, plan = plan), error = function(e) {
    why_not(sub("^louis: ", "", conditionMessage(e)))
  })
}

# ELGM 的節點、MH 的每一步各自重新放 θ 的點（recentred_ff() 的 louis 版）：在外層值 x 用 Laplace 磁帶找
# 各單位的條件眾數與 Hessian，換 louis 物件的求積中心（不重錄磁帶）算函數值，再換回來
louis_recentred <- function(model, lo) {
  lap <- model$obj
  sr <- model$layers$sr
  at_centre <- function(x, f) {
    eng_with_state(lap, {
      lap$fn(x)
      lp <- eng_last_par(lap)
      rnd <- eng_random_index(lap)
      rnd_names <- names(lp)[rnd]
      pos <- unlist(lapply(sr, \(v) which(rnd_names == v)))
      hess <- eng_inner_hessian(lap, lp)
      lo$with_centre(lp[rnd][pos], hess[pos, pos], f)
    })
  }
  fn <- function(x) tryCatch(at_centre(x, \() as.numeric(lo$fn(x))), error = function(e) NaN)
  is_corr <- function(x, eps_blk, eps_full) {
    tryCatch(at_centre(x, \() lo$is_corr(x, eps_blk, eps_full)), error = function(e) NULL)
  }
  list(fn = fn, inner = "exact", louis = TRUE, is_corr = is_corr, k = lo$jaba_louis$k)
}

# jaba_elgm(control = list(laplace_is = M))：ψ 層 Laplace 的 IS 修正 c(u) 加到每個格點的 log 後驗（E24、E25）。
# c 只在眾數與每個外層方向 ±1 後驗 SD（u 尺度）共 2d + 1 點算，配二次式
# c(u) ≈ g'(u − m) + ½ Σ c2_j (u_j − m_j)²。各點用同一組 ε，正負成對：共同亂數讓差分穩定（E19）。
# 常數 c(m) 的水準隨抽樣種子變動大（E19：0.6），不加進 log p(y)，只放在 $checks$laplace_is。
# 1000 人 30 題：log σ_a 平均的偏差從 0.18 SD 降到 0.04 到 0.05 SD（三個種子，E25）
laplace_is_correction <- function(model, u_mode, h_u, tr, n_draw, cores = 1L) {
  rc <- model$recentred
  if (!isTRUE(rc$louis)) {
    stop("jaba_elgm: control = list(laplace_is = ) needs the structured Laplace layer; this model uses TMB's ",
      "(see laplace_engine in ?jaba_ml)", call. = FALSE)
  }
  k <- rc$k
  local_seed(20261207)
  z_b <- matrix(stats::rnorm(k * n_draw / 4), k)
  z_f <- matrix(stats::rnorm(k * n_draw / 2), k)
  eps_blk <- cbind(z_b, -z_b)
  eps_full <- cbind(z_f, -z_f)
  d <- length(u_mode)
  sd_u <- sqrt(diag(solve(h_u)))
  pts <- rbind(u_mode, do.call(rbind, lapply(seq_len(d), \(j) {
    e <- numeric(d)
    e[j] <- sd_u[j]
    rbind(u_mode + e, u_mode - e)
  })))
  run <- function(r) rc$is_corr(tr$to_x(pts[r, ]), eps_blk, eps_full)
  res <- if (cores > 1 && .Platform$OS.type == "unix") {
    parallel::mclapply(seq_len(nrow(pts)), run, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    lapply(seq_len(nrow(pts)), run)
  }
  c_pt <- vapply(res, \(x) if (is.list(x) && isTRUE(is.finite(x$c))) x$c else NA_real_, numeric(1))
  if (anyNA(c_pt)) {
    warning("jaba_elgm: the importance-sampling correction of the Laplace layer failed at ", sum(is.na(c_pt)),
      " of ", length(c_pt), " points; no correction is applied", call. = FALSE)
    return(NULL)
  }
  c_plus <- c_pt[2 * seq_len(d)]
  c_minus <- c_pt[2 * seq_len(d) + 1]
  g <- (c_plus - c_minus) / (2 * sd_u)
  c2 <- (c_plus - 2 * c_pt[1] + c_minus) / sd_u^2
  list(c_fit = function(u) sum(g * (u - u_mode)) + 0.5 * sum(c2 * (u - u_mode)^2), c_mode = c_pt[1], slope = g,
    curvature = c2, shift_sd = as.vector(solve(h_u, g)) / sd_u, ess = min(vapply(res, \(x) x$ess, numeric(1))),
    ess_blk = min(vapply(res, \(x) x$ess_blk, numeric(1))), n_draw = n_draw)
}
