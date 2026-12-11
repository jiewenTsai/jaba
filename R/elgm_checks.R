# jaba_elgm() 的免費診斷（doc2 階段 3：E45、E47；E46 見下）。都只多 O(d) 次或一次格點的求值。

# E45 尾巴探測（doc1 §7.9；NR 4.5）。對每個參數 j，沿 Σ e_j / sqrt(Σ_jj) 走 z = ±2、±3 個 SD
# （Σ = H⁻¹，u 尺度）。這是 u_j 的「迴歸方向」：其他參數跟著走到給定 u_j 時的條件眾數，
# 所以後驗是高斯時 log 後驗剛好下降 z²/2。比值 r = 實際下降 / (z²/2)：
#   r < 1：這一邊的尾巴比高斯重（例如變異數接近 0 時 log σ 往 −∞ 的指數尾巴，doc1 §7.9）；
#   r > 1：比高斯輕。
# 標記的範圍 [0.7, 1.4]：局部的寬度約按 1 / sqrt(r) 變，0.7 是寬 20%、1.4 是窄 15%（判斷用的選擇，
# 和 E35 Wald 旗標的範圍相同）。GH 只對「高斯乘低次多項式」精確，被標記的軸是 k 小時分位數最不準的地方
tail_probe <- function(optres, labels = NULL, zs = c(-3, -2, 2, 3), lo = 0.7, hi = 1.4) {
  d <- length(optres$mode)
  if (is.null(labels)) labels <- paste0("par", seq_len(d))
  sigma <- tryCatch(chol2inv(chol(optres$hessian)), error = function(e) NULL)
  if (is.null(sigma)) return(NULL)
  f0 <- optres$ff$fn(optres$mode)
  ratio <- t(vapply(seq_len(d), \(j) {
    dir <- sigma[, j] / sqrt(sigma[j, j])
    vapply(zs, \(z) {
      f <- tryCatch(optres$ff$fn(optres$mode + z * dir), error = function(e) -Inf)
      if (!is.finite(f)) f <- -Inf
      (f0 - f) / (z^2 / 2)
    }, numeric(1))
  }, numeric(length(zs))))
  ratio <- matrix(ratio, nrow = d, dimnames = list(labels, paste0("z", zs)))
  flagged <- apply(ratio, 1, \(r) any(!is.finite(r) | r < lo | r > hi))
  list(ratio = ratio, flagged = labels[flagged])
}

# E46 的批次一致性 χ²/m（NR 式 7.9.19）沒有做：實測（2026-12-06）它抓不到 IS 的 SE 低估。
# t(1.5) 目標、提案窄 1–10 倍時，log p(y) 實際的散布是報出 SE 的 1.7–2.1 倍，χ²/m 的中位數卻是 1.04–1.07，
# 和高斯目標（1.05）一樣；Pareto k 是 0.68–1.08，抓得到。權重重尾時每一批都同樣抽不到少數大權重，
# 各批之間一致、也和各自偏小的 SE 一致。χ²/m 抓的是「各批有不同偏誤」（VEGAS 每輪換格點），
# 抓不到所有批共有的低估。所以只保留 E46 的另一半：print 顯示 log_ml_change / is_se。

# E47 乘積（與稀疏）格點的順序敏感度。jaba 用 mvQuad::rescale(dec.type = 2)，也就是 Cholesky 的 L 把
# 標準格點放到後驗上，第一個參數沿自己的軸、後面的依序條件化，所以格點依參數順序而不同。
# INLA 用特徵分解 VΛ^{1/2}（B 筆記），和順序無關。後驗是高斯時兩種順序都精確，結果相同；
# 不同表示格點的誤差依方向而變。反轉順序再算一次 log p(y)，回傳差
order_check <- function(optres, k, basegrid = NULL, cores = 1L) {
  d <- length(optres$mode)
  perm <- rev(seq_len(d))
  inv <- order(perm)
  fn <- optres$ff$fn
  rev_res <- list(ff = list(fn = function(u) fn(u[inv])), mode = optres$mode[perm],
    hessian = optres$hessian[perm, perm, drop = FALSE])
  q_rev <- tryCatch(grid_normalize(rev_res, k = k, basegrid = basegrid, cores = cores), error = function(e) NULL)
  if (is.null(q_rev)) return(NA_real_)
  q_rev$lognormconst
}
