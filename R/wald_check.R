# Wald 可信度旗標（doc2 E35；讀書筆記 doc1 §7.6，Numerical Recipes 第 15.6 節）。
# NR 15.6 的定理 D：固定關心的參數、其餘極小化，Δχ² = 2ΔF 服從 χ²_1；Wald 區間是它在二次近似下的閉式解。
# 二次近似到 ±2 SE 都成立時兩者相同；不成立時 profile 較可信，而且對重新參數化不變
# （Wald 對 σ 與 log σ 給不同區間）。
#
# 這裡不做 profile（每點要重新最佳化），而是沿參數 j 的迴歸方向 Σ e_j / sqrt(Σ_jj) 走 ±2 SE：
# 其他參數跟著線性地走到二次近似下的條件最佳值，二次目標函數剛好上升 2。比值 r = 實際 ΔF / 2。
# 注意：其他參數只是線性地跟著走，沒有重新最佳化，所以實際 ΔF ≥ profile 的 ΔF。
#   r < 1：profile 一定也比二次平，Wald 區間太窄（過度自信，危險的那一邊）→ 標記；
#   r > 1：結論不明。可能 profile 真的較陡，也可能只是直線切過彎曲的山脊（2PL 的 a、b）。
#   整套測試實測：直線上的 r 最高到 16.8（小樣本 2PL），兩邊都標會一直誤報。所以只標 r < lo，
#   以及 ±2 SE 處目標函數不是有限值（Wald 區間跨進概似為 0 的地方）。r 全部留在 ratio 裡。
# lo = 0.7：區間端點約按 1 / sqrt(r) 移動，0.7 表示 profile 區間至少寬 20%（判斷用的選擇）。
# 邊界上的參數（變異數 0）的參考分配是 ½χ²_0 + ½χ²_1（Self & Liang, 1987），不在這裡處理；它們的 SE 是 NA
wald_check <- function(object, cov, max_par = 30, lo = 0.7) {
  model <- object$model
  obj <- model$obj
  par <- as.numeric(object$par)
  ok <- which(is.finite(diag(cov)) & diag(cov) > 0)
  if (length(ok) == 0 || length(ok) > max_par || !is.null(object$cov)) return(NULL)
  f0 <- object$nll
  ratio <- eng_with_state(obj, t(vapply(ok, \(j) {
    dir <- cov[ok, j] / sqrt(cov[j, j])
    vapply(c(-2, 2), \(z) {
      x <- par
      x[ok] <- x[ok] + z * dir
      # 走出界限的那一邊不算（例如 SD 的 lower = 0）
      if (any(x < model$lower | x > model$upper)) return(NA_real_)
      f <- tryCatch(as.numeric(obj$fn(x)), error = function(e) NaN)
      if (!is.finite(f)) return(Inf)
      (f - f0) / 2
    }, numeric(1))
  }, numeric(2))))
  labels <- outer_labels(model)
  ratio <- matrix(ratio, ncol = 2, dimnames = list(labels[ok], c("minus2se", "plus2se")))
  flag <- apply(ratio, 1, \(r) any(is.finite(r) & r < lo) || any(is.infinite(r)))
  list(ratio = ratio, flagged = labels[ok][flag])
}
