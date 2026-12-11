# 固定 sr 格點的格距對後驗 SD（doc2 E7；讀書筆記 doc1 §3.4）。
# Bilodeau, Stringer & Tang (2026) Theorem 1：不隨資料變的格點，後驗越集中誤差越不會趨於 0。
# 等距格點（格距 h）加總近常態的被積函數（後驗 SD σ），由 Poisson 求和公式，相對誤差的首項是
# 2 exp(−2π² σ² / h²)（doc1 §3.4 的推導；中點或偏移的格點只改變號，不改大小）。
# 各單位的積分相乘，所以 log p(y) 的誤差 ≤ 各單位相對誤差的和（三角不等式；err）。
#   σ / h = 1：每單位 5e-9；0.75：3e-5；0.5：0.014。
# 這個和是上界，實際小得多：各單位的誤差帶 cos(2π μ_i / h) 的正負號（眾數落在格點間的位置），加總時互相抵消。
# 實測（2PL、200 人、20 與 40 題、格距 0.3–0.6，對格距 0.05）：實際淨誤差是上界的 1/10–1/100；
# 估計值移動（max |Δ| / SE）在上界 0.24、2.0、9.9 時是 0.008、0.052、0.16 個 SE。
# 門檻 tol = 1：約對應 0.03–0.05 個 SE，在 E4 的 0.1 SE 以下留一倍餘裕（實測決定，不是推導）。
# doc2 原本寫「h > min σ 就警告」，但 h = σ 時每單位才 5e-9，要上億個單位才有感；改用加總，才把單位數算進去。
# 先驗 SD 的檢查（check_sr_resolution）仍保留：它不用多錄磁帶，抓得到中心化寫法下 σ → 0 的假極值。
# σ_i 取 Laplace 的內層 Hessian 的逆矩陣對角線（每個元素的邊際後驗 SD）。
check_sr_spacing <- function(model, par, tol = 1, max_elem = 5000) {
  sr <- model$layers$sr
  lap <- unit_laplace(model, par)
  lap$fn(par)
  full <- eng_last_par(lap)
  idx <- eng_random_index(lap)
  if (length(idx) == 0 || length(idx) > max_elem) return(NULL)
  h_in <- eng_inner_hessian(lap, full)
  post_sd <- sqrt(Matrix::diag(Matrix::solve(h_in)))
  var_of <- names(full)[idx]
  msgs <- character()
  err_total <- 0
  for (v in sr) {
    grid <- sr_grid_of(model$input$sr_grid, v)
    if (is.null(grid) || length(grid) < 2) next
    h <- min(diff(sort(grid)))
    s <- post_sd[var_of == v]
    s <- s[is.finite(s)]
    if (length(s) == 0) next
    err <- sum(2 * exp(-2 * pi^2 * s^2 / h^2))
    err_total <- err_total + err
    if (err > tol) {
      msgs <- c(msgs, sprintf(paste0("`%s` (grid step %.3g, smallest posterior SD %.3g; the error of log p(y) is ",
        "at most %.2g)"), v, h, min(s), err))
    }
  }
  list(err = err_total, msgs = msgs)
}
