# 判停與「差多少」的共同尺度：Newton 減量（doc2 E31、E4、E34；讀書筆記 doc1 §7.3）。
# ν = sqrt(gᵀ H⁻¹ g) 是二次近似下目前的點離（這個目標函數的）眾數有幾個聯合 SE：
# 和參數的單位無關（參數乘 1000 倍，g 除以 1000、H 除以 10⁶，ν 不變），不像 max|g| 依參數尺度而定。
# 也用來比較兩個目標函數（例如 q 點與 2q 點的求積）：把 g 換成另一個目標函數在這一點的梯度，
# ν 就是另一個目標函數的眾數離這一點幾個 SE。
# 二次近似下 F(θ) − F(θ̂) ≈ ν²/2（F 是 −log 概似或 −log 後驗），所以 ν 同時是函數值上的距離。
# 只靠函數值判停時眾數只定得到約 sqrt(2 ε |F|)（Press et al., Numerical Recipes 3rd ed. 第 10.2 節），
# 這就是 rel.tol 1e-14 的精修常停在 false convergence 的原因；ν 用的是 AD 梯度，沒有這個限制。

# g：梯度；h：Hessian（正定時才有意義）。不正定或不是有限值時回傳 NA
newton_decrement <- function(g, h) {
  g <- as.numeric(g)
  if (length(g) == 0) return(0)
  if (!all(is.finite(g)) || !all(is.finite(h))) return(NA_real_)
  r <- tryCatch(chol(h), error = function(e) NULL)
  if (is.null(r)) return(NA_real_)
  z <- backsolve(r, g, transpose = TRUE)
  sqrt(sum(z^2))
}

# 接受眾數的門檻：離眾數 1e-3 個 SE 以內。誤差遠小於 SE 之後再精修沒有統計意義（NR 第 15.5 節的
# 停止準則）：1e-3 SE 對信賴區間的影響在第四位，對 −logLik 是 ν²/2 = 5e-7
nu_tol <- 1e-3

# nlminb 沒回報收斂時再判斷一次（E31、E34）。在 free 的參數上算 Hessian（AD，沒有時差分）與 ν：
#   ν < nu_tol：接受（nlminb 的訊息常是 false / singular convergence，其實已在眾數）；
#   否則 Hessian 正定時走最多 3 步 Newton（步長減半直到 fn 下降，NR 第 9.7 節的回溯），再算一次 ν。
# Hessian 用 AD 或對 AD 梯度差分，不用 nlminb 內部的擬牛頓矩陣：BFGS 最後的矩陣不一定接近真的 Hessian
# （NR 第 9.7 節；doc1 §7.4）
# 回傳 list(par, objective, nu, accepted, newton_steps)
newton_check <- function(obj, par, objective, free, max_steps = 3) {
  out <- list(par = par, objective = objective, nu = NA_real_, accepted = FALSE, newton_steps = 0L)
  if (!any(free)) {
    out$nu <- 0
    out$accepted <- TRUE
    return(out)
  }
  eval_nu <- function(p) {
    h <- tryCatch(outer_hessian(obj, p, which(free)), error = function(e) NULL)
    g <- tryCatch(as.numeric(obj$gr(p))[free], error = function(e) NULL)
    if (is.null(h) || is.null(g)) return(list(nu = NA_real_, h = NULL, g = NULL))
    list(nu = newton_decrement(g, h), h = h, g = g)
  }
  cur <- eval_nu(par)
  out$nu <- cur$nu
  steps <- 0L
  while (is.finite(cur$nu) && cur$nu >= nu_tol && steps < max_steps) {
    step <- tryCatch(as.numeric(solve(cur$h, cur$g)), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    moved <- FALSE
    for (shrink in 0:5) {
      p_new <- out$par
      p_new[free] <- p_new[free] - step / 2^shrink
      f_new <- tryCatch(as.numeric(obj$fn(p_new)), error = function(e) NaN)
      if (is.finite(f_new) && f_new <= out$objective) {
        out$par <- p_new
        out$objective <- f_new
        moved <- TRUE
        break
      }
    }
    if (!moved) break
    steps <- steps + 1L
    cur <- eval_nu(out$par)
    out$nu <- cur$nu
  }
  # 接受之後再補一步 Newton（見 newton_polish()）：用這一點已算好的 Hessian，只多一次 fn 與 gr
  if (is.finite(cur$nu) && cur$nu > 0 && !is.null(cur$h)) {
    pol <- newton_polish(obj$fn, \(p) as.numeric(obj$gr(p))[free], out$par, cur$h, free)
    if (pol$moved) {
      out$par <- pol$par
      out$objective <- pol$objective
      out$nu <- pol$nu
      out$polished <- TRUE
    }
  }
  invisible(obj$fn(out$par))
  out$newton_steps <- steps
  out$accepted <- is.finite(out$nu) && out$nu < nu_tol
  out
}

# 最後一步 Newton（使用者 2026-12-07 決定；jaba.torch T2a-1）：目標函數很平時（TPPCM 400×10，約 1.5e-5 寬的範圍內
# fn 只差 1e-8），只靠函數值判停的 nlminb 把眾數定到約 1e-5（NR 第 10.2 節的 sqrt(ε) 限制），
# ν < nu_tol 照樣通過。Newton 一步用的是 AD 梯度，在眾數附近是二次收斂，可以把這段補完。
# 接受條件用 ν 而不用 fn：fn 在這個尺度上的差和捨入誤差同量級，比較 fn 會隨機拒絕。
# Hessian 沿用舊點的（移動量約 1e-5 個參數單位，Hessian 的改變是同一量級的相對誤差），只多算一次 fn 與 gr。
# fn：要最小化的目標；gr(p)：free 部分的梯度；h：free 部分的 Hessian（正定）
# 回傳 list(par, objective, nu, moved)
newton_polish <- function(fn, gr, par, h, free = rep(TRUE, length(par))) {
  out <- list(par = par, objective = NA_real_, nu = NA_real_, moved = FALSE)
  g <- tryCatch(gr(par), error = function(e) NULL)
  if (is.null(g)) return(out)
  nu_old <- newton_decrement(g, h)
  out$nu <- nu_old
  step <- tryCatch(as.numeric(solve(h, g)), error = function(e) NULL)
  if (!is.finite(nu_old) || is.null(step) || !all(is.finite(step))) return(out)
  p_new <- par
  p_new[free] <- p_new[free] - step
  f_new <- tryCatch(as.numeric(fn(p_new)), error = function(e) NaN)
  g_new <- tryCatch(gr(p_new), error = function(e) NULL)
  if (!is.finite(f_new) || is.null(g_new)) return(out)
  nu_new <- newton_decrement(g_new, h)
  if (is.finite(nu_new) && nu_new < nu_old) {
    out$par <- p_new
    out$objective <- f_new
    out$nu <- nu_new
    out$moved <- TRUE
  }
  out
}

# 共變異 H⁻¹ 的因子 A（A Aᵀ = H⁻¹），用 chol(H) 一次加上 backsolve，不先求逆（E43；NR 第 2.9 節：
# Cholesky 比 LU 穩定，失敗本身就是「不正定」的檢驗，交給 hess_classify() 說明是哪個方向）。
# u = 眾數 + A z 是 N(眾數, H⁻¹) 的抽樣；A 是上三角，log|det A| = sum(log(diag(A)))。
# H 不正定時回傳 NULL
cov_factor <- function(h) {
  r <- tryCatch(chol(h), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  backsolve(r, diag(nrow(r)))
}

# 眾數的 Hessian 不正定時分三類（E32；讀書筆記 doc1 §7.5，依 NR 第 2.6、2.9 節：Cholesky 失敗時用特徵分解
# 說出是哪個方向）。h 是 -log 後驗的 Hessian（u 尺度），
# fn 是 log 後驗。先縮放成對角線為 1（和參數單位無關），對每個不大於 delta 的特徵值，沿它的特徵方向
# 往兩邊各走一個縮放單位（約一個 SE）：
#   鞍點：有一邊的 log 後驗上升，這裡不是眾數 → 回傳 status = "saddle" 與上升那一邊的點，讓呼叫者從那裡重找；
#   平坦：兩邊幾乎不變（曲率 < flat_tol），資料與先驗都決定不了這個方向 → 報錯並列出方向上的參數；
#   雜訊：兩邊都下降、曲率是正的，只是 Hessian（數值差分或 AD 的捨入）算壞了 →
#         這個特徵值換成量到的曲率，status = "noise"，n_fixed 記錄換了幾個。
# 為什麼換成量到的曲率，而不是 doc1 §7.5 寫的截斷 max(λ, δ) 或平移 H + τI：這個 H 是拿來積分的
# （AGHQ 格點、IS 與 MH 的提議），每個方向的尺度都要對。平移讓所有方向一起變寬；截斷到 δ 讓壞方向寬到
# 1/sqrt(δ) 個 SE，格點與提議都放到沒有質量的地方。量到的曲率就是那個方向真正的尺度。
# flat_tol = 1e-4：縮放後的曲率 c 表示這個方向的後驗 SD 是邊際尺度的 1/sqrt(c) 倍，c < 1e-4 就是
# 100 倍以上，等於資料與先驗只決定得了其他方向（這是判斷用的選擇，不是定理）。
# 正定時（chol 成功）原樣回傳，status = "pd"
hess_classify <- function(h, fn, mode, labels = NULL, caller = "jaba_elgm", delta = 1e-8, flat_tol = 1e-4) {
  d <- nrow(h)
  if (is.null(labels)) labels <- paste0("par", seq_len(d))
  if (!all(is.finite(h))) {
    stop(caller, ": the Hessian of the log posterior at the mode is not finite; check the model or give `start`",
      call. = FALSE)
  }
  sc <- sqrt(abs(diag(h)))
  sc[!is.finite(sc) | sc < 1e-12] <- 1
  s <- h / outer(sc, sc)
  s <- (s + t(s)) / 2
  ev <- base::eigen(s, symmetric = TRUE)
  # ARM64 Accelerate 的 chol() 對最小特徵值 ~1e-16 的奇異矩陣仍會成功，必須同時檢查縮放特徵值 > delta
  if (all(ev$values > delta) && !is.null(tryCatch(chol(h), error = function(e) NULL))) {
    return(list(h = h, status = "pd", n_fixed = 0L))
  }
  f0 <- fn(mode)
  lam <- ev$values
  n_fixed <- 0L
  for (j in which(lam <= delta)) {
    v_u <- ev$vectors[, j] / sc
    # 一個縮放單位走出定義域（log 後驗不是有限值）時步長減半；曲率除以步長平方。
    # 縮放用的是壞掉的對角線時，一個單位可能是好幾萬個真正的 SE，所以最多減半 50 次
    combo_of <- function(load) {
      top <- order(-abs(load))
      top <- top[abs(load[top]) >= 0.1 * max(abs(load))]
      paste(sprintf("%+.2f %s", load[top], labels[top]), collapse = " ")
    }
    step <- 1
    for (tries in 0:50) {
      fp <- tryCatch(fn(mode + step * v_u), error = function(e) NaN)
      fm <- tryCatch(fn(mode - step * v_u), error = function(e) NaN)
      if (is.finite(fp) && is.finite(fm)) break
      step <- step / 2
    }
    if (!is.finite(fp) || !is.finite(fm)) {
      stop(sprintf(paste0("%s: the Hessian of the log posterior at the mode is not positive definite, and the log ",
        "posterior cannot be evaluated next to the mode along %s; check the model or give `start`"), caller,
        combo_of(ev$vectors[, j])), call. = FALSE)
    }
    up <- max(c(fp, fm) - f0)
    if (up > 1e-6 * max(1, abs(f0))) {
      better <- if (fp >= fm) 1 else -1
      return(list(h = h, status = "saddle", escape = mode + better * step * v_u, rise = up))
    }
    curv <- 2 * (f0 - (fp + fm) / 2) / step^2
    if (curv < flat_tol) {
      change <- max(abs(c(fp, fm) - f0))
      stop(sprintf(paste0("%s: the log posterior is flat at the mode along %s (it changes by %.2g one standard ",
        "error either way), so the data and priors do not determine this combination of the parameters. ",
        "Give these parameters informative priors, fix one of them, or reparameterize"), caller,
        combo_of(ev$vectors[, j]), change / step^2), call. = FALSE)
    }
    lam[j] <- curv
    n_fixed <- n_fixed + 1L
  }
  s_fix <- ev$vectors %*% (lam * t(ev$vectors))
  h_fix <- s_fix * outer(sc, sc)
  list(h = (h_fix + t(h_fix)) / 2, status = "noise", n_fixed = n_fixed)
}
