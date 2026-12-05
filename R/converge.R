# 判停與「差多少」的共同尺度：Newton 減量（doc2 E31、E4、E34；讀書筆記 doc1 §7.3）。
# ν = sqrt(gᵀ H⁻¹ g) 是二次近似下目前的點離（這個目標函數的）眾數有幾個聯合 SE：
# 和參數的單位無關（參數乘 1000 倍，g 除以 1000、H 除以 10⁶，ν 不變），不像 max|g| 依參數尺度而定。
# 也用來比較兩個目標函數（例如 q 點與 2q 點的求積）：把 g 換成另一個目標函數在這一點的梯度，
# ν 就是另一個目標函數的眾數離這一點幾個 SE。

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

# 接受眾數的門檻：離眾數 1e-3 個 SE 以內
nu_tol <- 1e-3

# nlminb 沒回報收斂時再判斷一次（E31、E34）。在 free 的參數上算 Hessian（AD，沒有時差分）與 ν：
#   ν < nu_tol：接受（nlminb 的訊息常是 false / singular convergence，其實已在眾數）；
#   否則 Hessian 正定時走最多 3 步 Newton（步長減半直到 fn 下降），再算一次 ν。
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
  invisible(obj$fn(out$par))
  out$newton_steps <- steps
  out$accepted <- is.finite(out$nu) && out$nu < nu_tol
  out
}

# 共變異 H⁻¹ 的因子 A（A Aᵀ = H⁻¹），用 chol(H) 一次加上 backsolve，不先求逆（E43）。
# u = 眾數 + A z 是 N(眾數, H⁻¹) 的抽樣；A 是上三角，log|det A| = sum(log(diag(A)))。
# H 不正定時回傳 NULL
cov_factor <- function(h) {
  r <- tryCatch(chol(h), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  backsolve(r, diag(nrow(r)))
}

# 眾數的 Hessian 不正定時分三類（E32；讀書筆記 doc1 §7.4）。h 是 -log 後驗的 Hessian（u 尺度），
# fn 是 log 後驗。先縮放成對角線為 1（和參數單位無關），對每個不大於 delta 的特徵值，沿它的特徵方向
# 往兩邊各走一個縮放單位（約一個 SE）：
#   鞍點：有一邊的 log 後驗上升，這裡不是眾數 → 回傳 status = "saddle" 與上升那一邊的點，讓呼叫者從那裡重找；
#   平坦：兩邊幾乎不變（曲率 < flat_tol），資料與先驗都決定不了這個方向 → 報錯並列出方向上的參數；
#   雜訊：兩邊都下降、曲率是正的，只是 Hessian（數值差分或 AD 的捨入）算壞了 →
#         這個特徵值換成量到的曲率，status = "noise"，n_fixed 記錄換了幾個。
# 正定時（chol 成功）原樣回傳，status = "pd"
hess_classify <- function(h, fn, mode, labels = NULL, caller = "jaba_elgm", delta = 1e-8, flat_tol = 1e-4) {
  if (!is.null(tryCatch(chol(h), error = function(e) NULL))) return(list(h = h, status = "pd", n_fixed = 0L))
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
