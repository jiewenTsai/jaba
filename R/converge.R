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
