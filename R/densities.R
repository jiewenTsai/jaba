# 對數密度與決定性函數：nimble 標準化後的名稱 → AD 可用的 R 函數（逐元素向量）

# log|M|（對稱正定）：用 RTMB::dmvnorm 在 0 的值反推，行列式走 RTMB 的 atomic，不在帶子上逐元素做 Cholesky
ad_logdet <- function(m_sym) {
  p <- nrow(m_sym)
  zero <- rep(0, p)
  -2 * RTMB::dmvnorm(zero, zero, m_sym, log = TRUE) - p * log(2 * pi)
}

# ---- 對數密度：參數名稱用 nimble 標準化後的名稱，回傳逐元素向量 ----
vec_dist <- list(
  dnorm = function(x, mean, sd) RTMB::dnorm(x, mean, sd, log = TRUE),
  dlnorm = function(x, meanlog, sdlog) RTMB::dnorm(log(x), meanlog, sdlog, log = TRUE) - log(x),
  dbern = function(x, size = 1, prob) RTMB::dbinom(x, 1, prob, log = TRUE),
  dbin = function(x, prob, size) RTMB::dbinom(x, size, prob, log = TRUE),
  # dbern(ilogit(eta)) 與 dbin(ilogit(eta), n) 改寫成這兩個（見 build.R 的 stmt_row）：
  # 在 logit 尺度上算，eta > 37 時 ilogit 不會變成 1，log(1 - p) 不會是 -Inf
  dbern_logit = function(x, size = 1, eta) RTMB::dbinom_robust(x, 1, eta, log = TRUE),
  dbin_logit = function(x, size, eta) RTMB::dbinom_robust(x, size, eta, log = TRUE),
  # probit：log Phi(eta) 與 log Phi(-eta) 用 RTMB 的 log.p（eta = -40 時仍準）
  dbern_probit = function(x, size = 1, eta) {
    x * RTMB::pnorm(eta, log.p = TRUE) + (1 - x) * RTMB::pnorm(-eta, log.p = TRUE)
  },
  dbin_probit = function(x, size, eta) {
    lchoose(size, x) + x * RTMB::pnorm(eta, log.p = TRUE) + (size - x) * RTMB::pnorm(-eta, log.p = TRUE)
  },
  # cloglog：p = 1 - exp(-exp(eta))，log(1 - p) = -exp(eta)，log p = log(1 - exp(-exp(eta)))
  dbern_cloglog = function(x, size = 1, eta) {
    x * RTMB::logspace_sub(0 * eta, -exp(eta)) - (1 - x) * exp(eta)
  },
  dbin_cloglog = function(x, size, eta) {
    lchoose(size, x) + x * RTMB::logspace_sub(0 * eta, -exp(eta)) - (size - x) * exp(eta)
  },
  # lambda 可能剛好是 0（零膨脹寫成 dpois(lambda * (1 - zero[i]))，邊際化時的結構零那一類）：
  # 加 1e-300 讓 log(0) 與導數都有限（y > 0 時 log p 約 -690 y，等於機率 0）
  dpois = function(x, lambda) x * log(lambda + 1e-300) - lambda - lgamma(x + 1),
  # dpois(exp(eta)) 改寫成這個（見 build.R 的 stmt_row）：log(lambda) 直接用 eta，eta < -745 時不會是 log(0)
  dpois_log = function(x, log_lambda) x * log_lambda - exp(log_lambda) - lgamma(x + 1),
  dexp = function(x, rate) RTMB::dexp(x, rate, log = TRUE),
  dexp_nimble = function(x, rate) RTMB::dexp(x, rate, log = TRUE),
  dgamma = function(x, shape, scale) RTMB::dgamma(x, shape, scale = scale, log = TRUE),
  # nimble 把 dinvgamma 標準化成 (shape, rate)，scale = 1 / rate
  dinvgamma = function(x, shape, rate) {
    scale <- 1 / rate
    shape * log(scale) - lgamma(shape) - (shape + 1) * log(x) - scale / x
  },
  dbeta = function(x, shape1, shape2) RTMB::dbeta(x, shape1, shape2, log = TRUE),
  # 支撐由界限處理：外層參數的 lower／upper 取自 min、max（default_bounds），sr 格點必須落在支撐內
  dunif = function(x, min, max) 0 * x - log(max - min),
  dlogis = function(x, location, scale) RTMB::dlogis(x, location, scale, log = TRUE),
  dt_nonstandard = function(x, df, mu, sigma) RTMB::dt((x - mu) / sigma, df, log = TRUE) - log(sigma),
  dt = function(x, df, mu, sigma) RTMB::dt((x - mu) / sigma, df, log = TRUE) - log(sigma),
  dweib = function(x, shape, scale) RTMB::dweibull(x, shape, scale, log = TRUE),
  dnegbin = function(x, prob, size) RTMB::dnbinom(x, size, prob, log = TRUE),
  # sinh-arcsinh（Jones & Pewsey 2009；gamlss 的 SHASHo）：nu 偏態、tau 尾部（tau < 1 厚尾）
  dshash = function(x, mu, sigma, nu, tau) {
    z <- (x - mu) / sigma
    s <- tau * asinh(z) - nu
    log(tau) + log(cosh(s)) - log(sigma) - 0.5 * log(2 * pi) - 0.5 * log(1 + z^2) - 0.5 * sinh(s)^2
  },
  # 非對稱 Laplace（Yu & Moyeed 2001）：mu 是 tau 分量，貝氏分量迴歸的概似。
  # 在 x = mu 不可微：ML 的梯度在那裡不連續（同 rq 的檢查函數），貝氏外層（MCMC）沒有這個問題
  dald = function(x, mu, sigma, tau) {
    u <- (x - mu) / sigma
    log(tau) + log(1 - tau) - log(sigma) - 0.5 * (abs(u) + (2 * tau - 1) * u)
  },
  # PC prior（Simpson et al. 2017）：P(sigma > u) = alpha，lambda = -log(alpha) / u
  # dpc_sd 給標準差（就是指數分配）；dpc_prec 給精準度 tau = 1 / sigma^2（INLA 的 pc.prec）
  dpc_sd = function(x, u, alpha) {
    lambda <- -log(alpha) / u
    log(lambda) - lambda * x
  },
  dpc_prec = function(x, u, alpha) {
    lambda <- -log(alpha) / u
    log(lambda / 2) - 1.5 * log(x) - lambda / sqrt(x)
  },
  dflat = function(x) 0 * x,
  dhalfflat = function(x) 0 * x,
  # log(p) 用平滑正值版（見 log_pos_call()）：序位類別的累積機率相減在極端點會是 0 或負的捨入誤差
  dcat = function(x, prob) {
    p <- prob[x]
    log(0.5 * (p + sqrt(p * p + 1e-30))) - log(sum(prob))
  },
  # 序位 logit：P(y = k) = F(cut[k] - eta) - F(cut[k - 1] - eta)，F = plogis。逐列版（cut 是向量）
  dordlogit = function(x, eta, cut) {
    do.call(ordlogit_cols, c(list(x, eta), lapply(seq_along(cut), \(k) cut[k])))
  },
  # 向量化版：每個切點一個引數（長度 1 或和 x 一樣長，例如 cut[item, k]）
  dordlogit_cols = function(x, eta, ...) ordlogit_cols(x, eta, ...),
  # 序位 probit（Blimp 的 ORDINAL）：F = pnorm
  dordprobit = function(x, eta, cut) {
    do.call(ordprobit_cols, c(list(x, eta), lapply(seq_along(cut), \(k) cut[k])))
  },
  dordprobit_cols = function(x, eta, ...) ordprobit_cols(x, eta, ...),
  # jaba(dcat_sum_one = TRUE)：機率已加總為 1，不正規化
  dcat_sum_one = function(x, prob) {
    p <- prob[x]
    log(0.5 * (p + sqrt(p * p + 1e-30)))
  },
  # nimble 的 dmnorm 標準化成 cholesky（上三角）＋ prec_param；
  # mat：引擎把提升的 chol(X) 節點換回 X 時直接給矩陣（prec_param = 1 時是精確矩陣），不做 Cholesky
  dmnorm_chol = function(x, mean, cholesky, prec_param, mat = NULL) {
    m_full <- if (is.null(mat)) t(cholesky) %*% cholesky else mat
    sig <- if (prec_param == 1) solve(m_full) else m_full
    RTMB::dmvnorm(x, mean, sig, log = TRUE)
  },
  ddirch = function(x, alpha) lgamma(sum(alpha)) - sum(lgamma(alpha)) + sum((alpha - 1) * log(x)),
  # nimble 把 dwish(R = , df) 標準化成 cholesky = chol(R)、scale_param = 0；dwish(S = , df) 則是 chol(S)、1
  dwish = function(x, cholesky, df, scale_param, mat = NULL) {
    p <- nrow(x)
    log_det_x <- ad_logdet(x)
    chol_mat <- if (is.null(mat)) t(cholesky) %*% cholesky else mat
    log_det_chol <- if (is.null(mat)) 2 * sum(log(diag(cholesky))) else ad_logdet(mat)
    if (scale_param == 1) {
      log_det_scale <- log_det_chol
      trace_term <- sum(diag(solve(chol_mat, x)))
    } else {
      log_det_scale <- -log_det_chol
      trace_term <- sum(diag(chol_mat %*% x))
    }
    lmgamma <- p * (p - 1) / 4 * log(pi) + sum(lgamma(df / 2 + (1 - seq_len(p)) / 2))
    (df - p - 1) / 2 * log_det_x - trace_term / 2 - df * p / 2 * log(2) - df / 2 * log_det_scale - lmgamma
  },
  # 逆 Wishart：scale_param = 1 時 cholesky = chol(S)（S 是 Ψ），0 時是 chol(R)，R = S 的反矩陣
  dinvwish = function(x, cholesky, df, scale_param, mat = NULL) {
    p <- nrow(x)
    log_det_x <- ad_logdet(x)
    chol_mat <- if (is.null(mat)) t(cholesky) %*% cholesky else mat
    log_det_chol <- if (is.null(mat)) 2 * sum(log(diag(cholesky))) else ad_logdet(mat)
    if (scale_param == 1) {
      log_det_psi <- log_det_chol
      trace_term <- sum(diag(chol_mat %*% solve(x)))
    } else {
      log_det_psi <- -log_det_chol
      trace_term <- sum(diag(solve(chol_mat, solve(x))))
    }
    lmgamma <- p * (p - 1) / 4 * log(pi) + sum(lgamma(df / 2 + (1 - seq_len(p)) / 2))
    df / 2 * log_det_psi - (df + p + 1) / 2 * log_det_x - trace_term / 2 - df * p / 2 * log(2) - lmgamma
  }
)

# ---- 決定性函數（nimble 的名稱 → AD 可用的 R 函數）----
vec_fun <- list(
  expit = function(x) 1 / (1 + exp(-x)),
  ilogit = function(x) 1 / (1 + exp(-x)),
  logit = function(x) log(x / (1 - x)),
  icloglog = function(x) 1 - exp(-exp(x)),
  cloglog = function(x) log(-log(1 - x)),
  phi = function(x) RTMB::pnorm(x),
  iprobit = function(x) RTMB::pnorm(x),
  probit = function(x) RTMB::qnorm(x),
  pow = function(a, b) a^b,
  inprod = function(v1, v2) sum(v1 * v2),
  equals = function(a, b) as.numeric(a == b),
  nimC = function(...) c(...),
  nimEquals = function(a, b) as.numeric(a == b),
  # tanh 寫成 1 − 2 / (e^{2x} + 1)，兩端都不會溢位成 NaN
  tanh = function(x) 1 - 2 / (exp(2 * x) + 1),
  atanh = function(x) 0.5 * log((1 + x) / (1 - x)),
  inverse = function(x) solve(x),
  # step(x) = 1(x ≥ 0)：AD 不能比較大小，改用 (1 + sign(x)) / 2（只有 x 恰好 0 時給 0.5，JAGS 給 1）
  step = function(x) if (inherits(x, "advector")) (1 + sign(x)) / 2 else as.numeric(x >= 0),
  nimStep = function(x) if (inherits(x, "advector")) (1 + sign(x)) / 2 else as.numeric(x >= 0),
  # diag(向量) → 對角矩陣（AD 也可）；diag(矩陣) → 對角元素
  diag = function(x) {
    if (length(dim(x)) == 2) return(base::diag(x))
    if (length(x) == 1 && !inherits(x, "advector")) return(base::diag(x))
    # 向量 x 沿欄循環：(i, j) 元素是 x_i × 1(i = j)
    RTMB::AD(base::diag(length(x))) * x
  },
  logdet = function(x) ad_logdet(x)
)

# 可以逐元素向量化的函數
elementwise_fns <- c("+", "-", "*", "/", "^", "(", "exp", "log", "sqrt", "expit", "ilogit", "logit",
  ".lse_n", "icloglog", "cloglog", "phi", "iprobit", "probit", "pow", "lgamma", "gamma", "abs", "pnorm", "tanh", "atanh", "step", "nimStep", "sign")


# 多列版：x 是 n × p 矩陣，回傳每列的對數密度
vec_dist$dmnorm_rows <- function(x, mean, cholesky, prec_param, mat = NULL) {
  chol_prod <- if (is.null(mat)) t(cholesky) %*% cholesky else mat
  sig <- if (prec_param == 1) solve(chol_prod) else chol_prod
  ones <- matrix(1, nrow(x), 1)
  xc <- x - ones %*% matrix(mean, 1)
  RTMB::dmvnorm(xc, 0 * mean, sig, log = TRUE)
}


# ---- nimble 不認得的 jaba 分配：剖析前登記給 nimble（只用來剖析，jaba 不執行也不編譯它們） ----
jaba_only_dists <- list(
  dordlogit = list(BUGSdist = "dordlogit(eta, cut)", discrete = TRUE, range = c(1, Inf),
    types = c("value = double(0)", "eta = double(0)", "cut = double(1)")),
  dordprobit = list(BUGSdist = "dordprobit(eta, cut)", discrete = TRUE, range = c(1, Inf),
    types = c("value = double(0)", "eta = double(0)", "cut = double(1)")),
  dshash = list(BUGSdist = "dshash(mu, sigma, nu, tau)",
    types = c("value = double(0)", "mu = double(0)", "sigma = double(0)", "nu = double(0)", "tau = double(0)")),
  dald = list(BUGSdist = "dald(mu, sigma, tau)",
    types = c("value = double(0)", "mu = double(0)", "sigma = double(0)", "tau = double(0)")),
  dpc_sd = list(BUGSdist = "dpc_sd(u, alpha)", range = c(0, Inf),
    types = c("value = double(0)", "u = double(0)", "alpha = double(0)")),
  dpc_prec = list(BUGSdist = "dpc_prec(u, alpha)", range = c(0, Inf),
    types = c("value = double(0)", "u = double(0)", "alpha = double(0)"))
)

# 程式碼用到 jaba 自己的分配時，在 globalenv 定義 nimbleFunction 並登記（每個名稱只做一次）
ensure_jaba_dists <- function(code) {
  used <- intersect(names(jaba_only_dists), all.names(code))
  for (nm in used) {
    known <- tryCatch({
      nimble::getDistributionInfo(nm)
      TRUE
    }, error = function(e) FALSE)
    if (known) next
    fns <- jaba_nimble_fns[[nm]]()
    assign(nm, fns$d, envir = globalenv())
    assign(sub("^d", "r", nm), fns$r, envir = globalenv())
    suppressMessages(nimble::registerDistributions(jaba_only_dists[nm], verbose = FALSE, userEnv = globalenv()))
  }
  invisible(used)
}

# nimbleFunction 版本（nimble 剖析與 simulate 用；jaba 的目標函數用上面的 vec_dist）
jaba_nimble_fns <- list(
  dordprobit = function() list(
    d = nimble::nimbleFunction(run = function(x = double(0), eta = double(0), cut = double(1),
                                             log = integer(0, default = 0)) {
      returnType(double(0))
      k_max <- length(cut) + 1
      if (x < 1 | x > k_max) {
        if (log) return(-Inf)
        return(0)
      }
      p_up <- 1
      if (x < k_max) p_up <- pnorm(cut[x] - eta, 0, 1)
      p_lo <- 0
      if (x > 1) p_lo <- pnorm(cut[x - 1] - eta, 0, 1)
      if (log) return(log(p_up - p_lo))
      return(p_up - p_lo)
    }),
    r = nimble::nimbleFunction(run = function(n = integer(0), eta = double(0), cut = double(1)) {
      returnType(double(0))
      u <- runif(1, 0, 1)
      k <- 1
      for (j in 1:length(cut)) {
        if (u > pnorm(cut[j] - eta, 0, 1)) k <- j + 1
      }
      return(k)
    })),
  dordlogit = function() list(
    d = nimble::nimbleFunction(run = function(x = double(0), eta = double(0), cut = double(1),
                                             log = integer(0, default = 0)) {
      returnType(double(0))
      k_max <- length(cut) + 1
      if (x < 1 | x > k_max) {
        if (log) return(-Inf)
        return(0)
      }
      p_up <- 1
      if (x < k_max) p_up <- 1 / (1 + exp(-(cut[x] - eta)))
      p_lo <- 0
      if (x > 1) p_lo <- 1 / (1 + exp(-(cut[x - 1] - eta)))
      if (log) return(log(p_up - p_lo))
      return(p_up - p_lo)
    }),
    r = nimble::nimbleFunction(run = function(n = integer(0), eta = double(0), cut = double(1)) {
      returnType(double(0))
      u <- runif(1, 0, 1)
      k <- 1
      for (j in 1:length(cut)) {
        if (u > 1 / (1 + exp(-(cut[j] - eta)))) k <- j + 1
      }
      return(k)
    })),
  dpc_sd = function() list(
    d = nimble::nimbleFunction(run = function(x = double(0), u = double(0), alpha = double(0),
                                             log = integer(0, default = 0)) {
      returnType(double(0))
      lambda <- -log(alpha) / u
      lp <- log(lambda) - lambda * x
      if (log) return(lp)
      return(exp(lp))
    }),
    r = nimble::nimbleFunction(run = function(n = integer(0), u = double(0), alpha = double(0)) {
      returnType(double(0))
      return(rexp(1, -log(alpha) / u))
    })),
  dpc_prec = function() list(
    d = nimble::nimbleFunction(run = function(x = double(0), u = double(0), alpha = double(0),
                                             log = integer(0, default = 0)) {
      returnType(double(0))
      lambda <- -log(alpha) / u
      lp <- log(lambda / 2) - 1.5 * log(x) - lambda / sqrt(x)
      if (log) return(lp)
      return(exp(lp))
    }),
    r = nimble::nimbleFunction(run = function(n = integer(0), u = double(0), alpha = double(0)) {
      returnType(double(0))
      s <- rexp(1, -log(alpha) / u)
      return(1 / (s * s))
    })),
  dshash = function() list(
    d = nimble::nimbleFunction(run = function(x = double(0), mu = double(0), sigma = double(0), nu = double(0),
                                             tau = double(0), log = integer(0, default = 0)) {
      returnType(double(0))
      z <- (x - mu) / sigma
      s <- tau * asinh(z) - nu
      lp <- log(tau) + log(cosh(s)) - log(sigma) - 0.5 * log(2 * pi) - 0.5 * log(1 + z^2) - 0.5 * sinh(s)^2
      if (log) return(lp)
      return(exp(lp))
    }),
    r = nimble::nimbleFunction(run = function(n = integer(0), mu = double(0), sigma = double(0), nu = double(0),
                                             tau = double(0)) {
      returnType(double(0))
      r <- rnorm(1, 0, 1)
      return(mu + sigma * sinh((asinh(r) + nu) / tau))
    })),
  dald = function() list(
    d = nimble::nimbleFunction(run = function(x = double(0), mu = double(0), sigma = double(0), tau = double(0),
                                             log = integer(0, default = 0)) {
      returnType(double(0))
      u <- (x - mu) / sigma
      lp <- log(tau) + log(1 - tau) - log(sigma) - 0.5 * (abs(u) + (2 * tau - 1) * u)
      if (log) return(lp)
      return(exp(lp))
    }),
    r = nimble::nimbleFunction(run = function(n = integer(0), mu = double(0), sigma = double(0), tau = double(0)) {
      returnType(double(0))
      p <- runif(1, 0, 1)
      if (p < tau) return(mu + sigma * log(p / tau) / (1 - tau))
      return(mu - sigma * log((1 - p) / (1 - tau)) / tau)
    }))
)

# 序位 logit 的對數機率，全程在 log 尺度（不會出現 F(a) - F(b) 相減的捨入誤差）：
#   k = 1：log F(c1 - eta) = -log(1 + exp(-(c1 - eta)))
#   k = K：log(1 - F(c_{K-1} - eta)) = -log(1 + exp(c_{K-1} - eta))
#   其他：log(exp(a) - exp(b)) - log(1 + exp(a)) - log(1 + exp(b))，a = c_k - eta、b = c_{k-1} - eta
# x 是資料（類別 1..K）；eta 與每個切點是長度 1 或 n 的向量
ordlogit_cols <- function(x, eta, ...) {
  "[<-" <- RTMB::ADoverload("[<-")
  cuts <- list(...)
  k_max <- length(cuts) + 1
  n <- max(length(x), length(eta))
  x <- rep_len(as.numeric(x), n)
  at <- function(v, sel) if (length(v) == 1) v[rep(1, length(sel))] else v[sel]
  out <- RTMB::AD(numeric(n))
  for (k in seq_len(k_max)) {
    sel <- which(x == k)
    if (length(sel) == 0) next
    e <- at(eta, sel)
    if (k == 1) {
      a <- at(cuts[[1]], sel) - e
      val <- -RTMB::logspace_add(0 * a, -a)
    } else if (k == k_max) {
      b <- at(cuts[[k_max - 1]], sel) - e
      val <- -RTMB::logspace_add(0 * b, b)
    } else {
      a <- at(cuts[[k]], sel) - e
      b <- at(cuts[[k - 1]], sel) - e
      val <- RTMB::logspace_sub(a, b) - RTMB::logspace_add(0 * a, a) - RTMB::logspace_add(0 * b, b)
    }
    out[sel] <- val
  }
  if (any(!x %in% seq_len(k_max))) out[!x %in% seq_len(k_max)] <- -Inf
  out
}

# 序位 probit 的對數機率：log F 用 pnorm(log.p = TRUE)，中間類別 log(F(a) - F(b)) 用 logspace_sub
ordprobit_cols <- function(x, eta, ...) {
  "[<-" <- RTMB::ADoverload("[<-")
  cuts <- list(...)
  k_max <- length(cuts) + 1
  n <- max(length(x), length(eta))
  x <- rep_len(as.numeric(x), n)
  at <- function(v, sel) if (length(v) == 1) v[rep(1, length(sel))] else v[sel]
  out <- RTMB::AD(numeric(n))
  for (k in seq_len(k_max)) {
    sel <- which(x == k)
    if (length(sel) == 0) next
    e <- at(eta, sel)
    if (k == 1) {
      a <- at(cuts[[1]], sel) - e
      val <- RTMB::pnorm(a, log.p = TRUE)
    } else if (k == k_max) {
      b <- at(cuts[[k_max - 1]], sel) - e
      val <- RTMB::pnorm(-b, log.p = TRUE)
    } else {
      a <- at(cuts[[k]], sel) - e
      b <- at(cuts[[k - 1]], sel) - e
      val <- RTMB::logspace_sub(RTMB::pnorm(a, log.p = TRUE), RTMB::pnorm(b, log.p = TRUE))
    }
    out[sel] <- val
  }
  if (any(!x %in% seq_len(k_max))) out[!x %in% seq_len(k_max)] <- -Inf
  out
}
