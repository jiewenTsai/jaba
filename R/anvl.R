# 選配的 anvl 後端（control = list(backend = "anvl")）：結構化 Laplace 層（R/louis.R）的核心改由 anvl
# （R → XLA 的 JIT，github.com/r-xla/anvl）計算。anvl 不在 Imports，jaba 載入時不載入它；
# 使用者要用時先跑 jaba_install_anvl()。預設仍是 RTMB。
#
# 只換核心：J 與它對 ψ 的梯度、節點的後驗權重 π（eval_x）、Louis Hessian（hess_xl）、外層梯度（gr，含三階項）。
# 內層 Newton、阻尼、停滯判斷、predict_psi、換中心（set_centre、moment_centre）都留在 R/louis.R。
# o（區塊的先驗、外層參數的先驗）的 Hessian 仍由 RTMB 的小磁帶給（predict_psi 要 J_xψ 的外層列）。
#
# 轉譯：讀 model$make_unit_f() 的 `.llu <- .llu + as.vector(.U %*% DENS)` 各行，DENS 裡每個下標都換成固定位置：
#   log_a[cbind(i, j)] -> .psi_get(3L)   （Laplace 變數，被微分的列函數的引數）
#   theta[person[r]]   -> .node_get(2L)  （θ 的節點值 [n_t, n]，隨中心改變）
#   mu_b[j]            -> .phi_get(1L)   （外層變數的取值）
# 索引只用到資料，準備時在 R 裡算一次。位置一律由 idx 反查：陣列元素 idx[j] 是 pars 的第 j 個元素，
# 和 louis_obj() 的 unpack()、u_mat 的列、ψ 的位置相同。
# anvl 缺的規則（2026-12-07）：dot_general、max、lu 沒有前向規則，所以逐列的部分（前向微分）只用逐元素運算
# 與加總，類別的 log-sum-exp 減平均（和 jaba 的 lse_cols 相同），log det 用 Cholesky。
# 原型與核對：lab-log E72（A1），E74（接進套件）。

# 支援範圍：錯誤訊息列出
anvl_coverage <- paste0(
  "control = list(backend = \"anvl\") covers the structured Laplace layer (laplace_engine = \"louis\") ",
  "of jaba_ml() and of the frozen grid in jaba_elgm()/jaba_mcmc(), for models with: one quadrature (`sr`) ",
  "variable, no `marginalize`, identity/log/logit transforms, outer parameters outside the Laplace blocks, ",
  "and the densities normal, bernoulli(logit = ), partial_credit (dpcm_cols, dtppcm_cols), categorical_logit ",
  "(dcatlogit_cols), gamma, beta, lognormal, exponential and pc_sd. Not covered: control$laplace_is, options(jaba.louis_shared)")

anvl_stop <- function(why) {
  stop("jaba: backend = \"anvl\" cannot be used here: ", why, ".\n", anvl_coverage, call. = FALSE)
}

#' Install the optional anvl backend
#'
#' jaba computes the structured Laplace layer with RTMB by default.
#' `control = list(backend = "anvl")` in [jaba_ml()] computes its core
#' (the Louis Hessian and the adjoint gradient) with anvl, which compiles it
#' with XLA. anvl is not needed otherwise and is never loaded with jaba.
#' This function installs pjrt, stablehlo and anvl from GitHub (r-xla) and
#' downloads the PJRT CPU plugin.
#'
#' pjrt is built from source. It needs a C++20 compiler and the protobuf
#' library with its headers and `protoc` (on Debian or Ubuntu the packages
#' `libprotobuf-dev` and `protobuf-compiler`). The PJRT plugin is downloaded
#' to `tools::R_user_dir("pjrt", "cache")`.
#'
#' @param lib Library to install into.
#' @param ref Git branches (or tags) of `pjrt`, `stablehlo` and `anvl`.
#' @param plugin Download the PJRT CPU plugin as well.
#' @return The installed versions, invisibly.
#' @examples
#' \dontrun{
#' jaba_install_anvl()
#' fit <- jaba_ml(model, control = list(backend = "anvl"))
#' }
#' @export
jaba_install_anvl <- function(lib = .libPaths()[1], ref = c(pjrt = "develop", stablehlo = "develop", anvl = "main"),
                              plugin = TRUE) {
  pkgs <- c("pjrt", "stablehlo", "anvl")
  ref <- ref[pkgs]
  if (anyNA(ref)) stop("jaba_install_anvl: `ref` needs entries for pjrt, stablehlo and anvl", call. = FALSE)
  if (!nzchar(Sys.which("protoc"))) {
    warning("jaba_install_anvl: `protoc` was not found; pjrt needs the protobuf library and compiler ",
      "(Debian/Ubuntu: libprotobuf-dev protobuf-compiler)", call. = FALSE)
  }
  tmp <- tempfile("jaba_anvl_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  src <- character()
  for (p in pkgs) {
    url <- sprintf("https://codeload.github.com/r-xla/%s/tar.gz/refs/heads/%s", p, ref[[p]])
    tgz <- file.path(tmp, paste0(p, ".tar.gz"))
    utils::download.file(url, tgz, mode = "wb", quiet = TRUE)
    out <- file.path(tmp, p)
    utils::untar(tgz, exdir = out)
    src[[p]] <- list.dirs(out, recursive = FALSE)[1]
  }
  # CRAN 上的相依套件先裝（三個 r-xla 套件互相依賴，最後依序從原始碼裝）
  deps <- unique(unlist(lapply(src, \(d) {
    dcf <- read.dcf(file.path(d, "DESCRIPTION"), fields = c("Depends", "Imports", "LinkingTo"))
    x <- unlist(strsplit(paste(dcf[!is.na(dcf)], collapse = ","), ","))
    trimws(sub("\\(.*", "", x))
  })))
  base_pkgs <- rownames(utils::installed.packages(priority = "base"))
  deps <- setdiff(deps[nzchar(deps)], c("R", pkgs, base_pkgs))
  missing <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) utils::install.packages(missing, lib = lib)
  for (p in pkgs) utils::install.packages(src[[p]], lib = lib, repos = NULL, type = "source")
  if (plugin) getExportedValue("pjrt", "install_pjrt")()
  ver <- vapply(pkgs, \(p) as.character(utils::packageVersion(p, lib.loc = lib)), character(1))
  invisible(ver)
}

# anvl 能不能用：套件裝了、PJRT 外掛下載了
anvl_available <- function() {
  if (!requireNamespace("anvl", quietly = TRUE)) return(list(ok = FALSE, why = "the package anvl is not installed"))
  if (!isTRUE(getExportedValue("pjrt", "plugins_downloaded")("cpu"))) {
    return(list(ok = FALSE, why = "the PJRT CPU plugin has not been downloaded"))
  }
  list(ok = TRUE, why = "")
}

anvl_require <- function() {
  av <- anvl_available()
  if (!av$ok) stop("jaba: control = list(backend = \"anvl\") needs anvl: ", av$why, ". Run jaba_install_anvl() ",
    "once (see ?jaba_install_anvl), or use the default backend = \"rtmb\"", call. = FALSE)
  invisible(TRUE)
}

# control$backend 用在結構化 Laplace 以外的地方時停下（jaba_ml() 與 freeze_adaptive() 的入口）
anvl_check_model <- function(model, control) {
  if (!identical(control$backend, "anvl")) return(invisible(FALSE))
  # adaptive_ml() 每一輪交給 jaba_ml() 的模式已經帶著 louis 物件（sr_adaptive 拿掉了）
  if (is_louis(model$obj)) return(invisible(TRUE))
  if (is.null(model$sr_adaptive) || length(model$layers$random) == 0) {
    anvl_stop("the model has no Laplace layer integrated over adaptive quadrature (it needs `laplace()` and `quadrature()` variables)")
  }
  if (identical(control$laplace_engine, "tmb")) anvl_stop("laplace_engine = \"tmb\" was asked for")
  anvl_require()
  invisible(TRUE)
}

anvl_f64 <- function(x) anvl::nv_array(x, dtype = "f64")
anvl_i32 <- function(x) anvl::nv_array(as.integer(x), dtype = "i32")
anvl_s64 <- function(x) anvl::nv_scalar(x, dtype = "f64")
anvl_dt <- function(expr) anvl::with_default_dtypes(c(float = "f64"), expr)

# ---- 轉譯（純 R）：model 與 louis_plan() 的結果 → 每一行的密度式、取值位置 ----
anvl_prepare <- function(model, plan) {
  lay <- model$layers
  ir <- model$ir
  if (length(lay$sr) != 1) anvl_stop(sprintf("the model has %d quadrature variables (one is covered)", length(lay$sr)))
  if (length(lay$marginalize) > 0) anvl_stop("the model marginalizes a discrete variable")
  tr <- ir$layer$transform
  kinds <- vapply(tr, \(x) x$kind, character(1))
  bad_tr <- !kinds %in% c("identity", "log", "logit")
  if (any(bad_tr)) {
    anvl_stop(paste0("the transforms ", paste(unique(kinds[bad_tr]), collapse = ", "), " are used (",
      paste(names(kinds)[bad_tr], collapse = ", "), ")"))
  }
  ul <- sr_unit_info(model)$ul
  n_unit <- ul$n_unit
  fu <- model$make_unit_f(ul$unit_gid, n_unit)
  ue <- environment(fu)
  stmts <- as.list(body(fu))[-1]
  is_llu <- vapply(stmts, \(s) is.call(s) && identical(s[[1]], as.name("<-")) &&
    identical(s[[2]], as.name(".llu")) && is.call(s[[3]]) && length(s[[3]]) == 3, logical(1))
  other_txt <- vapply(stmts[!is_llu], \(s) paste(deparse(s, width.cutoff = 500), collapse = " "), character(1))
  skip <- grepl(paste0("^(\\.ll|\\.jac|\\.llu) <- (0|numeric)|RTMB::AD\\(\\.init|^\\.tr <- \\.tr_|<- \\.tr\\$x$|",
    "\\.jac \\+ \\.tr\\$jac|^\\.llu\\[.*\\] <- \\.llu\\[.*\\] \\+ \\.jac$|\\.put_random|^\\.llu$|RTMB::OBS\\("), other_txt)
  if (any(!skip)) anvl_stop(paste0("the generated code has statements the translator does not read: ",
    paste(other_txt[!skip], collapse = "; ")))
  rnd <- plan$rnd
  sr <- lay$sr
  fixed <- setdiff(plan$nm_other, rnd)
  idx <- model$idx
  dims_of <- function(v) {
    val <- ir$values[[v]]
    if (is.null(dim(val))) length(val) else dim(val)
  }
  # 陣列元素 → pars 位置（idx 反查）
  pars_pos <- function(v) {
    p <- rep(NA_integer_, prod(dims_of(v)))
    p[idx[[v]]] <- seq_along(idx[[v]])
    p
  }
  psi_off <- stats::setNames(cumsum(c(0, plan$len[rnd]))[seq_along(rnd)], rnd)
  pos_of <- lapply(stats::setNames(rnd, rnd), \(v) psi_off[[v]] + pars_pos(v))
  sr_row <- pars_pos(sr)
  fixed_pos <- lapply(stats::setNames(fixed, fixed), pars_pos)
  sites <- list(psi = list(), node = list(), phi = list())
  lin_index <- function(args, dm) {
    if (length(args) == 2) {
      i <- as.integer(eval(args[[1]], ue))
      j <- as.integer(eval(args[[2]], ue))
      n <- max(length(i), length(j))
      return((rep_len(j, n) - 1L) * dm[1] + rep_len(i, n))
    }
    if (length(args) != 1) anvl_stop("a subscript with more than two indices is used")
    ix <- eval(args[[1]], ue)
    if (is.matrix(ix)) {
      if (ncol(ix) != 2) anvl_stop("a matrix subscript with more than two columns is used")
      return((as.integer(ix[, 2]) - 1L) * dm[1] + as.integer(ix[, 1]))
    }
    as.integer(ix)
  }
  lines <- list()
  rewrite <- function(e, li) {
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("[")) && is.name(e[[2]])) {
      nm <- as.character(e[[2]])
      args <- as.list(e)[-(1:2)]
      if (nm %in% rnd) {
        pos <- pos_of[[nm]][lin_index(args, dims_of(nm))]
        if (anyNA(pos)) anvl_stop(paste0("a row reads an element of ", nm, " that is data, not a Laplace element"))
        sites$psi[[length(sites$psi) + 1L]] <<- list(var = nm, pos = pos, line = li)
        return(call(".psi_get", length(sites$psi)))
      }
      if (nm == sr) {
        # θ 有一部分是資料時（缺值自動成為求積變數），讀到資料元素的列用常數（那些列不屬於任何單位）
        lin <- lin_index(args, dims_of(sr))
        rows <- sr_row[lin]
        const <- ifelse(is.na(rows), as.numeric(ir$values[[sr]])[lin], 0)
        if (anyNA(const)) anvl_stop(paste0("a row reads an element of ", sr, " that has no value"))
        sites$node[[length(sites$node) + 1L]] <<- list(rows = rows, const = const, line = li)
        return(call(".node_get", length(sites$node)))
      }
      if (nm %in% fixed) {
        pos <- fixed_pos[[nm]][lin_index(args, dims_of(nm))]
        if (anyNA(pos)) anvl_stop(paste0("a row reads an element of ", nm, " that is data"))
        sites$phi[[length(sites$phi) + 1L]] <<- list(var = nm, pos = pos)
        return(call(".phi_get", length(sites$phi)))
      }
      return(e)
    }
    for (q in seq_along(e)[-1]) {
      if (!is.null(e[[q]])) e[[q]] <- rewrite(e[[q]], li)
    }
    e
  }
  known_d <- paste0(".d_", c("dnorm", "dbern_logit", "dtppcm_cols", "dpcm_cols", "dcatlogit_cols",
    "dgamma", "dbeta", "dlnorm", "dexp", "dpc_sd"))
  for (s in stmts[is_llu]) {
    agg <- s[[3]][[3]]
    mm <- agg[[2]]
    if (!identical(agg[[1]], as.name("as.vector")) || !is.call(mm) || !identical(mm[[1]], as.name("%*%"))) {
      anvl_stop("a unit line of the generated code has an unexpected form")
    }
    u_mat <- get(as.character(mm[[2]]), envir = ue)
    unit <- u_mat@i + 1L
    li <- length(lines) + 1L
    lines[[li]] <- list(dens = NULL, unit = unit, glob = all(unit == n_unit + 1L), n = length(unit))
    lines[[li]]$dens <- rewrite(mm[[3]], li)
    nms <- all.names(lines[[li]]$dens)
    d_used <- unique(grep("^\\.d_", nms, value = TRUE))
    if (any(!d_used %in% known_d)) {
      anvl_stop(paste0("the densities ", paste(sub("^\\.d_", "", setdiff(d_used, known_d)), collapse = ", "),
        " are used"))
    }
    bare <- intersect(nms, c(rnd, sr))
    if (length(bare) > 0) anvl_stop(paste0(bare[1], " is used without a subscript"))
    bare_fixed <- intersect(nms, fixed)
    for (v in bare_fixed) {
      if (length(idx[[v]]) != prod(dims_of(v))) anvl_stop(paste0(v, " (partly data) is used without a subscript"))
    }
  }
  if (length(lines) == 0) anvl_stop("the generated code has no unit lines")
  # 每一行的 ψ 取值要逐列對齊（每列一個值）
  for (e in seq_along(sites$psi)) {
    l <- lines[[sites$psi[[e]]$line]]
    if (length(sites$psi[[e]]$pos) == 1) sites$psi[[e]]$pos <- rep(sites$psi[[e]]$pos, l$n)
    if (length(sites$psi[[e]]$pos) != l$n) anvl_stop(paste0("a subscript of ", sites$psi[[e]]$var, " is not one value per row"))
  }
  for (e in seq_along(sites$node)) {
    l <- lines[[sites$node[[e]]$line]]
    if (l$glob) anvl_stop(paste0(sr, " enters a term outside the quadrature units"))
    if (length(sites$node[[e]]$rows) == 1) {
      sites$node[[e]]$rows <- rep(sites$node[[e]]$rows, l$n)
      sites$node[[e]]$const <- rep(sites$node[[e]]$const, l$n)
    }
    if (length(sites$node[[e]]$rows) != l$n) anvl_stop(paste0("a subscript of ", sr, " is not one value per row"))
  }
  if (length(sites$psi) == 0) anvl_stop("no row reads a Laplace variable")
  ent_line <- vapply(sites$psi, \(x) x$line, integer(1))
  slot <- stats::ave(seq_along(ent_line), ent_line, FUN = seq_along)
  fixed_tr <- stats::setNames(vapply(fixed, \(v) tr[[v]]$kind %||% "identity", character(1)), fixed)
  list(ue = ue, lines = lines, sites = sites, ent_line = ent_line, slot = slot, n_unit = n_unit, k = plan$k,
    fixed = fixed, fixed_len = plan$len[fixed], fixed_tr = fixed_tr, bayes = isTRUE(model$bayes))
}

# ---- 密度（anvl 或 R 的值；unit 行的列是 [n_t, n]，glob 行是 [n]） ----
anvl_make_env <- function(prep, st) {
  env <- new.env(parent = prep$ue)
  f64 <- anvl_f64
  rw <- function(v) {
    if (is.numeric(v) || is.logical(v)) {
      v <- as.numeric(v)
      if (length(v) == 1) return(v)
      if (st$mode == "unit") return(f64(matrix(rep(v, each = st$n_t), st$n_t)))
      return(f64(v))
    }
    dm <- dim(v)
    if (length(dm) == 0) return(v)
    if (st$mode == "unit" && length(dm) == 1) {
      return(anvl::nv_broadcast_to(anvl::nv_reshape(v, c(1L, dm)), c(st$n_t, dm)))
    }
    v
  }
  st$rw <- rw
  onehot <- function(x, k_max) {
    x <- as.integer(x)
    lapply(seq_len(k_max), \(cat_k) rw(as.numeric(x == cat_k)))
  }
  # log P(x) = z_x − log Σ exp(z)，log-sum-exp 減平均（max 沒有前向規則）
  logit_pick <- function(x, z) {
    z <- lapply(z, rw)
    oh <- onehot(x, length(z))
    s <- Reduce(`+`, z) / length(z)
    lse <- s + log(Reduce(`+`, lapply(z, \(v) exp(v - s))))
    Reduce(`+`, Map(`*`, oh, z)) - lse
  }
  pcm_core <- function(x, eta, discs, cuts) {
    eta <- rw(eta)
    z <- list(eta * 0)
    for (k in seq_along(cuts)) z[[k + 1]] <- z[[k]] + rw(discs[[k]]) * (eta - rw(cuts[[k]]))
    logit_pick(x, z)
  }
  dist <- list(
    dnorm = function(x, mean, sd) {
      x <- rw(x)
      mean <- rw(mean)
      sd <- rw(sd)
      -0.5 * ((x - mean) / sd)^2 - log(sd) - 0.5 * log(2 * pi)
    },
    dbern_logit = function(x, size = 1, eta) {
      eta <- rw(eta)
      rw(x) * eta - log1p(exp(eta))
    },
    dtppcm_cols = function(x, eta, ...) {
      a <- list(...)
      h <- length(a) / 2
      pcm_core(x, eta, a[h + seq_len(h)], a[seq_len(h)])
    },
    dpcm_cols = function(x, eta, disc, ...) {
      cuts <- list(...)
      pcm_core(x, eta, rep(list(disc), length(cuts)), cuts)
    },
    dcatlogit_cols = function(x, ...) logit_pick(x, list(...)),
    dgamma = function(x, shape, scale) {
      if (!is.numeric(shape)) anvl_stop("dgamma() shape must be constant for backend = \"anvl\"")
      x <- rw(x)
      scale <- rw(scale)
      (shape - 1) * log(x) - x / scale - shape * log(scale) - lgamma(shape)
    },
    dbeta = function(x, shape1, shape2) {
      if (!is.numeric(shape1) || !is.numeric(shape2)) {
        anvl_stop("dbeta() shape parameters must be constant for backend = \"anvl\"")
      }
      x <- rw(x)
      (shape1 - 1) * log(x) + (shape2 - 1) * log1p(-x) - lbeta(shape1, shape2)
    },
    dlnorm = function(x, meanlog, sdlog) {
      x <- rw(x)
      meanlog <- rw(meanlog)
      sdlog <- rw(sdlog)
      lx <- log(x)
      -0.5 * ((lx - meanlog) / sdlog)^2 - lx - log(sdlog) - 0.5 * log(2 * pi)
    },
    dexp = function(x, rate) {
      x <- rw(x)
      rate <- rw(rate)
      log(rate) - rate * x
    },
    dpc_sd = function(x, u, alpha) {
      x <- rw(x)
      lam <- -log(rw(alpha)) / rw(u)
      log(lam) - lam * x
    }
  )
  for (nm in names(dist)) assign(paste0(".d_", nm), dist[[nm]], envir = env)
  assign("ilogit", function(x) 1 / (1 + exp(-x)), envir = env)
  assign("expit", function(x) 1 / (1 + exp(-x)), envir = env)
  assign("pow", function(a, b) a^b, envir = env)
  assign(".psi_get", function(id) st$G[[id]], envir = env)
  assign(".node_get", function(id) st$nodes[[id]], envir = env)
  assign(".phi_get", function(id) {
    s <- prep$sites$phi[[id]]
    anvl::nv_subset(anvl::nv_reshape(st$ph[[s$var]], prep$fixed_len[[s$var]]), anvl_i32(s$pos))
  }, envir = env)
  env
}

# ---- louis 的核心：三個 jit 函數（每個 n_t 各編譯一次） ----
# cs（中心）：nodes 每個節點取值位置的 [n_t, n] 節點值，base_tn [n_t, n_unit] 是 log 權重減標準節點的 log 密度，
# log_det_u [n_unit]
# unit 行裡不屬於任何單位的列（例如 θ 當資料給的人）放在第 n_unit + 1 個「單位」：它的權重在第 1 個節點是 1、
# 其他是 0，所以只加一次、不進 log-sum-exp，B 拿到它的逐列 Hessian，C 的項是 0（減掉平均後為 0）
anvl_core <- function(prep, n_t) {
  f64 <- anvl_f64
  jit <- anvl::jit
  i32 <- anvl_i32
  st <- new.env()
  env <- anvl_make_env(prep, st)
  lines <- prep$lines
  sites <- prep$sites
  n_unit <- prep$n_unit
  k <- prep$k
  unit_lines <- which(!vapply(lines, \(l) l$glob, logical(1)))
  glob_lines <- which(vapply(lines, \(l) l$glob, logical(1)))
  n_ent <- length(sites$psi)
  n_pass <- max(prep$slot)
  n_u1 <- n_unit + 1L
  e1 <- c(1, numeric(n_t - 1))
  tn_idx <- lapply(lines, \(l) if (l$glob) NULL else as.vector(outer(seq_len(n_t), l$unit, \(t, u) t + (u - 1L) * n_t)))
  # B 與 D 的散布位置只和資料有關，先算好
  b_idx <- list()
  for (li in seq_along(lines)) {
    ent <- which(prep$ent_line == li)
    for (c1 in seq_along(ent)) {
      for (c2 in seq_along(ent)) {
        b_idx[[length(b_idx) + 1L]] <- (sites$psi[[ent[c1]]]$pos - 1L) * k + sites$psi[[ent[c2]]]$pos
      }
    }
  }
  b_idx <- unlist(b_idx)
  d_ent <- which(!vapply(sites$psi, \(s) lines[[s$line]]$glob, logical(1)))
  d_idx <- unlist(lapply(d_ent, \(e) {
    unit <- lines[[sites$psi[[e]]$line]]$unit
    pos <- sites$psi[[e]]$pos
    as.vector(outer(seq_len(n_t), seq_along(unit), \(t, r) unit[r] + (t - 1L) * n_u1 + (pos[r] - 1L) * n_u1 * n_t))
  }))

  eval_lines <- function(G, ph, cs) {
    ph_val <- lapply(stats::setNames(prep$fixed, prep$fixed), \(nm) {
      th <- ph[[nm]]
      switch(prep$fixed_tr[[nm]],
        identity = th,
        log = exp(th),
        logit = 1 / (1 + exp(-th))
      )
    })
    st$G <- G
    st$ph <- ph_val
    st$nodes <- cs$nodes
    st$n_t <- n_t
    for (nm in prep$fixed) assign(nm, ph_val[[nm]], envir = env)
    lapply(seq_along(lines), \(li) {
      st$mode <- if (lines[[li]]$glob) "glob" else "unit"
      st$rw(eval(lines[[li]]$dens, env))
    })
  }
  gather_all <- function(psi) {
    lapply(seq_len(n_ent), \(e) {
      s <- sites$psi[[e]]
      v <- anvl::nv_subset(psi, i32(s$pos))
      if (lines[[s$line]]$glob) v else anvl::nv_broadcast_to(anvl::nv_reshape(v, c(1L, length(s$pos))), c(n_t, length(s$pos)))
    })
  }
  # 列 → 單位：gather／scatter-add（稠密 0/1 矩陣乘法慢 2.2 倍，E72）
  # 回傳 a [n_t, n_unit] 與不屬於單位的列在第 1 個節點的和
  in_units <- i32(seq_len(n_t * n_unit))
  ll_tn <- function(dens) {
    if (length(unit_lines) == 0) return(list(a = anvl::nv_fill(0, c(n_t, n_unit)), out = anvl_s64(0)))
    vals <- do.call(anvl::nv_concatenate, lapply(unit_lines, \(li) anvl::nv_reshape(dens[[li]], n_t * lines[[li]]$n)))
    acc <- anvl::nv_subset_assign(anvl::nv_fill(0, n_t * n_u1), i32(unlist(tn_idx[unit_lines])), value = vals,
      update_fn = "add")
    list(a = anvl::nv_reshape(anvl::nv_subset(acc, in_units), c(n_t, n_unit)),
      out = anvl::nv_sum(anvl::nv_subset(acc, i32(n_t * n_unit + 1L))))
  }
  glob_sum <- function(dens, out) {
    if (length(glob_lines) == 0) return(out)
    out + Reduce(`+`, lapply(glob_lines, \(li) anvl::nv_sum(dens[[li]])))
  }
  total <- function(G, ph, cs) Reduce(`+`, lapply(eval_lines(G, ph, cs), anvl::nv_sum))
  bt <- function(x) anvl::nv_broadcast_to(x, c(n_t, n_unit))
  lse_t <- function(a_tn) {
    m <- anvl::nv_max(a_tn, axes = 1L, drop = FALSE)
    anvl::nv_reshape(m, n_unit) + log(anvl::nv_sum(exp(a_tn - bt(m)), axes = 1L))
  }
  pi_tn_of <- function(a_tn) {
    m <- anvl::nv_max(a_tn, axes = 1L, drop = FALSE)
    w_tn <- exp(a_tn - bt(m))
    w_tn / bt(anvl::nv_sum(w_tn, axes = 1L, drop = FALSE))
  }
  jac_ph <- function(ph) {
    if (!prep$bayes) return(anvl_s64(0))
    terms <- lapply(prep$fixed, \(nm) {
      th <- ph[[nm]]
      switch(prep$fixed_tr[[nm]],
        identity = NULL,
        log = anvl::nv_sum(th),
        logit = anvl::nv_sum(-log1p(exp(-th)) - log1p(exp(th)))
      )
    })
    terms <- Filter(Negate(is.null), terms)
    if (length(terms) == 0L) anvl_s64(0) else Reduce(`+`, terms)
  }
  obj_j <- function(psi, ph, cs) {
    dens <- eval_lines(gather_all(psi), ph, cs)
    ll <- ll_tn(dens)
    -anvl::nv_sum(cs$log_det_u + lse_t(ll$a + cs$base_tn)) - glob_sum(dens, ll$out) - jac_ph(ph)
  }
  g_psi <- function(psi, ph, cs) anvl::gradient(obj_j, wrt = "psi")(psi, ph, cs)$psi
  # Louis Hessian：−B − C。B 是 π 加權的逐列 Hessian（前向微分逐列梯度，每個區塊內座標一次），
  # C 是 √π 加權、減掉單位內平均的逐列梯度的交叉乘積
  h_louis <- function(psi, ph, cs) {
    G <- gather_all(psi)
    dens <- eval_lines(G, ph, cs)
    pi_tn <- pi_tn_of(ll_tn(dens)$a + cs$base_tn)
    pi_flat <- anvl::nv_concatenate(anvl::nv_reshape(pi_tn, n_t * n_unit), f64(e1))
    grad_g <- function(G) anvl::gradient(total, wrt = "G")(G, ph, cs)$G
    d_rows <- grad_g(G)
    pf <- anvl::pushforward(grad_g)(G)
    s_cols <- lapply(seq_len(n_pass), \(cc) {
      pf(lapply(seq_len(n_ent), \(e) anvl::nv_fill(if (prep$slot[e] == cc) 1 else 0, dim(G[[e]]))))
    })
    b_vals <- list()
    for (li in seq_along(lines)) {
      ent <- which(prep$ent_line == li)
      if (length(ent) == 0) next
      pi_rows <- if (!lines[[li]]$glob) anvl::nv_reshape(anvl::nv_subset(pi_flat, i32(tn_idx[[li]])), c(n_t, lines[[li]]$n))
      for (c1 in seq_along(ent)) {
        for (c2 in seq_along(ent)) {
          s <- s_cols[[c2]][[ent[c1]]]
          b_vals[[length(b_vals) + 1L]] <- if (lines[[li]]$glob) s else anvl::nv_sum(pi_rows * s, axes = 1L)
        }
      }
    }
    b_mat <- anvl::nv_reshape(anvl::nv_subset_assign(anvl::nv_fill(0, k * k), i32(b_idx),
      value = do.call(anvl::nv_concatenate, b_vals), update_fn = "add"), c(k, k))
    d_vals <- lapply(d_ent, \(e) anvl::nv_reshape(d_rows[[e]], n_t * lines[[sites$psi[[e]]$line]]$n))
    d_full <- anvl::nv_reshape(anvl::nv_subset_assign(anvl::nv_fill(0, n_u1 * n_t * k), i32(d_idx),
      value = do.call(anvl::nv_concatenate, d_vals), update_fn = "add"), c(n_u1, n_t, k))
    pi_pt <- anvl::nv_transpose(anvl::nv_reshape(pi_flat, c(n_t, n_u1)))
    pi3 <- anvl::nv_broadcast_to(anvl::nv_reshape(pi_pt, c(n_u1, n_t, 1L)), c(n_u1, n_t, k))
    g_bar <- anvl::nv_sum(pi3 * d_full, axes = 2L, drop = FALSE)
    d_mat <- anvl::nv_reshape(d_full - anvl::nv_broadcast_to(g_bar, c(n_u1, n_t, k)), c(n_u1 * n_t, k))
    w_vec <- anvl::nv_broadcast_to(anvl::nv_reshape(pi_pt, c(n_u1 * n_t, 1L)), c(n_u1 * n_t, k))
    hh <- -b_mat - anvl::nv_crossprod(d_mat * w_vec, d_mat)
    (hh + anvl::nv_transpose(hh)) / 2
  }
  log_det_chol <- function(hh) 2 * anvl::nv_sum(log(anvl::nv_extract_diag(anvl::nv_chol(hh, lower = TRUE))))
  obj_l <- function(psi, ph, cs) obj_j(psi, ph, cs) + 0.5 * log_det_chol(h_louis(psi, ph, cs))
  # 外層梯度（adjoint，Margossian et al. 2020）：dF/dφ = ∂L/∂φ − (∇_φ g_ψ)ᵀ v，v = H⁻¹ ∂L/∂ψ，L = J + ½ log det H
  fn_gr <- jit(function(psi, ph, cs) {
    hh <- h_louis(psi, ph, cs)
    gl <- anvl::gradient(obj_l, wrt = c("psi", "ph"))(psi, ph, cs)
    v <- anvl::nv_reshape(anvl::nv_solve(hh, anvl::nv_reshape(gl$psi, c(k, 1L))), k)
    cross_fun <- function(ph, psi, v, cs) anvl::nv_sum(g_psi(psi, ph, cs) * v)
    cr <- anvl::gradient(cross_fun, wrt = "ph")(ph, psi, v, cs)$ph
    flat <- function(g) do.call(anvl::nv_concatenate, lapply(prep$fixed, \(nm) anvl::nv_reshape(g[[nm]], prep$fixed_len[[nm]])))
    list(gr = flat(gl$ph) - flat(cr))
  })
  jg <- jit(function(psi, ph, cs) {
    vg <- anvl::value_and_gradient(obj_j, wrt = "psi")(psi, ph, cs)
    dens <- eval_lines(gather_all(psi), ph, cs)
    list(j = vg$value, g = vg$grad$psi, pi = pi_tn_of(ll_tn(dens)$a + cs$base_tn))
  })
  h <- jit(function(psi, ph, cs) list(h = h_louis(psi, ph, cs)))
  list(jg = jg, h = h, fn_gr = fn_gr)
}

# 同一個模式、同一個 n_t 的核心只編譯一次：快取放在 model$anvl_cache（環境，模式的複本共用），
# 以 session 的記號確認不是從存檔讀回來的（編譯好的程式不能跨 session）
anvl_session <- new.env(parent = emptyenv())
anvl_session_token <- function() {
  if (is.null(anvl_session$token)) anvl_session$token <- paste(Sys.getpid(), format(Sys.time(), "%H%M%OS6"), stats::runif(1))
  anvl_session$token
}

anvl_cache_env <- function(model) {
  ce <- model$anvl_cache
  if (!is.environment(ce)) ce <- new.env(parent = emptyenv())
  if (!identical(ce$token, anvl_session_token())) {
    rm(list = ls(ce, all.names = TRUE), envir = ce)
    ce$token <- anvl_session_token()
    ce$log <- list()
  }
  ce
}

# louis_obj() 的 anvl 版核心。回傳 eval_x、hess_xl、gr 用的函數；centre() 每次呼叫時讀目前的中心
anvl_louis <- function(model, plan, n_t, centre, x_slices, psi_x, n_x) {
  anvl_require()
  ce <- anvl_cache_env(model)
  if (is.null(ce$prep)) ce$prep <- anvl_prepare(model, plan)
  prep <- ce$prep
  if (prep$k != length(psi_x)) anvl_stop("the Laplace layer does not match the translated program")
  key <- paste0("nt", n_t)
  if (is.null(ce[[key]])) ce[[key]] <- anvl_dt(anvl_core(prep, n_t))
  core <- ce[[key]]
  n_unit <- prep$n_unit
  # 第一次呼叫（編譯）的時間記在 ce$log
  run <- function(nm, ...) {
    first <- is.null(ce$log[[paste(key, nm)]])
    t0 <- proc.time()[["elapsed"]]
    r <- anvl_dt(core[[nm]](...))
    if (first) {
      invisible(lapply(r, anvl::as_array))
      ce$log[[paste(key, nm)]] <- proc.time()[["elapsed"]] - t0
    }
    r
  }
  cc <- new.env(parent = emptyenv())
  cs_of <- function() {
    cen <- centre()
    if (!identical(cc$u_ref, cen$u_mat) || !identical(cc$lc_ref, cen$lc0) || !identical(cc$ld_ref, cen$log_det_u)) {
      cc$u_ref <- cen$u_mat
      cc$lc_ref <- cen$lc0
      cc$ld_ref <- cen$log_det_u
      cc$cs <- anvl_dt(list(
        nodes = lapply(prep$sites$node, \(s) {
          v <- matrix(rep(s$const, each = n_t), n_t)
          ok <- !is.na(s$rows)
          v[, ok] <- t(cen$u_mat[s$rows[ok], , drop = FALSE])
          anvl_f64(v)
        }),
        base_tn = anvl_f64(t(cen$lc0)),
        log_det_u = anvl_f64(rep(cen$log_det_u / n_unit, n_unit))
      ))
    }
    cc$cs
  }
  ph_of <- function(x) {
    lapply(x_slices, \(i) if (length(i) == 1) anvl_s64(x[i]) else anvl_f64(x[i]))
  }
  eval_x <- function(x, need_s = TRUE) {
    r <- run("jg", anvl_f64(x[psi_x]), ph_of(x), cs_of())
    g <- numeric(n_x)
    g[psi_x] <- anvl::as_array(r$g)
    list(x = x, j = as.numeric(anvl::as_array(r$j)), g = g, pi_m = t(anvl::as_array(r$pi)), s_tp = NULL)
  }
  hess_psi <- function(x) anvl::as_array(run("h", anvl_f64(x[psi_x]), ph_of(x), cs_of())$h)
  # 外層梯度：x 的外層元素（x_slices 的順序）上的值
  grad_x <- function(x) {
    gv <- anvl::as_array(run("fn_gr", anvl_f64(x[psi_x]), ph_of(x), cs_of())$gr)
    g_x <- numeric(n_x)
    g_x[unlist(x_slices, use.names = FALSE)] <- gv
    g_x
  }
  list(eval_x = eval_x, hess_psi = hess_psi, grad_x = grad_x, cache = ce)
}
