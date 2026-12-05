# 模組化估計（cut）：內嵌語法 b ~ normal(...) |> cut() 標記的參數 ψ 只由測量模組決定。
# 設計見讀書筆記 doc3（doc3_modular_design.md）§4。第一期只做兩步 ML（doc3 的 A、B）：
#   第一步：從同一份模式碼切出測量模組（§4.2 的規則），估 ψ̂ 與它的共變異 Σ₁₁；
#   第二步：ψ 移進 data，估其餘參數 β；
#   SE：兩步修正 V₂ + V₂ H₂₁ Σ₁₁ H₁₂ V₂（cut(se = "corrected")，預設），或不修正（"naive"）。
# 為什麼內部一定是兩步：兩步估計解 ∂ℓ₁/∂ψ = 0 與 ∂ℓ/∂β = 0。若有單一目標函數同時給出這兩條，
# 交叉二階導數要對稱，即 ∂²ℓ/∂β∂ψ = 0（兩模組不耦合，cut 與完整模式本來就相同）。
# 修正 SE 的式子：第二步的估計方程 g(β, ψ) = 0 對 ψ 微分得 dβ̂/dψ = −V₂ H₂₁（V₂ = H₂₂⁻¹），
# 再用 delta method；兩步估計的通式見 Murphy & Topel (1985)，SAM 的同一個式子見
# Rosseel & Loh (2024, Psychological Methods)。這裡略去兩步分數的共變異（同一份資料時的交叉項，doc3 §3.2 的 C），
# 和 lavaan::sam(se = "twostep") 相同。

# 模式裡有沒有 |> cut()
dsl_has_cut <- function(model) {
  body <- model$expr
  if (!is.call(body) || !identical(body[[1]], as.name("{"))) return(FALSE)
  any(vapply(as.list(body)[-1], \(s) !is.null(cut_split(s)$cut), logical(1)))
}

# 一個敘述 → list(stmt = 拿掉 cut() 的敘述, cut = cut() 的引數（沒有 cut 是 NULL）)
cut_split <- function(s) {
  if (!is.call(s) || !identical(s[[1]], as.name("~"))) return(list(stmt = s, cut = NULL))
  rhs <- s[[3]]
  if (!is.call(rhs) || !identical(rhs[[1]], as.name("cut"))) {
    # cut() 只能在最後：b ~ normal() |> cut() |> fix() 不支援
    if (cut_inside(rhs)) {
      stop(sprintf("jaba_model: write cut() last: `%s ~ dist(...) |> cut()`", deparse1(s[[2]])), call. = FALSE)
    }
    return(list(stmt = s, cut = NULL))
  }
  args <- as.list(rhs)[-(1:2)]
  nm <- names(args) %||% rep("", length(args))
  if (length(rhs) < 2 || any(nm == "") || !all(nm %in% "se")) {
    stop(sprintf("jaba_model: write `%s ~ dist(...) |> cut()`; cut() takes se =", deparse1(s[[2]])), call. = FALSE)
  }
  s[[3]] <- rhs[[2]]
  list(stmt = s, cut = args)
}

cut_inside <- function(e) {
  if (!is.call(e)) return(FALSE)
  if (identical(e[[1]], as.name("cut"))) return(TRUE)
  any(vapply(as.list(e)[-1], cut_inside, logical(1)))
}

# 敘述右邊的分配呼叫（拿掉 quadrature()、laplace()、fix() 等管線）與包在外面的管線
cut_peel <- function(rhs) {
  wraps <- list()
  while (is.call(rhs) && is.name(rhs[[1]]) && !as.character(rhs[[1]]) %in% names(dsl_dists)) {
    wraps <- c(list(rhs), wraps)
    rhs <- rhs[[2]]
  }
  list(dist = rhs, wraps = wraps)
}

cut_wrap <- function(dist, wraps) {
  for (w in rev(wraps)) {
    w[[2]] <- dist
    dist <- w
  }
  dist
}

# 一個名稱有沒有出現在式子裡
uses_any <- function(e, names) any(all.vars(e) %in% names)

# 式子裡 op（"*" 或 "+"/"-"）的兩邊：一邊含 a 的名稱、另一邊含 b 的名稱時，回傳 b 那一邊的名稱
paired_names <- function(e, ops, a, b) {
  if (!is.call(e)) return(character())
  out <- character()
  if (is.name(e[[1]]) && as.character(e[[1]]) %in% ops && length(e) == 3) {
    l <- all.vars(e[[2]])
    r <- all.vars(e[[3]])
    if (any(l %in% a)) out <- c(out, intersect(r, b))
    if (any(r %in% a)) out <- c(out, intersect(l, b))
  }
  unique(c(out, unlist(lapply(as.list(e)[-1], paired_names, ops = ops, a = a, b = b))))
}

# 從一份模式碼切出兩步需要的三個模式（doc3 §4.2）
cut_modules <- function(model, data) {
  raw <- as.list(model$expr)[-1]
  sp <- lapply(raw, cut_split)
  stmts <- lapply(sp, `[[`, "stmt")
  is_cut <- vapply(sp, \(x) !is.null(x$cut), logical(1))
  name_of <- vapply(stmts, \(s) {
    if (!is.call(s) || length(s) < 3 || !is.name(s[[2]])) {
      stop("jaba_model: each statement is `x ~ dist(...)` or `x <- expression`: ", deparse1(s), call. = FALSE)
    }
    as.character(s[[2]])
  }, character(1))
  names(stmts) <- name_of
  psi <- name_of[is_cut]
  se_args <- unique(lapply(sp[is_cut], \(x) x$cut$se))
  if (length(se_args) > 1) stop("jaba_model: cut(se =) must be the same for every variable", call. = FALSE)
  se <- se_args[[1]] %||% "corrected"
  if (!is.character(se) || length(se) != 1 || !se %in% c("corrected", "naive")) {
    stop("jaba_model: cut(se =) is \"corrected\" (two-step corrected SE, the default) or \"naive\"", call. = FALSE)
  }
  is_stoch <- vapply(stmts, \(s) identical(s[[1]], as.name("~")), logical(1))
  is_obs <- is_stoch & name_of %in% names(data)
  bad <- psi[psi %in% names(data)]
  if (length(bad) > 0) stop(sprintf("jaba_model: `%s` is in `data`, so cut() does not apply", bad[1]), call. = FALSE)
  rhs_of <- lapply(stmts, \(s) s[[3]])
  peeled <- lapply(rhs_of, cut_peel)
  wrap_names <- lapply(peeled, \(p) vapply(p$wraps, \(w) as.character(w[[1]]), character(1)))
  integ <- c("quadrature", "grid", "laplace", "enumerate", "vi", "integrate")
  is_latent_marked <- vapply(wrap_names, \(w) any(w %in% integ), logical(1))
  if (any(is_latent_marked[psi])) {
    stop(sprintf("jaba_model: `%s` is integrated out, so it cannot be cut; cut() is for parameters such as item parameters",
      psi[is_latent_marked[psi]][1]), call. = FALSE)
  }
  unknown <- name_of[is_stoch & !is_obs]
  # 觀測式（經過決定性式子）有沒有用到 ψ
  tainted <- psi
  repeat {
    hit <- name_of[!is_stoch & vapply(rhs_of, uses_any, logical(1), names = tainted)]
    new <- setdiff(hit, tainted)
    if (length(new) == 0) break
    tainted <- c(tainted, new)
  }
  # ψ 只能出現在觀測式（直接或經過決定性式子）裡，不能在潛在變項或其他參數的分配裡（doc3 §4.2 第 6 條）
  in_prior <- name_of[is_stoch & !is_obs & vapply(rhs_of, uses_any, logical(1), names = tainted)]
  if (length(in_prior) > 0) {
    stop(sprintf(paste0("jaba_model: the cut() parameters are used in the distribution of `%s`; jaba can only cut ",
      "parameters that enter the observed data. Fit the two modules yourself: estimate the measurement model, then ",
      "give the estimates in `data`"), in_prior[1]), call. = FALSE)
  }
  obs1 <- name_of[is_obs & vapply(rhs_of, uses_any, logical(1), names = tainted)]
  if (length(obs1) == 0) stop("jaba_model: no observed variable depends on the cut() parameters", call. = FALSE)
  # 有結構部分的未知數：分配裡用到其他未知數或決定性變數（例如 theta ~ normal(u[school], sw)）。
  # 模組 1 用到它時換成飽和版本 normal(0, sd)，它的上游（u、sw、z 的係數）不進模組 1
  structural <- vapply(unknown, \(v) !v %in% psi && uses_any(peeled[[v]]$dist, setdiff(name_of, v)), logical(1))
  cand <- unknown[structural]
  # 模組 1：從 obs1 往上追（經決定性式子與參數），遇到有結構的潛在變項就停
  keep <- obs1
  repeat {
    open <- setdiff(keep, cand)
    used <- unique(unlist(lapply(rhs_of[open], all.vars)))
    new <- setdiff(intersect(used, name_of), keep)
    if (length(new) == 0) break
    keep <- c(keep, new)
  }
  latent <- keep[keep %in% cand]
  bad_family <- latent[vapply(latent, \(v) !identical(peeled[[v]]$dist[[1]], as.name("normal")), logical(1))]
  if (length(bad_family) > 0) {
    stop(sprintf(paste0("jaba_model: cut() needs the latent variable `%s` to be normal() for now (its structural part ",
      "is replaced by normal(0, sd) in the measurement module). Fit the two modules yourself and give the estimates ",
      "in `data`"), bad_family[1]), call. = FALSE)
  }
  taken <- unique(c(all.names(model$expr), names(data)))
  fresh <- function(base) {
    nm <- base
    while (nm %in% taken) nm <- paste0(nm, "_")
    taken <<- c(taken, nm)
    nm
  }
  # 有沒有元素被 fix() 固定（標記變數法定了尺度或位置）
  has_fix <- function(v) "fix" %in% wrap_names[[v]]
  obs_exprs <- c(lapply(obs1, \(v) peeled[[v]]$dist), lapply(keep[!is_stoch[keep]], \(v) rhs_of[[v]]))
  params1 <- setdiff(keep[keep %in% unknown], latent)
  m1 <- list()
  st2 <- list()
  info <- list()
  for (v in latent) {
    # 乘在 θ 上、所有元素都自由的參數（鑑別度、負荷量）：尺度由它們決定，模組 1 的 SD 固定為 1（doc3 §4.2 第 4 條）
    mult <- unique(unlist(lapply(obs_exprs, paired_names, ops = "*", a = v, b = params1)))
    mult_free <- mult[!vapply(mult, has_fix, logical(1))]
    fix_scale <- length(mult_free) > 0
    # 和 θ 相加減、在 ψ 裡、所有元素都自由的參數（難度、截距）：第二步要補位置參數（第 5 條）
    add <- unique(unlist(lapply(obs_exprs, paired_names, ops = c("+", "-"), a = v, b = psi)))
    add_free <- add[!vapply(add, has_fix, logical(1))]
    need_loc <- length(add_free) > 0
    need_scale <- fix_scale && all(mult_free %in% psi)
    d <- peeled[[v]]$dist
    a <- as.list(d)[-1]
    an <- names(a) %||% rep("", length(a))
    pos <- which(an == "")
    if (is.null(a$mu) && length(pos) >= 1) names(a)[pos[1]] <- "mu"
    an <- names(a)
    pos <- which(an == "")
    if (is.null(a$sigma) && length(pos) >= 1) names(a)[pos[1]] <- "sigma"
    if (is.null(a$mu) || is.null(a$sigma)) stop(sprintf("jaba_model: write `%s ~ normal(mu, sigma, ...)`", v), call. = FALSE)
    d1 <- as.call(c(list(as.name("normal")), a))
    d1$mu <- 0
    new_stmts <- list()
    if (fix_scale) {
      d1$sigma <- 1
    } else {
      sd_name <- fresh(paste0("cut_sd_", v))
      d1$sigma <- as.name(sd_name)
      new_stmts[[sd_name]] <- call("~", as.name(sd_name), quote(half_normal(1)))
    }
    m1 <- c(m1, new_stmts)
    m1[[v]] <- call("~", as.name(v), cut_wrap(d1, peeled[[v]]$wraps))
    # 第二步：位置與尺度
    d2 <- as.call(c(list(as.name("normal")), a))
    added <- character()
    if (need_loc) {
      loc <- fresh(paste0("cut_loc_", v))
      d2$mu <- call("+", as.name(loc), d2$mu)
      st2[[loc]] <- call("~", as.name(loc), quote(normal(0, 5)))
      added <- c(added, loc)
    }
    if (need_scale && !uses_any(a$sigma, c(unknown, name_of[!is_stoch]))) {
      sc <- fresh(paste0("cut_scale_", v))
      d2$sigma <- call("*", as.name(sc), d2$sigma)
      st2[[sc]] <- call("~", as.name(sc), quote(half_normal(1)))
      added <- c(added, sc)
    }
    info[[v]] <- list(fix_scale = fix_scale, added = added)
    stmts[[v]] <- call("~", as.name(v), cut_wrap(d2, peeled[[v]]$wraps))
  }
  for (v in setdiff(keep, latent)) m1[[v]] <- stmts[[v]]
  body1 <- as.call(c(list(as.name("{")), unname(m1)))
  # 第二步：ψ 的敘述拿掉（ψ 在 data 裡），其餘照原模式（潛在變項加位置、尺度）
  body2 <- as.call(c(list(as.name("{")), unname(c(st2, stmts[!name_of %in% psi]))))
  # 交叉 Hessian 用的聯合模式：第二步的模式加回 ψ 的敘述
  body_joint <- as.call(c(list(as.name("{")), unname(c(st2, stmts))))
  mk <- function(b) structure(list(expr = b, env = model$env), class = "jaba_dsl")
  list(m1 = mk(body1), m2 = mk(body2), joint = mk(body_joint), psi = psi, se = se, latent = info,
    added = unlist(lapply(info, `[[`, "added")))
}

# jaba(model_with_cut, data, method = "ml")
jaba_cut <- function(model, data, constants, inits, method, est_args, silent) {
  if (!identical(method, "ml")) {
    stop("jaba: a model with cut() is fitted with method = \"ml\" for now (cut with method = \"bayes\" is planned)",
      call. = FALSE)
  }
  all_data <- c(constants, data)
  mods <- cut_modules(model, all_data)
  psi <- mods$psi
  # 起始值：使用者給的照用（每一步只取用得到的名稱）；jaba 加的 SD 與尺度從 1、位置從 0 開始
  # （half_normal 先驗的眾數 0 在 SD 的界限上）
  start_of <- function(m) {
    nm <- all.vars(m$expr)
    st <- inits[intersect(names(inits), nm)]
    for (v in grep("^cut_(sd|scale)_", nm, value = TRUE)) st[[v]] <- st[[v]] %||% 1
    for (v in grep("^cut_loc_", nm, value = TRUE)) st[[v]] <- st[[v]] %||% 0
    st
  }
  fit_step <- function(m, d) {
    do.call(jaba, c(list(m, data = d, constants = constants, inits = start_of(m), silent = silent, method = "ml"),
      est_args))
  }
  fit1 <- fit_step(mods$m1, data)
  vals1 <- jaba_values(fit1)
  data2 <- c(data, vals1[psi])
  fit2 <- fit_step(mods$m2, data2)
  cov_naive <- vcov(fit2)
  cov_out <- cov_naive
  cross <- NULL
  if (mods$se == "corrected") {
    cr <- cut_corrected_cov(mods, fit1, fit2, data, constants, start_of(mods$joint), silent)
    cov_out <- cr$cov
    cross <- cr$cross
  }
  # 修正後的共變異放進 fit$cov：summary()、vcov() 照常讀（同加權配適的三明治共變異）
  if (mods$se == "corrected") fit2$cov <- unname(cov_out)
  fit2$modular <- list(method = "two_step", se = mods$se, psi = psi, psi_hat = vals1[psi], stage1 = fit1,
    cov_naive = cov_naive, cross_hessian = cross, added = mods$added, module1 = mods$m1, module2 = mods$m2)
  class(fit2) <- c("jaba_cut", class(fit2))
  fit2
}

#' @export
print.jaba_cut <- function(x, ...) {
  md <- x$modular
  se_txt <- if (md$se == "corrected") "two-step corrected SEs" else "naive SEs (stage-1 uncertainty ignored)"
  cat(sprintf("jaba cut() fit: %s estimated from the measurement module only, then fixed; %s\n",
    paste(md$psi, collapse = ", "), se_txt))
  if (length(md$added) > 0) {
    cat(sprintf("  added by jaba for the scale set in stage 1: %s\n", paste(md$added, collapse = ", ")))
  }
  cat("  stage 2 (below): -logLik of the full model with the cut parameters fixed\n")
  NextMethod()
}

# 兩步修正共變異：V₂ + V₂ H₂₁ Σ₁₁ H₁₂ V₂，都在估計尺度（log_par 等）上
cut_corrected_cov <- function(mods, fit1, fit2, data, constants, inits, silent) {
  psi <- mods$psi
  joint <- suppressMessages(jaba(mods$joint, data = data, constants = constants, inits = inits, silent = silent))
  jn <- names(joint$obj$par)
  n1 <- names(fit1$par)
  n2 <- names(fit2$par)
  par <- numeric(length(jn))
  names(par) <- jn
  for (v in unique(jn)) {
    src <- if (v %in% psi) fit1$par[n1 == v] else fit2$par[n2 == v]
    if (length(src) != sum(jn == v)) {
      stop(sprintf("jaba: cut(): `%s` has %d free elements in the joint model but %d in the module fit", v,
        sum(jn == v), length(src)), call. = FALSE)
    }
    par[jn == v] <- src
  }
  # 估計尺度要一致（例如 ψ 裡的 SD 在兩個模式都用 log）
  for (v in psi) {
    if ((v %in% joint$layers$log_par) != (v %in% fit1$model$layers$log_par)) {
      stop(sprintf("jaba: cut(): `%s` is on different estimation scales in the two modules", v), call. = FALSE)
    }
  }
  obj <- if (!is.null(joint$sr_adaptive)) adaptive_obj(joint, par, joint$sr_adaptive) else joint$obj
  h <- outer_hessian(obj, par)
  i_psi <- which(jn %in% psi)
  i_beta <- which(!jn %in% psi)
  # 聯合模式的 β 順序要和第二步一致
  if (!identical(jn[i_beta], n2)) stop("jaba: cut(): the joint model's parameters do not line up with stage 2", call. = FALSE)
  h21 <- h[i_beta, i_psi, drop = FALSE]
  v2 <- vcov(fit2)
  s11 <- vcov(fit1)[n1 %in% psi, n1 %in% psi, drop = FALSE]
  a <- v2 %*% h21
  extra <- a %*% s11 %*% t(a)
  cov <- v2 + extra
  dimnames(cov) <- dimnames(v2)
  list(cov = cov, cross = h21)
}
