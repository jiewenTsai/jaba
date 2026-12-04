# 4.17、4.18 共用：量表總分 xscale = x1 + ... + x7 當預測變項，題目（4 類順序）有遺漏。
#
# 為什麼要自己產生 BUGS 碼：遺漏的題目是離散的，一個人可能同時缺好幾題（最多 4 題，加上二元的 d1），
# 而 jaba 的 marginalize 每個單位只接受一個離散潛在變數。所以把每個人的遺漏值的所有可能組合
# 列成「長格式」的列（300 人共約 1000 列），在 BUGS 裡算每一列的對數概似 ll[r]，
# 再用 zeros trick 把每個人的邊際概似 log sum_r exp(ll[r]) 加進目標函數：
#   zero[i] ~ dpois(C - log(L[i]))，dpois(0 | lam) 的對數是 -lam。
# 這就是對遺漏題目的精確加總（和 marginalize 做的事一樣，只是手寫）。
#
# 預測變項模式照 Blimp 的順序分解：x1 | x2..x7, 二元變項；x2 | x3..x7, ...；x7 | 二元變項；
# 二元變項依序 d1 | d2、d2。每個都是 probit（順序 probit，第一個門檻固定在 0）。
#
# 輔助變項 y1:y5 ~ yscale（6 類順序 probit）：yscale 遺漏的人，yscale 是連續潛在變數。
# 寫成 ys = ybar + sy * u，u ~ N(0, 1) 交給 jaba 的求積（latent = "u"），
# zeros trick 裡再加上 log(sy) - log(phi(u)) 把 u 的先驗換成 yscale 的條件密度（變數變換）。

# 產生 BUGS 碼與資料。chain：依序的變數名稱（第一個以其後所有變數為預測變項）；
# ncat：每個變數的類別數（二元變項寫 2，值 0/1 會轉成 1/2）；focal：焦點模式的平均數（R 字串，
# 可用 xs = 總分、以及 chain 裡的變數名稱）；aux：輔助題目名稱（NULL 表示沒有）
build_scale_model <- function(df, chain, ncat, items, focal, focal_pars, y = "yscale", aux = NULL,
                              aux_ncat = 6, C = 100) {
  J <- length(chain)
  vals <- as.matrix(df[, chain])
  bin <- ncat == 2
  vals[, bin] <- vals[, bin] + 1
  oy <- !is.na(df[[y]])
  persons <- seq_len(nrow(df))
  # 每個人的補值組合
  expand_person <- function(i) {
    v <- vals[i, ]
    opts <- lapply(seq_len(J), \(j) if (is.na(v[j])) seq_len(ncat[j]) else v[j])
    g <- as.matrix(expand.grid(opts))
    cbind(pid = i, g)
  }
  rows <- do.call(rbind, lapply(persons, expand_person))
  colnames(rows) <- c("pid", chain)
  # 變數在 BUGS 裡的值（二元變項轉回 0/1）
  val_expr <- function(j, rr) {
    if (bin[j]) sprintf("(V%s[%s, %d] - 1)", rr, "r", j) else sprintf("V%s[%s, %d]", rr, "r", j)
  }
  # 列的對數概似（不含焦點模式）
  chain_terms <- function(rr) {
    out <- character()
    for (j in seq_len(J)) {
      v <- chain[j]
      eta <- paste0("a_", v)
      if (j < J) {
        for (k in (j + 1):J) eta <- paste0(eta, " + g_", v, "_", chain[k], " * ", val_expr(k, rr))
      }
      out <- c(out, sprintf("log(phi(T_%s[V%s[r, %d] + 1] - (%s)) - phi(T_%s[V%s[r, %d]] - (%s)))",
        v, rr, j, eta, v, rr, j, eta))
    }
    out
  }
  xs_expr <- function(rr) {
    paste0("(", paste(vapply(match(items, chain), \(j) val_expr(j, rr), ""), collapse = " + "), ")")
  }
  focal_expr <- function(rr) {
    e <- gsub("\\bxs\\b", xs_expr(rr), focal)
    for (j in seq_len(J)) e <- gsub(paste0("\\b", chain[j], "\\b"), val_expr(j, rr), e)
    e
  }
  lines <- character()
  # 門檻
  for (j in seq_len(J)) {
    K <- ncat[j]
    v <- chain[j]
    lines <- c(lines, sprintf("T_%s[1] <- -30", v), sprintf("T_%s[2] <- 0", v))
    if (K > 2) {
      for (k in 3:K) lines <- c(lines, sprintf("T_%s[%d] <- T_%s[%d] + exp(lg%d_%s)", v, k, v, k - 1, k, v))
    }
    lines <- c(lines, sprintf("T_%s[%d] <- 30", v, K + 1))
  }
  norm_term <- function(yexpr, rr) {
    sprintf("(-log(s_y) - 0.9189385 - 0.5 * pow((%s - (%s)) / s_y, 2))", yexpr, focal_expr(rr))
  }
  rows_o <- rows[oy[rows[, "pid"]], , drop = FALSE]
  rows_m <- rows[!oy[rows[, "pid"]], , drop = FALSE]
  # 有 yscale 的人
  lines <- c(lines, "for (r in 1:Ro) {",
    paste0("  llo[r] <- ", paste(c(chain_terms("o"), norm_term("yo_r[r]", "o")), collapse = " +\n    ")), "}")
  # 沒有 yscale 的人
  if (is.null(aux)) {
    lines <- c(lines, "for (r in 1:Rm) {",
      paste0("  llm[r] <- ", paste(chain_terms("m"), collapse = " +\n    ")), "}")
  } else {
    lines <- c(lines, "for (r in 1:Rm) {",
      paste0("  llm[r] <- ", paste(c(chain_terms("m"), norm_term("(ybar + sy * u[um[r]])", "m")),
        collapse = " +\n    ")), "}")
  }
  pid_o <- unique(rows_o[, "pid"])
  pid_m <- unique(rows_m[, "pid"])
  st_o <- match(pid_o, rows_o[, "pid"])
  en_o <- c(st_o[-1] - 1, nrow(rows_o))
  st_m <- match(pid_m, rows_m[, "pid"])
  en_m <- c(st_m[-1] - 1, nrow(rows_m))
  lines <- c(lines, "for (i in 1:No) {", "  zo[i] ~ dpois(C - log(sum(exp(llo[sto[i]:eno[i]]))))", "}")
  if (is.null(aux)) {
    lines <- c(lines, "for (i in 1:Nm) {", "  zm[i] ~ dpois(C - log(sum(exp(llm[stm[i]:enm[i]]))))", "}")
  } else {
    lines <- c(lines, "for (i in 1:Nm) {", "  u[i] ~ dnorm(0, sd = 1)",
      "  zm[i] ~ dpois(C - log(sum(exp(llm[stm[i]:enm[i]]))) - log(sy) - 0.5 * u[i] * u[i] - 0.9189385)", "}")
  }
  dat <- list(Vo = rows_o[, chain, drop = FALSE], Vm = rows_m[, chain, drop = FALSE], Ro = nrow(rows_o),
    Rm = nrow(rows_m), yo_r = df[[y]][rows_o[, "pid"]], No = length(pid_o), Nm = length(pid_m),
    sto = st_o, eno = en_o, stm = st_m, enm = en_m, zo = rep(0, length(pid_o)), zm = rep(0, length(pid_m)), C = C)
  if (is.null(aux)) {
    dat$C <- C
  } else {
    dat$ybar <- mean(df[[y]], na.rm = TRUE)
    dat$sy <- stats::sd(df[[y]], na.rm = TRUE)
    um <- match(rows_m[, "pid"], pid_m)
    dat$um <- um
    # 輔助題目：長格式，觀察到的 (人, 題) 才寫；yscale 有觀察到 → 用觀察值；遺漏 → 用 ybar + sy * u
    A <- as.matrix(df[, aux])
    q <- which(!is.na(A), arr.ind = TRUE)
    q <- q[order(q[, 1], q[, 2]), , drop = FALSE]
    q_o <- q[oy[q[, 1]], , drop = FALSE]
    q_m <- q[!oy[q[, 1]], , drop = FALSE]
    for (k in seq_along(aux)) {
      v <- aux[k]
      lines <- c(lines, sprintf("T_%s[1] <- -30", v), sprintf("T_%s[2] <- 0", v))
      for (kk in 3:aux_ncat) lines <- c(lines, sprintf("T_%s[%d] <- T_%s[%d] + exp(lg%d_%s)", v, kk, v, kk - 1, kk, v))
      lines <- c(lines, sprintf("T_%s[%d] <- 30", v, aux_ncat + 1))
    }
    # 每題的截距與斜率放進向量 c_aux[k]、l_aux[k]，門檻矩陣 TA[k, ]
    for (k in seq_along(aux)) {
      for (kk in seq_len(aux_ncat + 1)) lines <- c(lines, sprintf("TA[%d, %d] <- T_%s[%d]", k, kk, aux[k], kk))
    }
    aux_block <- function(tag, ys) {
      c(sprintf("for (q in 1:Q%s) {", tag),
        sprintf("  eta%s[q] <- c_aux[it%s[q]] + l_aux[it%s[q]] * %s", tag, tag, tag, ys),
        sprintf("  for (k in 1:%d) {", aux_ncat),
        sprintf("    pa%s[q, k] <- phi(TA[it%s[q], k + 1] - eta%s[q]) - phi(TA[it%s[q], k] - eta%s[q])",
          tag, tag, tag, tag, tag),
        "  }",
        sprintf("  ya%s[q] ~ dcat(pa%s[q, 1:%d])", tag, tag, aux_ncat), "}")
    }
    lines <- c(lines, aux_block("o", "yq[q]"), aux_block("m", "(ybar + sy * u[uq[q]])"))
    lines <- c(lines, sprintf("for (k in 1:%d) {", length(aux)), "  c_aux[k] ~ dnorm(0, sd = 10)",
      "  l_aux[k] ~ dnorm(0, sd = 10)", "}")
    dat$Qo <- nrow(q_o)
    dat$Qm <- nrow(q_m)
    dat$yao <- A[q_o]
    dat$yam <- A[q_m]
    dat$ito <- q_o[, 2]
    dat$itm <- q_m[, 2]
    dat$yq <- df[[y]][q_o[, 1]]
    dat$uq <- match(q_m[, 1], pid_m)
  }
  txt <- paste0("nimbleCode({\n", paste(lines, collapse = "\n"), "\n})")
  list(code = eval(parse(text = txt)), text = txt, data = dat, n_rows = nrow(rows),
    const = C * (length(pid_o) + length(pid_m)))
}

# Blimp 的對照：焦點區塊 + 每個鏈上變數的截距、斜率、門檻
scale_map <- function(chain, ncat, focal_map, y_block) {
  m <- focal_map
  J <- length(chain)
  for (j in seq_len(J)) {
    v <- chain[j]
    m[[paste0("a_", v)]] <- paste0(v, "::Intercept")
    if (j < J) {
      for (k in (j + 1):J) m[[paste0("g_", v, "_", chain[k])]] <- paste0(v, "::", chain[k])
    }
    if (ncat[j] > 2) {
      for (k in 3:ncat[j]) m[[paste0("tau", k - 1, "_", v)]] <- paste0(v, "::Tau ", k - 1)
    }
  }
  m
}

# 門檻：由 log 間距累加
add_taus <- function(est, chain, ncat) {
  for (j in seq_along(chain)) {
    if (ncat[j] > 2) {
      g <- exp(est[paste0("lg", 3:ncat[j], "_", chain[j])])
      est[paste0("tau", 2:(ncat[j] - 1), "_", chain[j])] <- cumsum(g)
    }
  }
  est
}
