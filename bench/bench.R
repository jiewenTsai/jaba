# 時間與記憶體基準。一個案例跑一個 Rscript，用 /usr/bin/time -l 量整個行程的最大常駐記憶體：
#   bench/run.sh <lib 路徑> <輸出 tsv>
# 這個腳本印一列：案例、秒數、R 堆積的最大用量（MB，gc 的 max used）、迭代或抽樣次數、目標值
args <- commandArgs(TRUE)
case <- args[1]
suppressPackageStartupMessages(library(jaba.cond))
source(file.path(args[2], "tests", "testthat", "helper-models.R"))

run <- function(expr) {
  invisible(gc(reset = TRUE))
  t <- system.time(out <- eval.parent(substitute(expr)))[["elapsed"]]
  g <- gc()
  list(out = out, sec = t, mb = sum(g[, ncol(g)]))
}

m_rasch <- jaba.ir::jaba_model({
  b ~ normal(0, 3, dim = J) |> fix(fixb)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
m_pcm_cml <- jaba.ir::jaba_model({
  d ~ normal(0, 3, dim = c(J, L)) |> fix(fixd)
  theta ~ normal(0, 1, dim = N)
  y ~ partial_credit(eta = theta[person], steps = d[item, ], observed = TRUE)
})
sim_rasch <- function(N, J) {
  set.seed(3)
  y <- as.integer(stats::runif(N * J) < stats::plogis(rep(stats::rnorm(N), J) - rep(seq(-1.5, 1.5, length.out = J), each = N)))
  list(y = y, person = rep(seq_len(N), J), item = rep(seq_len(J), each = N), N = N, J = J, fixb = c(0, rep(NA, J - 1)))
}
poly_init <- function(cm, which, d) {
  init <- cm$values
  if (which == "nrm") init$sl[] <- matrix(0:(d$K - 1) * 0.7, d$J, d$K, byrow = TRUE)
  if (which == "tppcm") init$a[] <- 1
  init
}

res <- switch(case,
  load = run(NULL),
  ecm_2pl = {
    cm <- cond_model(model_2pl, sim_2pl(N = 1000, J = 20))
    r <- run(cond_ecm(cm, prior = "ml", tol = 1e-8))
    r$n <- r$out$iterations; r$obj <- utils::tail(r$out$objective, 1); r
  },
  gibbs_2pl = {
    cm <- cond_model(model_2pl, sim_2pl(N = 1000, J = 20))
    set.seed(1)
    r <- run(cond_gibbs(cm, n_iter = 2000, n_burn = 500))
    r$n <- 2500; r$obj <- NA; r
  },
  ecm_pcm = , ecm_gpcm = , ecm_grm = , ecm_nrm = , ecm_tppcm = {
    w <- sub("ecm_", "", case)
    d <- sim_poly(N = 500, J = 5, type = if (w == "nrm") "tppcm" else w)
    cm <- cond_model(get(paste0("model_", w)), d)
    r <- run(cond_ecm(cm, prior = "ml", tol = 1e-8, init = poly_init(cm, w, d), n_nodes = 21))
    r$n <- r$out$iterations; r$obj <- utils::tail(r$out$objective, 1); r
  },
  scores_gpcm = {
    d <- sim_poly(N = 500, J = 5, type = "gpcm")
    f <- cond_ecm(cond_model(model_gpcm, d), prior = "ml", max_iter = 1)
    r <- run(cond_scores(f, "wle"))
    r$n <- 500; r$obj <- NA; r
  },
  cml_rasch = {
    cm <- cond_model(m_rasch, sim_rasch(N = 2000, J = 30), cml = "theta")
    r <- run(cond_ecm(cm, prior = "ml"))
    r$n <- r$out$iterations; r$obj <- r$out$objective; r
  },
  bcml_pcm = {
    d <- sim_poly(N = 500, J = 5, type = "pcm")
    d$fixd <- matrix(NA, d$J, d$L); d$fixd[1, 1] <- 0
    cm <- cond_model(m_pcm_cml, d, cml = "theta")
    set.seed(1)
    r <- run(cond_gibbs(cm, n_iter = 2000, n_burn = 500))
    r$n <- 2500; r$obj <- NA; r
  },
  stop("unknown case ", case))
cat(sprintf("%s\t%.2f\t%.1f\t%s\t%s\n", case, res$sec, res$mb, res$n %||% NA, format(res$obj %||% NA, digits = 12)))
