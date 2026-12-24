# The numbers in "Verified results" of README.md. Run in the package folder with jaba installed:
#   Rscript bench/readme_numbers.R
# The models and the simulated data are those of the tests (tests/testthat/helper-models.R).
suppressPackageStartupMessages(library(jaba))
source("tests/testthat/helper-models.R")
sec <- function(e) {
  t0 <- proc.time()[["elapsed"]]
  v <- suppressMessages(e)
  list(v = v, s = proc.time()[["elapsed"]] - t0)
}
last <- function(fit) utils::tail(fit$objective, 1)
chk <- function(fit) {
  k <- cond_check_ecm(fit)
  sprintf("largest gradient %.1e, optim() climbs %.1e further", k[["gradient"]], k[["optim_gain"]])
}
wide <- function(d, n_col) as.data.frame(matrix(d$y, d$N, n_col, dimnames = list(NULL, paste0("y", seq_len(n_col)))))

cat(R.version.string, "| jaba", format(utils::packageVersion("jaba")), "| threads", cond_threads(), "\n")

d <- sim_2pl(N = 200, J = 8)
set.seed(1)
g <- sec(cond_gibbs(cond_model(model_2pl, d), n_iter = 1500, n_burn = 500))
cat(sprintf("2PL N 200 J 8, 1500 sweeps: %.2f s\n", g$s))

cm <- cond_model(model_2pl, sim_2pl(N = 500, J = 10, seed = 1))
for (acc in c(FALSE, TRUE)) {
  f <- sec(cond_ecm(cm, prior = "ml", n_nodes = 41, tol = 1e-8, max_iter = 2000, accelerate = acc))
  cat(sprintf("2PL N 500 J 10, 41 nodes, SQUAREM %s: %d iterations, %d ECM steps, %d accepted, %.2f s, objective %.8f, %s\n",
    acc, f$v$iterations, f$v$n_steps, f$v$n_accepted, f$s, last(f$v), chk(f$v)))
}

d <- sim_lca()
cm <- cond_model(model_lca, d[c("y", "person", "item", "N", "J", "K")])
init <- cm$values
init$p <- cbind(rep(0.3, d$J), rep(0.7, d$J))
f <- sec(cond_ecm(cm, prior = "ml", init = init))
# the same EM by hand, to convergence
Y <- matrix(d$y, d$N, d$J)
w <- c(0.5, 0.5)
p <- init$p
for (i in 1:5000) {
  l <- sapply(1:2, \(k) log(w[k]) + Y %*% log(p[, k]) + (1 - Y) %*% log(1 - p[, k]))
  r <- exp(l - apply(l, 1, max))
  r <- r / rowSums(r)
  w <- colMeans(r)
  p <- sweep(t(Y) %*% r, 2, colSums(r), "/")
}
cat(sprintf("LCA: %d iterations, %d steps, %.2f s, %s, p against EM by hand: %.1e\n", f$v$iterations, f$v$n_steps, f$s,
  chk(f$v), max(abs(matrix(f$v$values$p, d$J) - p))))

d <- sim_cfa()
set.seed(1)
g <- sec(cond_gibbs(cond_model(model_cfa, d), n_iter = 600, n_burn = 200))
cat(sprintf("CFA N 300 J 6, 600 sweeps: %.2f s\n", g$s))
f <- sec(cond_ecm(cond_model(model_cfa_q, c(d, list(mk = c(1, 0, 0, 1, 0, 0)))), prior = "ml", tol = 1e-9, n_nodes = 5))
lv <- lavaan::cfa("f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6", data = wide(d, 6), meanstructure = TRUE)
cat(sprintf("CFA by ML: %.2f s, logLik %.4f, lavaan %.4f\n", f$s, last(f$v), as.numeric(lavaan::logLik(lv))))

d$y <- with(d, { set.seed(5); stats::rbinom(N * J, 1, stats::plogis(eta_true[cbind(person, fac[item])])) })
f <- sec(cond_ecm(cond_model(model_mirt_q, d), prior = "ml", n_nodes = 9))
cat(sprintf("Two-dimensional 2PL, 81 nodes: %.2f s, %s\n", f$s, chk(f$v)))

d <- sim_growth()
f <- sec(cond_ecm(cond_model(model_growth_q, d), prior = "ml", tol = 1e-10, n_nodes = 5, max_iter = 2000))
lv <- lavaan::growth(paste("i =~ 1*y1 + 1*y2 + 1*y3 + 1*y4", "s =~ 0*y1 + 1*y2 + 2*y3 + 3*y4",
  "y1 ~~ r*y1", "y2 ~~ r*y2", "y3 ~~ r*y3", "y4 ~~ r*y4", sep = "\n"), data = wide(d, 4))
cat(sprintf("Growth curve: %.2f s, logLik %.4f, lavaan %.4f\n", f$s, last(f$v), as.numeric(lavaan::logLik(lv))))

d <- sim_sem()
f <- sec(cond_ecm(cond_model(model_sem_q, d), prior = "ml", tol = 1e-9, n_nodes = 5, max_iter = 2000))
lv <- lavaan::sem("f1 =~ y1 + y2 + y3\n f2 =~ y4 + y5 + y6\n f2 ~ f1", data = wide(d, 6), meanstructure = TRUE)
pe <- lavaan::parameterEstimates(lv)
cat(sprintf("SEM: %.2f s, logLik %.4f, lavaan %.4f, beta %.4f, lavaan %.4f\n", f$s, last(f$v),
  as.numeric(lavaan::logLik(lv)), f$v$values$beta, pe$est[pe$lhs == "f2" & pe$op == "~"]))
