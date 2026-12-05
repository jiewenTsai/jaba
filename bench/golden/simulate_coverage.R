# 測試組裡每個 jaba() 建的模式能不能 obj$simulate()：在起始值上試一次，列出不能的原因。
# 從套件根目錄執行：Rscript bench/golden/simulate_coverage.R（寫 bench/golden/simulate_coverage.csv）
Sys.setenv(OPENBLAS_NUM_THREADS = "1", NOT_CRAN = "true")
suppressMessages(pkgload::load_all(".", quiet = TRUE))

cov_env <- new.env()
cov_env$file <- NA_character_
cov_env$test <- NA_character_
cov_env$rows <- list()
CovReporter <- R6::R6Class("CovReporter", inherit = testthat::Reporter, public = list(
  start_file = function(filename) cov_env$file <- basename(filename),
  start_test = function(context, test) {
    cov_env$test <- test
    set.seed(20261205)
  }
))
orig_jaba <- get("jaba", envir = asNamespace("jaba"))
try_sim <- function(mod) {
  model <- if (!is.null(mod$obj)) mod else mod$model
  if (length(model$layers$sr) > 0 || !is.null(model$sr_adaptive)) return("sr (grid)")
  if (length(model$layers$marginalize) > 0) return("marginalize (summed discrete)")
  obj <- model$obj
  seed <- .Random.seed
  on.exit(assign(".Random.seed", seed, envir = globalenv()))
  out <- tryCatch({
    obj$simulate()
    "ok"
  }, error = \(e) conditionMessage(e))
  obj$fn(obj$par)
  out
}
wrapped <- function(...) {
  mod <- orig_jaba(...)
  reason <- tryCatch(try_sim(mod), error = \(e) paste("probe failed:", conditionMessage(e)))
  dists <- tryCatch({
    model <- if (!is.null(mod$obj)) mod else mod$model
    paste(sort(unique(vapply(Filter(\(d) d$kind == "lik", model$ir$decls), \(d) d$dist, ""))), collapse = " ")
  }, error = \(e) NA_character_)
  cov_env$rows[[length(cov_env$rows) + 1]] <- data.frame(file = cov_env$file, test = cov_env$test,
    lik_dists = dists, result = substr(reason, 1, 120))
  mod
}
set_jaba <- function(f) {
  assignInNamespace("jaba", f, "jaba")
  pkg_env <- as.environment("package:jaba")
  unlockBinding("jaba", pkg_env)
  assign("jaba", f, envir = pkg_env)
  lockBinding("jaba", pkg_env)
}
set_jaba(wrapped)
rep <- testthat::MultiReporter$new(list(testthat::SilentReporter$new(), CovReporter$new()))
res <- testthat::test_dir("tests/testthat", reporter = rep, stop_on_failure = FALSE, load_package = "none")
set_jaba(orig_jaba)
cur <- do.call(rbind, cov_env$rows)
utils::write.csv(cur, "bench/golden/simulate_coverage.csv", row.names = FALSE)
cat(sprintf("%d models: %d simulate\n", nrow(cur), sum(cur$result == "ok")))
reason <- ifelse(cur$result == "ok", "ok", sub(" \\(.*", "", cur$result))
print(sort(table(reason), decreasing = TRUE))
cat("\nlikelihood distributions of models that fail (not sr/marginalize):\n")
bad <- cur$result != "ok" & !grepl("^sr|^marginalize", cur$result)
print(sort(table(unlist(strsplit(cur$lik_dists[bad], " "))), decreasing = TRUE))
