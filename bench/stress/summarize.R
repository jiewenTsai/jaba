# 彙整 res_stress_*.rds：每個情境的成功率、收斂、梯度、SE、局部極值、時間、記憶體
files <- list.files(pattern = "^res_stress_.*\\.rds$")
rows <- lapply(files, \(f) {
  res <- readRDS(f)
  name <- sub("^res_stress_(.*)\\.rds$", "\\1", f)
  ok <- vapply(res, \(x) isTRUE(x$ok), logical(1))
  good <- res[ok]
  get <- function(k) vapply(good, \(x) as.numeric(x[[k]]), numeric(1))
  warn <- vapply(good, \(x) x$warnings, character(1))
  data.frame(model = name, n = length(res), errors = sum(!ok),
    conv0 = sum(get("convergence") == 0), grad_max = max(get("max_grad")),
    grad_gt_1e3 = sum(get("max_grad") > 1e-3), se_bad = sum(!get("se_ok")),
    local_opt = sum(get("gap") > 1e-6), gap_max = max(get("gap")),
    warned = sum(warn != ""), rmse_med = median(get("rmse")),
    fit_s_med = median(get("sec_fit")), se_s_med = median(get("sec_se")),
    mem_mb_first = good[[1]]$mem_mb, mem_mb_last = good[[length(good)]]$mem_mb)
})
tab <- do.call(rbind, rows)
print(tab, digits = 3)
for (f in files) {
  res <- readRDS(f)
  for (x in res) {
    if (!isTRUE(x$ok)) cat(f, "rep", x$rep, "ERROR:", x$error, "\n")
    else if (x$warnings != "") cat(f, "rep", x$rep, "WARN:", substr(x$warnings, 1, 160), "\n")
  }
}
