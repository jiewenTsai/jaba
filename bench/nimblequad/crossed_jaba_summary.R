files <- list.files(pattern = "^res_crossed_jaba_rep[0-9]+\\.rds$")
res <- do.call(rbind, lapply(files, readRDS))
saveRDS(res, "res_crossed_jaba.rds")
ok <- res[!is.na(res$loglik), ]
cat("failed fits:\n")
print(res[is.na(res$loglik), c("rep", "layout")])
agg <- aggregate(cbind(sec, mu_b, sigma_b, a_bias, a_rmse, conv) ~ layout, ok, mean)
print(agg, digits = 4)
sd_sigma <- aggregate(sigma_b ~ layout, ok, sd)
print(sd_sigma, digits = 4)
wide <- merge(ok[ok$layout == "three_layer", ], ok[ok$layout == "all_laplace", ], by = "rep")
gap <- wide$loglik.x - wide$loglik.y
cat(sprintf("logLik three_layer - all_laplace: mean %.3f, range %.3f to %.3f (n = %d)\n", mean(gap), min(gap), max(gap), length(gap)))
