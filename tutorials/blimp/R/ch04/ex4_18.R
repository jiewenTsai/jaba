# Ex4.18 量表總分的交互作用：yscale ~ xscale + m + m * xscale，xscale = x1 + ... + x7；
# m 是完整的二元調節變項；y1:y5 ~ yscale 是輔助變項。寫法同 4.17b（ex4_scale_tools.R）
# Blimp 附的 Ex4.18.blimp-out 只有表頭、沒有估計值，所以這裡只列 jaba 的估計與 SE
source("tutorials/blimp/R/ch04/ex4_common.R")
source("tutorials/blimp/R/ch04/ex4_scale_tools.R")

df <- read_blimp("4.18")
chain <- c(paste0("x", 1:7), "m")
ncat <- c(rep(4, 7), 2)
items <- paste0("x", 1:7)
focal <- "b0 + b1 * xs + b2 * m + b3 * m * xs"
aux <- paste0("y", 1:5)

sm <- build_scale_model(df, chain, ncat, items, focal, y = "yscale", aux = aux)
inits <- list(b0 = 18, b1 = 0.25, s_y = 4.3)
for (v in chain) inits[[paste0("a_", v)]] <- 0
fit <- jaba_ml(sm$code, sm$data, inits = inits, latent = "u", dcat_sum_one = TRUE)
print(fit)
est <- ml_values(fit)
est <- add_var(est, "s_y")
sx <- summary(fit)
pars <- c("b0", "b1", "b2", "b3", "s_y")
cmp <- data.frame(parameter = c(pars[1:4], "s_y^2"), jaba = unname(est[c(pars[1:4], "s_y^2")]),
  se = c(sx$se[match(pars[1:4], sx$par)], NA), blimp = NA, blimp_sd = NA, diff_sd = NA,
  note = "Blimp output in the examples repository has no estimates")
# 簡單斜率：m = 0 與 m = 1 時 xscale 的斜率
cmp <- rbind(cmp, data.frame(parameter = c("slope_m0", "slope_m1"), jaba = c(est["b1"], est["b1"] + est["b3"]),
  se = NA, blimp = NA, blimp_sd = NA, diff_sd = NA, note = "simple slopes of xscale"))
row <- fit_row(fit, n_obs = nrow(df), n_missing = n_na(df, c("yscale", chain, aux)))
row$neg_loglik <- row$neg_loglik - sm$const
write_results("4_18", cmp, row)
