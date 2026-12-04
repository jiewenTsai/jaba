# Ex6.2 兩層 FCS 多重插補：jaba 不插補。分析模式和 Ex6.1 相同，jaba 的結果直接取 ex6_1.R 的估計
# （須先跑 ex6_1.R）。參照值改成 Blimp 存下的 20 組插補（imps.dat）以 lmer（REML）分析、Rubin 規則合併
source("tutorials/blimp/R/ch06/ex6_common.R")

imps <- utils::read.table(file.path(blimp_folder("6.2"), "imps.dat"))
names(imps) <- c("imputation", "level1id", "level2id", "v1_i", "v2_i", "d1_i", "v3_i", "x1_i", "v4_i", "v5_i",
  "x2_i", "y_i", "d2_j", "x3_j", "v6_j")

fits <- lapply(split(imps, imps$imputation), \(im) {
  im$x1_c <- im$x1_i - mean(im$x1_i)
  im$x2_c <- im$x2_i - mean(im$x2_i)
  im$d1_c <- im$d1_i - mean(im$d1_i)
  im$x3_c <- im$x3_j - mean(im$x3_j)
  f <- lme4::lmer(y_i ~ x1_c + x2_c + d1_c + x3_c + d2_j + (1 | level2id), data = im, REML = TRUE)
  vc <- as.data.frame(lme4::VarCorr(f))
  list(b = c(lme4::fixef(f), tau_y2 = vc$vcov[1], s_y2 = vc$vcov[2]),
    v = c(diag(as.matrix(stats::vcov(f))), NA, NA))
})
m <- length(fits)
qmat <- do.call(rbind, lapply(fits, `[[`, "b"))
umat <- do.call(rbind, lapply(fits, `[[`, "v"))
qbar <- colMeans(qmat)
# Rubin：總變異 = 組內 + (1 + 1/m) 組間
tvar <- colMeans(umat) + (1 + 1 / m) * apply(qmat, 2, stats::var)
pooled <- data.frame(parameter = c("b00", "b1", "b2", "b3", "b4", "b5", "tau_y^2", "s_y^2"),
  mi = unname(qbar), mi_se = unname(sqrt(tvar)))

j61 <- utils::read.csv("tutorials/blimp/results/ex6_1.csv")
cmp <- merge(j61[c("parameter", "jaba")], pooled, by = "parameter", sort = FALSE)
names(cmp) <- c("parameter", "jaba", "blimp", "blimp_sd")
cmp$diff_sd <- (cmp$jaba - cmp$blimp) / cmp$blimp_sd
cmp$blimp <- round(cmp$blimp, 4)
cmp$blimp_sd <- round(cmp$blimp_sd, 4)
cmp$note <- "blimp = FCS imputations pooled by Rubin's rules (lmer REML); blimp_sd = pooled SE"
fit_row <- utils::read.csv("tutorials/blimp/results/ex6_1_fit.csv")
fit_row$note <- "same fit as ex6_1 (jaba integrates the missing values instead of imputing)"
utils::write.csv(fit_row, "tutorials/blimp/results/ex6_2_fit.csv", row.names = FALSE)
cmp$jaba <- round(cmp$jaba, 4)
cmp$diff_sd <- round(cmp$diff_sd, 3)
utils::write.csv(cmp, "tutorials/blimp/results/ex6_2.csv", row.names = FALSE)
print(cmp)
