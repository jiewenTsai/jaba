# Blimp UG 5.10：Blimp 以 FCS 插補有序題目的潛在反應分數，再用 lavaan 做常態 CFA。
# jaba 不插補：同一個問題用 5.9 的有序 probit CFA 直接對潛在反應積分。
# 兩者的潛在反應尺度不同（FCS 的潛在反應在其他變數之下殘差變異為 1），所以比較標準化負荷量與因素相關。
# 參考值：用 Blimp 存下的插補資料（imps.dat）在每個插補上跑 lavaan，再以 Rubin 規則合併
source("tutorials/blimp/R/ch05/ex5_9.R")   # 重新擬合 5.9 的模式（fit），也會重寫 ex5_9 的結果

# jaba：標準化負荷量 = lam / sqrt(lam^2 + 1)（潛在反應殘差變異 1、因素變異 1）
std <- function(p) c(stats::setNames(p$lam_x / sqrt(p$lam_x^2 + 1), sprintf("std x%d", 1:6)),
  stats::setNames(p$lam_y / sqrt(p$lam_y^2 + 1), sprintf("std y%d", 1:6)), cor_xy = p$rho)
ml10 <- ml_table(fit, std)

# 參考：Blimp 的插補資料 + lavaan（每個插補擬合，Rubin 合併）
imp_path <- file.path(blimp_folder("5.10"), "imps.dat")
imps <- utils::read.table(imp_path)
# 欄位依 5.10 的 VARIABLES（id v1:v9 y1:y6 v10:v16 x1:x6），前面加插補編號，後面是潛在反應 y1:y6、x1:x6。
# 注意：Blimp 範例附的 Ex5.10.R 只命名 v1:v8，少一欄，之後的名稱全部錯開一欄（見 notes）。
# 這裡的順序以相關確認過：第 31–36 欄與 y1:y6 相關 0.96 上下，第 37–42 欄與 x1:x6 相關 0.9 以上
names(imps) <- c("Imputation", "id", paste0("v", 1:9), paste0("y", 1:6), paste0("v", 10:16), paste0("x", 1:6),
  paste0("laty", 1:6), paste0("latx", 1:6))
model <- paste(paste("ylatent =~", paste0("laty", 1:6, collapse = " + ")),
  paste("xlatent =~", paste0("latx", 1:6, collapse = " + ")), sep = "\n")
t1 <- tic()
per_imp <- lapply(split(imps, imps$Imputation), \(dd) {
  f <- lavaan::cfa(model, data = dd, estimator = "ml", std.lv = TRUE)
  ss <- lavaan::standardizedSolution(f)
  ss <- ss[(ss$op == "=~") | (ss$op == "~~" & ss$lhs == "ylatent" & ss$rhs == "xlatent"), ]
  nm <- ifelse(ss$op == "=~", paste("std", sub("lat", "", ss$rhs)), "cor_xy")
  list(est = stats::setNames(ss$est.std, nm), se = stats::setNames(ss$se, nm))
})
sec_lav <- tic() - t1
est_m <- sapply(per_imp, `[[`, "est")
se_m <- sapply(per_imp, `[[`, "se")
m <- ncol(est_m)
qbar <- rowMeans(est_m)
tot_se <- sqrt(rowMeans(se_m^2) + (1 + 1 / m) * apply(est_m, 1, stats::var))

keys <- c(sprintf("std x%d", 1:6), sprintf("std y%d", 1:6), "cor_xy")
tab <- data.frame(parameter = keys, jaba = unname(ml10$est[keys]), jaba_se = unname(ml10$se[keys]),
  blimp = unname(qbar[keys]), blimp_sd = unname(tot_se[keys]))
tab$diff_sd <- (tab$jaba - tab$blimp) / tab$blimp_sd
tab$note <- "Blimp column: lavaan on Blimp's 20 FCS imputations, Rubin-pooled (SE, not posterior SD)"
write_compare(tab, "5.10")
write_fit(fit, "5.10", n_obs = nrow(d), n_missing = sum(is.na(cbind(X, Y))), sec = sec,
  extra = list(seconds_lavaan_mi = sec_lav, n_imputations = m))
