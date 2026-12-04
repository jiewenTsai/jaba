# 論文模式的資料與 birt 參考值：只算一次、凍結成 birt_reference.rds（birt 不在 Suggests，測試只讀檔）
# 執行：Rscript tests/testthat/testdata/make_birt_reference.R（在套件根目錄）
library(birt)
ctl <- rtmb_control(method = "ml")
loglik <- function(fit) as.numeric(logLik(fit))

# RT-IRT 家族：N 200、K 6（N 500、K 10 時每個模式要 1 到 6 分鐘）
rt_data <- sim_rtirt(N = 200, K = 6, seed = 1)
items <- paste0("y", 1:6)
times <- paste0("t", 1:6)
m_rtirt <- rtirt_syntax(items, times)
m_cross <- rtirt_syntax(items, times, cross = "free")
m_scale <- paste(m_cross, sprintf("V(%s) ~ ability", paste(times, collapse = " + ")), sep = "\n")
limits <- vapply(times, \(v) unname(quantile(rt_data[[v]], 0.9)), numeric(1))
censor_list <- setNames(lapply(limits, \(u) c(upper = u)), times)

# HGRM（birt README 的 MNLFA）：N 600、J 8
hgrm_data <- sim_hgrm(N = 600, J = 8, seed = 1)
hgrm_data$logT <- as.numeric(scale(hgrm_data$logT))
m_hgrm <- "
  SA =~ y1 + y2 + y3 + y4 + y5 + y6 + y7 + y8
  E(y1 + y2 + y3 + y4 + y5 + y6 + y7 + y8) ~ pa*logT:SA
  E(y1 + y2) ~ logT
  E(SA) ~ logT
  V(SA) ~ logT
"

birt_reference <- list(
  rt_data = rt_data,
  limits = unname(limits),
  hgrm_data = hgrm_data,
  loglik = c(
    rtirt = loglik(birt(m_rtirt, rt_data, control = ctl)),
    cross = loglik(birt(m_cross, rt_data, control = ctl)),
    scale = loglik(birt(m_scale, rt_data, control = ctl)),
    shash = loglik(birt(m_rtirt, rt_data, control = ctl, family = list(.continuous = shash()))),
    censor = loglik(birt(m_rtirt, rt_data, control = ctl, censor = censor_list)),
    hgrm = loglik(birt(m_hgrm, hgrm_data, ordered = TRUE, control = ctl))
  ),
  source = paste("birt", packageVersion("birt"), "method ml (AGHQ k = 9)")
)
saveRDS(birt_reference, "tests/testthat/testdata/birt_reference.rds")
print(birt_reference$loglik, digits = 12)
