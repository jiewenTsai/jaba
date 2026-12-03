# 參考值只算一次、凍結成 reference.rds；測試只讀檔，不在測試裡跑參考套件
# 執行：Rscript tests/testthat/testdata/make_reference.R（在套件根目錄）
y_lsat <- as.matrix(mirt::expand.table(mirt::LSAT7))
fit_mirt <- mirt::mirt(as.data.frame(y_lsat), 1, "2PL", quadpts = 141, theta_lim = c(-7, 7), verbose = FALSE,
  TOL = 1e-9, technical = list(NCYCLES = 20000))
coef_mirt <- mirt::coef(fit_mirt, IRTpars = TRUE, simplify = TRUE)$items
hs_model <- " visual  =~ x1 + x2 + x3
              textual =~ x4 + x5 + x6
              speed   =~ x7 + x8 + x9 "
fit_lav <- lavaan::cfa(hs_model, data = lavaan::HolzingerSwineford1939, meanstructure = TRUE)
pe_lav <- lavaan::parameterEstimates(fit_lav)
reference <- list(
  lsat7_2pl = list(loglik = as.numeric(mirt::extract.mirt(fit_mirt, "logLik")), a = unname(coef_mirt[, "a"]),
    b = unname(coef_mirt[, "b"]), source = paste("mirt", packageVersion("mirt"), "quadpts 141, theta_lim +-7")),
  hs_cfa = list(model = hs_model, loglik = as.numeric(lavaan::fitMeasures(fit_lav, "logl")),
    est = pe_lav[, c("lhs", "op", "rhs", "est")], source = paste("lavaan", packageVersion("lavaan")))
)
saveRDS(reference, "tests/testthat/testdata/reference.rds")
str(reference, max.level = 2)
