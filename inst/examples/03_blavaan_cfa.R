# blavaan 的 CFA：blavaan2bugs() 翻譯，jaba 估 ML；對照 lavaan
library(jaba)
model <- ' visual  =~ x1 + x2 + x3
           textual =~ x4 + x5 + x6
           speed   =~ x7 + x8 + x9 '
hs <- lavaan::HolzingerSwineford1939
spec <- blavaan2bugs(model, data = hs, fun = "bcfa")
spec
mod <- jaba_model(spec)
fit <- jaba_ml(mod)
fit
est <- coef(fit)
fit_lav <- lavaan::cfa(model, data = hs, meanstructure = TRUE)
c(jaba = -fit$nll, lavaan = lavaan::fitMeasures(fit_lav, "logl"))
pe <- lavaan::parameterEstimates(fit_lav)
both <- merge(est, pe[, c("lhs", "op", "rhs", "est")], by = c("lhs", "op", "rhs"), suffixes = c("_jaba", "_lavaan"))
both$diff <- both$est_jaba - both$est_lavaan
both
