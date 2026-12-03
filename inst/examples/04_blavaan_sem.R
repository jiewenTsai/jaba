# blavaan 的 SEM（PoliticalDemocracy）：結構路徑、等同限制、殘差共變；jaba_ml() 自動用兩階段起點
library(jaba)
model <- '
  ind60 =~ x1 + x2 + x3
  dem60 =~ y1 + a*y2 + b*y3 + c*y4
  dem65 =~ y5 + a*y6 + b*y7 + c*y8
  dem60 ~ ind60
  dem65 ~ ind60 + dem60
  y1 ~~ y5
  y2 ~~ y4 + y6
  y3 ~~ y7
  y4 ~~ y8
  y6 ~~ y8
'
pdem <- lavaan::PoliticalDemocracy
spec <- blavaan2bugs(model, data = pdem, fun = "bsem")
mod <- jaba_model(spec)
fit <- jaba_ml(mod)
fit
fit_lav <- lavaan::sem(model, data = pdem, meanstructure = TRUE)
c(jaba = -fit$nll, lavaan = lavaan::fitMeasures(fit_lav, "logl"))
est <- coef(fit)
pe <- lavaan::parameterEstimates(fit_lav)
both <- merge(est, pe[, c("lhs", "op", "rhs", "est")], by = c("lhs", "op", "rhs"), suffixes = c("_jaba", "_lavaan"))
both$diff <- both$est_jaba - both$est_lavaan
both[order(-abs(both$diff)), ][1:8, ]
