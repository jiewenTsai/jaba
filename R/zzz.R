# nimble 放在 Depends：nimble 自己的程式在模型建構時會呼叫未加前綴的內部函數（例如 getNimbleOption），
# 所以 nimble 必須是附加（attached）狀態；library(jaba) 會一起附加 nimble，nimbleCode() 直接可用。
# RTMB 整個匯入：產生的目標函數在套件命名空間下執行，要看得到 RTMB 的 AD 版函數（和 library(RTMB) 時相同）

#' @import RTMB
#' @importFrom stats anova coef fitted logLik nobs residuals setNames simulate vcov
#' @importFrom nimble nimbleCode
NULL
