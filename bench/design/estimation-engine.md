# jaba 能不能當估計架構（2026-12-04 研究筆記）

問題：jaba 現在是「BUGS → nimble 解析 → 產生 RTMB 目標函數 → 估計」。後半段（估計器）能不能獨立出來，接其他前端（手寫 RTMB、lavaan 語法、公式、nella 的 PLmixed 語法）？

結論：**可以，而且大部分已經是了。** 估計器只依賴一個很小的「模式契約」。加一個建構函數 `jaba_rtmb()` 就能讓手寫的 RTMB 目標函數用上 ML、穩健 SE、ELGM、MCMC，原型已實作並測過（`R/rtmb_front.R`、`tests/testthat/test-l2-rtmb.R`）。和 BUGS 綁在一起的只有少數幾個功能，各有替代方案。

## 1. 估計器實際用到模式物件的什麼

逐檔盤點 `model$...` 的使用（`R/jaba.R`、`bayes.R`、`mcmc.R`、`casewise.R`、`efa.R`、`api.R`）：

| 欄位 | 誰用 | 必要性 |
|---|---|---|
| `obj`（`RTMB::MakeADFun` 的結果，`random` 與 `integrate` 已設好） | 全部 | 必要 |
| `lower`、`upper` | `jaba_ml`、`summary`（邊界）、外層轉換（ELGM、MH、SIR） | 必要（可以是 ±Inf） |
| `layers$log_par`、`pd_par`、`simplex_par` | 標籤、原尺度摘要 | 選用 |
| `bayes` | 標籤、`jaba_elgm`／`jaba_mcmc` 檢查 | 必要 |
| `nimble`（nimble 模式物件） | 參數標籤的索引、`jaba_values()`、逐單位結構、Gibbs 的先驗、格點檢查 | 選用（見第 2 節） |
| `f`、`make_unit_f`、`idx` | `jaba_casewise()`、`sr_adaptive` | 選用 |
| `input` | 加先驗重建（`as_bayes`）、加寬格點重建（`check_grid`） | 選用 |

所以核心契約只有四樣：**AD 目標函數（已分好層）、外層界限、哪些參數在 log／Cholesky／alr 尺度、目標函數是概似還是後驗。**

## 2. 和 BUGS／nimble 綁住的功能與替代方案

| 功能 | 現在怎麼做 | 不經過 BUGS 時 |
|---|---|---|
| 參數標籤 `b[2, 1]` | nimble 的節點名稱 | 退回 `b[3]`（原型已這樣做） |
| `jaba_values()`（含決定性節點） | nimble 計算 | 不提供；用 `coef()` |
| 先驗、加先驗重建 | 從 BUGS 讀先驗、`bayes = TRUE` 重建 | 使用者給含先驗的函數並設 `bayes = TRUE`（原型的做法） |
| 預設先驗、自動分層 | 讀 BUGS 的宣告 | 不提供（前端的工作） |
| 逐單位結構（`jaba_casewise`、`sr_adaptive`） | nimble 圖上的連通分量 | **Laplace 層 Hessian 的稀疏樣式**（`obj$env$spHess(random = TRUE)`）的連通分量就是獨立單位，不需要圖 |
| 逐單位對數概似（case-wise score、IPC） | 程式產生器輸出逐單位向量 `.llu` | 需要前端提供逐單位的輸出（例如函數多回傳一個 `REPORT` 向量）；適應性求積本身不需要 |
| 格點範圍檢查 | 讀 sr 變數的先驗、重建 | 只能做「加寬格點重錄帶」這一半（需要使用者的函數，原型有 `f`） |

## 3. 現在其實有三份估計引擎

| 位置 | 內容 |
|---|---|
| `bayes_books_rtmb/common/engine.R` | `fit_lemml()`、`fit_elgm()`、`boundary_rules()`、`laplace_collapse_check()`、`check_sr_width()`、`outer_slice_check()`、`write_report()`：六本書的 29 個例子都用它 |
| `nella/`（PLmixed／galamm 語法前端） | 沿用上面那份 engine.R |
| `jaba/R/` | `jaba_ml`、`summary`（尺度不變的數值 Hessian、邊界與山脊判斷）、`jaba_elgm`（乘積／稀疏格點、SIR、原尺度摘要）、`jaba_mcmc`（MH 多鏈、Gibbs、tmbstan）、`jaba_casewise`、`sr_adaptive`、`jaba_fit_indices`、`jaba_rotate` |

三份做同一件事，jaba 這份最完整，也是唯一有測試套件的。把書和 nella 的模式都改走 `jaba_rtmb()`（或它們自己的前端產生 `jaba_model`），就只剩一份引擎要維護。

## 4. 外部對照：其他「吃任意目標函數」的估計工具

| 工具 | 吃什麼 | 給什麼 | jaba 後端多了什麼 |
|---|---|---|---|
| TMB／RTMB 本身（`nlminb` + `sdreport`） | 任意 AD 函數 | Laplace、ML、delta 法 SE | 每個變數選積分層、SR 與 Laplace 混用的檢查、尺度不變 SE、邊界／山脊判斷 |
| aghq（`marginal_laplace_tmb`） | 任意 TMB obj | 外層 AGHQ | 稀疏格點、SIR 補分位數、原尺度動差、自動選格點 |
| tmbstan | 任意 TMB obj | NUTS | 內層積分掉的 MH（MCMC-INLA）、離散外層 Gibbs |
| nimbleQuad | nimble 模式（要編譯 C++） | 逐單位 AGHQ、巢狀近似 | 不用編譯；離散潛在變數精確加總（nimbleQuad 會漏掉，見 `bench/nimblequad/`） |
| INLA（rgeneric／cgeneric） | 自訂的潛在高斯部分 | 完整 INLA | 沒有 ML；jaba 頻率與貝氏用同一個目標函數 |
| glmmTMB、galamm | 公式 | 自己的估計 | 前端不同；它們的模式也可以輸出成 jaba_model |

所以 jaba 後端的位置是：**在 TMB 的 obj 之上，提供分層積分的選擇與一整套推論工具**，和 aghq、tmbstan 是同一層，但多了 ML 端的診斷與逐單位工具。這也符合「引擎，不是新估計量」的定位：每個部分都是既有方法（Bock–Aitkin MML、Laplace、SR、AGHQ、ELGM、MCMC-INLA、IPC）。

## 5. 原型 `jaba_rtmb()`

```r
nll_2pl <- function(pars) {
  a_pos <- exp(pars$a)                   # log_par = "a"：函數裡自己 exp()
  ...
  -ll
}
mod <- jaba_rtmb(nll_2pl, list(a = rep(0, 5), b = rep(0, 5), theta = rep(0, 1000)),
  sr = "theta", sr_grid = seq(-7, 7, 0.1), log_par = "a")
fit <- jaba_ml(mod)        # -logLik 2658.805，和 mirt、BUGS 版相同
summary(fit)               # 含原尺度 a 的 SE
mod_b <- jaba_rtmb(nll_2pl_with_priors, ..., bayes = TRUE)
jaba_elgm(mod_b)           # 稀疏格點；log p(y) -2685.2335，和 BUGS 版完全相同
jaba_mcmc(mod_b)           # 4 條鏈 MH
```

目前不支援：`jaba_casewise()`、`sr_adaptive`、`jaba_values()`、自動加先驗重建（都會給清楚的錯誤訊息）。

## 6. 如果要做完整，下一步

1. 逐單位結構改用 Hessian 稀疏樣式（第 2 節），讓 `sr_adaptive` 與 `jaba_casewise()` 也能用在 `jaba_rtmb()`。逐單位輸出約定成「函數回傳 −ll，並 `REPORT(ll_unit)`」。
2. `jaba_rtmb(make_f = function(bayes) ...)`：給一個能產生有／無先驗兩種函數的工廠，`jaba_elgm()` 就能像 BUGS 版一樣自動重建。
3. 把 `bayes_books_rtmb/common/engine.R` 的獨有檢查（`laplace_collapse_check`：拿 SR 版當參照檢查 Laplace；`outer_slice_check`：外層一維切片看 AGHQ 的尾巴）移進 jaba，engine.R 就可以退休。
4. nella 的前端改為產生 `jaba_model`。
