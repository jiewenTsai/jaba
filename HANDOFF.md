# 交接：jaba.cond 0.1.0（2026-12-21，雲端 R 4.6.2）

這份文件記錄雲端做到哪裡，讓你在本機用 Claude Code 接著做。

## 在本機跑起來

```r
remotes::install_github("jiewenTsai/jaba.ir")
remotes::install_github("jiewenTsai/birtRcpp")   # 比對測試用，可以不裝
remotes::install_local("pgladder")                # 比對測試用，可以不裝
remotes::install_local("jaba.cond")
testthat::test_local("jaba.cond")
Sys.setenv(JABA_COND_LONG = "true")               # 再跑一次，加上 Geweke
testthat::test_local("jaba.cond", filter = "geweke")
```

套件沒有用 roxygen 產生 NAMESPACE 和 man/。NAMESPACE 是手寫的，函數說明寫在 R 檔的 roxygen 註解裡。要跑 R CMD check 前，先決定要不要改用 `devtools::document()` 產生。

## 檔案

| 檔案 | 內容 |
|---|---|
| R/model.R | `cond_model()`：翻譯並編譯 IR、整欄求值、判斷每個宣告的族、分配表、起始值 |
| R/plan.R | `cond_plan()`：每個變數一個區塊，數值檢查仿射，決定 normal 或 mh |
| R/gibbs.R | `cond_gibbs()`、`gibbs_sweep()`：MH 區塊、擴充變數、常態區塊 |
| R/ecm.R | `cond_ecm()`：Gauss–Hermite 積分、PG 與 probit 的 CM 步、MH 區塊的牛頓步 |
| R/checks.R | `cond_check_conditionals()`、`cond_simulate()`、`cond_geweke()`、`cond_check_ecm()` |
| src/rng.cpp、rng.h | 從 birtRcpp 搬來：PG(1, z)、截斷常態、反高斯、反 Gamma、精確度形式的多變量常態 |
| src/blocks.cpp | 逐元素的區塊抽樣：常態、截斷常態、PG(n, z)、Albert–Chib、反 Gamma |

## 測試結果（雲端）

`testthat::test_local()`：conditionals 6、draws 5、ecm 7、plan 6，全部通過。Geweke 預設略過。

| 測試 | 內容 | 結果 |
|---|---|---|
| draws | PG(1, z) 與 PG(2, z) 的平均，各 4000 次 | 通過（\|z\| < 4.5） |
| plan | 2PL 三個區塊是 normal。對數常態先驗的 a 是 mh。`theta / s` 的 s 是 mh | 通過 |
| conditionals | 2PL、probit 加對數常態 a、RT 模型的常數差 | 小於 1e-8 |
| conditionals | Rasch 的 theta 與 b 條件分配和 pgladder 手推的版本比 | 相差小於 1e-12 |
| ecm | 2PL 邊際 ML（N = 300，J = 5）：單調、梯度、optim | 通過 |
| ecm | probit 加對數常態 a 的 MAP：單調 | 通過 |
| ecm | 2PL 邊際 ML 的對數概似和 `birtRcpp::ecm(model = "irt", prior = "ml")` 比 | 相對差小於 1e-6 |
| geweke | 2PL（PG）、probit 加 MH、RT 模型（PG 加常態子宣告），N = 4、J = 3，鏈長與前向各 20000 | 三個模型都通過（每個動差 \|z\| < 4.5），共 1.6 分鐘 |

## 觀察到的現象

2PL ML 在 N = 200、J = 4（種子 1）時沒有收斂。第 3 題的 a 走到 0.016，b 走到 −160。optim 也往同一個方向爬，所以這組資料的 ML 不存在（落在邊界上），不是 ECM 的錯。`prior = "map"` 或 Gibbs 會把它拉回來。這個案例可以當成教學例子。

2PL ML 用 PG 下界的 ECM 是線性收斂，N = 500、J = 10 要 250 輪、42 秒。2026-12-21 已在本機加上 SQUAREM（見下方〈本機接手之後〉）。

## 下一步（依我建議的順序）

1. ~~SQUAREM 加速 ECM~~：2026-12-21 完成。
2. 中間的決定性宣告（`eta <- ...`）。做法是在規劃時沿著 reads 往上追，算出每個子列讀到區塊的哪個元素。
3. 同一列讀到同一區塊兩個元素（多維 theta、交叉負荷）。做法是把區塊改成每人一個小向量，用 `rmvn_prec()` 一次抽。birtRcpp 的 `draw_mvn` 已經有。
4. ~~變異數區塊的共軛更新~~：2026-12-21 完成，做成精確度加 Gamma 先驗（見下方）。
5. 有序反應（GRM）：pgladder 的 GRM 分支已經有 PG(2) 加截斷常態閾值的做法。
6. ECM 的積分變數先驗帶估計的超參數，例如潛在迴歸。
7. pgladder 第 2、3 階的事後平均比對（目前只比了第 1 階的條件分配）。

## 雲端環境做過的事

把 R 從 4.3.3 升到 4.6.2（CRAN 的 apt 來源），從原始碼重編了用到的套件。jaba.ir 是原版安裝，沒有改任何檔案。

## 本機接手之後（2026-12-21，本機 R 4.5.3）

### 環境

本機原本的 jaba.ir 是 0.1.2，jaba.cond 要 0.3.0 以上，裝不起來。測試時把 GitHub 的 jaba.ir 0.3.0（commit 80de55e）裝在暫存 library，用 `R_LIBS` 指過去。主要的 R library 還沒升級。jaba 0.9.1 在 jaba.ir 0.3.0 下可以載入和建模，但 0.3.0 的 `jaba_model()` 是嚴格模式，觀測宣告要寫 `observed = TRUE`。

### SQUAREM

`cond_ecm(accelerate = TRUE)` 是預設。實作在 R/ecm.R 的 `ecm_squarem()`，照 birtRcpp 的 `em_squarem()` 改寫，有兩點不同：

- 外插在每個區塊的無界尺度（`to_free()`）上做，落在支撐邊界上的元素不外插。
- 外插後的 F(xa) 要不低於 F(F(x)) 才採用（birtRcpp 是和 F(x) 比），所以加速後至少和普通的兩步一樣好。

打包與拆包抽成 `ecm_pack()`、`ecm_unpack()`，`cond_check_ecm()` 也改用它們。新增兩個測試，全部 13 項通過（略過 pgladder 與 Geweke）。

| 案例 | 做法 | 輪數 | ECM 步數 | 秒 | 收斂 |
|---|---|---|---|---|---|
| N = 500，J = 10，41 節點，seed 1 | 普通 | 181 | 181 | 9.9 | 是 |
| 同上 | SQUAREM | 25 | 49 | 3.0 | 是 |
| N = 200，J = 4，seed 1（ML 不存在） | 普通 | 2000 | 2000 | 16.8 | 否 |
| 同上 | SQUAREM | 2001 | 4001 | 37.9 | 否 |

ML 不存在的案例，兩種做法都往邊界跑（a 的最小值 0.018 和 0.003），走的路徑不同，目標函數不能互相比較。這種資料 SQUAREM 只會多花時間。

### 微分後端的決定

把 jaba() 產生的 `mod$f` 重新錄成 RTMB tape（`random =` 設成區塊，再用 `env$spHess(random = TRUE)`），區塊梯度和對角 Hessian 和 `block_logtarget()` 一致到有限差分誤差內。不過使用者決定 jaba.cond 只靠 Rcpp，不接 RTMB 也不接 lumos。標準誤之後改用 Louis 公式或數值 Hessian。實驗細節在 lab-log 與 C2N。

### 新的方向與順序

- 混合做法：保留直接執行計畫的版本當參考，另外加 `cond_code()`，從同一份計畫產生使用者能讀、能改的 Gibbs 或 ECM 程式碼。測試用同一個種子要求兩邊抽出相同的值。
- 開發順序：SQUAREM（完成）、變異數共軛（完成，含逆 Gamma）、LCA 與 GMM（完成）、CFA（完成 Gibbs 與固定共變數的 ECM，見下方）、SEM 與成長曲線。

### 離散類別區塊（2026-12-21）

新檔 `R/discrete.R`，三種新區塊：

- `discrete`：先驗是 dcat、dcatlogit 或 dbern 的變數。Gibbs 列舉每個值精確抽樣（`discrete_draw()`）。
- `dirichlet`：ddirch 先驗，子宣告都是 dcat(prob = w)。Gibbs 抽 Dirichlet，ECM 取期望人數的眾數。SQUAREM 用加法對數比（`block_to_free()`）。
- `beta`：dbeta 先驗，子宣告是沒有連結的 dbern／dbin，prob 就是元素（`is_prob_identity()`）。

其他改動：

- 動態子宣告：一列讀到好幾個元素時，`index_elem()` 在目前的值上求索引（`p[item, cls[person]]`），`child_at()` 在每次用到時重算。`child_normal_part()`、`child_gamma_part()`、`block_logtarget()`、`is_affine()` 等都先呼叫它。
- `eval_decl()` 把多維索引 `x[i, j]` 改寫成 `x[cbind(i, j)]`（`matrix_index()`），向量化求值才會逐列配對。原本 2D 索引其實會算錯（變成外積），只是之前的測試模型都沒有 2D 索引。
- `R/model.R`：dbern／dbin 沒有連結時新增族 `prob`。dcat、dcatlogit、ddirch 的對數密度與抽樣（`vec_decl_loglik()`、`vec_decl_simulate()`）。`cm$def_elems` 給向量值宣告寫回用。
- ECM：`cm$latent$sum`（`|> enumerate()`）的變數當積分變數，節點是每個值，先驗權重 `latent_log_prior()` 每次重算。類別變數的先驗宣告也算進加權的子宣告（`setup$weighted_decls`），所以 w、pa 的 CM 步拿得到期望人數。輸出 `fit$posterior`（人 × 類）。
- `jitter_values()` 不擾動離散變數和 Dirichlet，兩邊有界的變數改在 logit 尺度上擾動。`random_point()` 同樣處理。

測試：`test-discrete.R`（規劃、常數差、LCA 和手寫 EM、GMM 和手寫 EM、MAP 單調、二元屬性 ECM 的解析解、未積分時的錯誤、GMM Gibbs 回復、Geweke）。全部 33 項 0 失敗，含 Geweke。

### 多變量常態區塊（2026-12-21）

新檔 `R/mvn.R`。

- `mvnormal`：dmnorm 先驗。`mvn_children()` 找出每列讀的單位（人），`mvn_coef()` 數值求 c0 與 c（列 × D），`is_mvn_affine()` 檢查。Gibbs 的 `mvn_draw()` 每個單位做一次 Cholesky（R 迴圈）。
- `invwishart`、`wishart`：`plan_mat_block()`。jaba.ir 把 `multi_normal(prec = P)` 寫成 `dmnorm(cov = inverse(P))`，所以比對的是子宣告隱含的精確度矩陣。
- `R/model.R`：`cm$row_elems`（向量值宣告每列的元素），dmnorm、dinvwish、dwish 的密度、抽樣與起始值。
- ECM：`multi_normal() |> quadrature()` 用乘積 Gauss–Hermite（`set_node()` 把每個人設成同一個節點向量），先驗平均與共變數的式子不能讀估計的變數（直接看式子，因為 `jitter_values()` 不擾動矩陣）。`cm_mvnormal()`、`cm_mat()` 給沒有積分的情況。`n_nodes` 預設改成 NULL（一維 21、二維 9、三維以上 5）。`setup$nodes` 一律是節點 × 維度的矩陣。
- 測試 `test-mvn.R`：規劃（含交叉負荷）、非線性讀取時的錯誤、常數差、Gibbs CFA 回復、二維 ECM 的 optim 檢查、估計共變數時的錯誤、CFA 的 MAP 單調、Geweke。全部 41 項、113 個期望，0 失敗。

### ECM 估因素共變數（2026-12-21）

- 格點固定，節點的先驗權重改成先驗密度除以格點的基準密度（`setup$prior_varies`，和離散列舉同一個機制，`latent_log_prior()`）。先驗宣告加進 `weighted_decls`，`cm_mat()` 用 `expected_parts()` 取節點權重下的 S 與 n。
- 適應式積分 `adapt_setup()`：用多變量常態區塊的條件分配迭代找每個人的條件眾數（logit 用 PG 期望），曲率用真正的 Hessian（logit 是 size p (1 − p)），格點放成 mu_i + A_i z，`setup$node_array` 是人 × 節點 × 維度。`cond_ecm(adaptive = NULL)` 在共變數要估時自動打開，`fit$phases` 記錄每個階段。
- `cond_check_ecm()` 的邊界判斷加上共變數矩陣（最小特徵值）。
- 對照書：McLachlan 與 Krishnan（2008）*The EM Algorithm and Extensions* 第 5 章（pdf2md 已轉）。5.2 的 ECM 定義與 space-filling 條件、5.3 多循環 ECM、5.7 ECME、5.11 因素分析的 EM 與 ECME、5.15 PX-EM。
- 測試：`test-mvn.R` 加上和 lavaan 比對（`lavaan` 放進 Suggests）與二維 logit 估 Phi。全部 42 項、125 個期望，0 失敗。

### 成長曲線與 SEM（2026-12-21）

- 潛在迴歸（`eta2 ~ normal(beta * eta1, ...)`）用既有的常態與逆 Gamma 區塊就能規劃，不用改程式。
- 新：常態區塊的 multi_normal 子宣告（`plan_block()` 先找 `mvn_mean_children()`，`child_maps(skip =)` 跳過它們）。`mvn_mean_coef()` 求平均的 c0 與 C（列 × D × 元素），`is_mvn_mean_affine()` 檢查，`mvn_mean_part()` 給 Q 與 num。`normal_conditional()` 經 `add_mvn_mean_parts()` 回傳完整的 `part$Q`，`normal_draw()` 用 Cholesky 聯合抽樣。
- ECM：`cm_normal()` 遇到 `part$Q` 就解 Q x = num。子宣告是積分變數的先驗時，用 `latent_posterior_mean()` 的 E[b_i]。
- 引擎 B：`cond_check_conditionals()` 預設改在 `jitter_values()` 的值上檢查。原本在起始值上檢查時，SEM 的潛在變數全是 0，beta 的子宣告貢獻剛好是 0，等於只驗了先驗。聯合常態區塊用 `joint_normal_spread()`。
- 測試 `test-sem.R`：規劃、錯誤訊息、常數差、成長曲線 ECM 對 lavaan `growth()`、Gibbs 對 lavaan `sem()` 的 beta、Geweke。全部 48 項、142 個期望，0 失敗。
- Geweke 模型的先驗要讓四階動差存在（逆 Wishart df > p + 7，逆 Gamma shape > 4），否則二次動差的 z 檢定不成立。
- Geweke 的教訓：`mu ~ normal(0, 10)`、N = 4 時 E[mu²] 鏈上 24、前向 100（z = −15.7）。直接重複抽 mu 的條件分配和精確值一致（平均與共變數都對），先驗改成 sd 1 後通過，所以是集中參數化的混合問題，不是抽樣器錯。測試改用單位尺度的先驗。`sim_*()` 會重設種子，Geweke 要先建模型再設種子。

### ECM 聯合積分（2026-12-21）

- `joint_latent_setup()`：好幾個 `quadrature()` 變數（或一維常態先驗不是常數，`constant_normal_prior()`）走這條路。每個變數的元素對到人（`parts`、`unit_of`），每個讀到它們的宣告每列對到一個人（`row_unit`），讀兩個變數時人不同就停。先驗宣告放 `prior_list`（`latent_log_prior()` 加總），其他放 `latent_children`。`setup$joint = TRUE` 時 `set_node()`、`latent_elem()`、`latent_log_prior()` 走新分支，CM 步不用改。
- `adapt_setup_numeric()`：每個人的對數聯合密度 `unit_logjoint()` 向量化，中央差分求梯度與 Hessian（D = 2 每步 9 次求值），牛頓步每人各自減半，負 Hessian 的特徵值下限 1e-6。聯合積分一定要適應式（`adaptive = FALSE` 會停）。
- 驗證：SEM 對 lavaan `sem()`、Rasch 加 sigma 對 `lme4::glmer(nAGQ = 21)`（lme4 放進 Suggests）。
- 還沒做：DINA 的多屬性列舉（離散的聯合，同樣的 row_unit 機制可以用）、`enumerate()` 與 `quadrature()` 混用。

還沒做：非集中參數化、`lkj_corr()`（決定性中間宣告）、多變量常態搬到 C++、PX-EM 或 ECME 加速因素分析（書上說因素分析的 EM 很慢，因為遺失資訊比例大）。

還沒做：多個類別變數同時列舉（DINA 的 2^A 屬性組合）、類別變數加連續潛在變數一起積分、標籤交換、混合模型的自動起始值。


### 設計原則：兩套引擎（使用者決定，2026-12-21）

- 引擎 A：從 jaba.ir 的 IR 轉譯，配對出每個區塊的 Gibbs 或 EM（ECM）更新。目前是 `cond_plan()`、`cond_gibbs()`、`cond_ecm()`，之後加 `cond_code()`。
- 引擎 B：檢驗推導出來的式子對不對，而且不重用引擎 A 的推導（直接從宣告算）。目前的雛形是 `cond_check_conditionals()`、`cond_geweke()`、`cond_check_ecm()`。
- 每加一種區塊，引擎 B 都要能檢查它。新的區塊沒有引擎 B 的檢查，就不算完成。
- 範圍（使用者決定，2026-12-21）：只做 ECM、Gibbs、Gibbs-within-MH，加上工程上的效能與記憶體優化。不做 MCEM、MH-RM、stochastic EM、變分 EM、PPMC、Bayes factor。標準誤只做 ECM 解之後的資訊矩陣。
- jaba.ir 需要調整時可以改（使用者授權）：在 feat/ 分支上改、補測試、只 commit 不 push。

### 變異數共軛（精確度加 Gamma 先驗）

新的更新類型 `gamma`。規劃器（R/plan.R 的 `is_precision_linear()`）用數值檢查：先驗是沒有截斷的 dgamma，每個子宣告都是常態或對數常態，平均不含這個區塊，精確度 `1 / sd^2 = c * x`。Gibbs 用 `gamma_draw()`（R 的 `rgamma`），排在常態區塊之後。ECM 用 `cm_gamma()`，取期望目標的精確眾數。`cond_check_conditionals()` 也檢查 Gamma 區塊。

原本 jaba.ir 的 DSL 只有 `gamma`，沒有 `inv_gamma`。後來在 jaba.ir 補了 `inv_gamma(alpha, beta)`（Stan 的參數化），jaba.cond 也加了對應的變異數區塊 `invgamma`（見下一節）。

### 逆 Gamma 變異數區塊（2026-12-21）

- jaba.ir：分支 `feat/inv-gamma`，從 `origin/dev/2026-12-21`（0.4.0）切出，版本改成 0.4.1，worktree 在 `../jaba.ir-inv-gamma`，commit 2795066（本機，沒有 push）。`inv_gamma(alpha, beta)` 翻成 IR 的 `dinvgamma(shape = alpha, rate = 1 / beta)`（jaba 的 `vec_dist$dinvgamma` 密度裡的尺度是 1 / rate）。`jaba_to_stan()` 寫成 `inv_gamma(alpha, beta)`，`jaba_to_pymc()` 寫成 `pm.InverseGamma`，下界都是 0。新測試 `test-inv-gamma.R`，全部 40 項通過（略過 golden 一項）。
- jaba.cond：`is_precision_linear()` 改成 `is_scale_linear(cm, v, child, power)`，power = -2 是精確度，2 是變異數。Gibbs、ECM 與常數差檢查共用 Gamma 的程式，只在最後取倒數。`R/model.R` 加了 dinvgamma 的密度、CDF、亂數。新測試 `test-invgamma.R`（`model_var`、`model_var_q`），jaba.ir 沒有 `inv_gamma()` 時自動略過。
- 檢查：同一份資料寫成變異數和寫成精確度，ML 解互為倒數，目標值相同。Geweke 通過。全部 23 項測試 0 失敗。

測試：helper-models.R 新增 `model_prec`（每題反應時間精確度 tau，加上 beta 的階層精確度 phi）和 `model_prec_q`（theta 積分）。全部測試通過，含 Geweke（`model_prec` 的最大 |z| 是 1.85）。

### 心理計量 PG 應用的模型（使用者要求之後都納入）

| 文獻 | 模型 | 需要的區塊 |
|---|---|---|
| Jiang 與 Templin（2019），Psychometrika | PG 的 IRT | 現有的區塊已經能跑 |
| Zhang、Zhang 與 Lu（2022） | GRM | 有序反應區塊（PG(2) 加截斷常態閾值，pgladder 的 GRM 分支） |
| Fu 與 Lu（2023） | 多維 GRM | 有序反應區塊加多變量常態區塊 |
| Jimenez、Balamuta 與 Culpepper（2023），BJMSP | 探索式 CDM | 離散類別區塊（和 LCA 共用） |
| Wang 等人（2026），JEBS | DINA 的 PG 變分貝氏 | 離散類別區塊。變分貝氏是另一種估計法，先當比對參考 |
| Zhou、Tang 與 Zhang（2026），BJMSP | GRM 的 MCMC-INLA | 有序反應區塊。INLA 是另一種估計法，先當比對參考 |

變分貝氏和 MCMC-INLA 要不要做進 jaba.cond，之後再和使用者確認。



## 認知診斷（2026-12-21）

- 聯合離散區塊 `discrete_joint`（R/discrete.R 的 plan_discrete_joint、joint_discrete_logtarget、discrete_joint_draw）。引擎 B：discrete_joint_spread 比較計畫的條件密度和整個模型的聯合密度，每個剖面差一個常數。
- ECM：joint_latent_setup 接受離散維度，格點是 GH 節點與離散值的乘積。有離散維度時不做適應式積分，fixed_joint_nodes 把連續部分放在起始值的先驗上。
- cond_model：inline_determ（確定性宣告代入）、switch_links 與 check_switches（依類別切換的連結）、cond_fun_env（.jc_slice、.jc_rowreduce）。matrix_index 遇到切片改寫成 .jc_slice。
- 注意：DINA 的 guess 與 slip 從 0 起跑是固定點（兩群分不開），起始值要打破對稱，測試用 dina_init()。
- 注意：ML 解常落在邊界（某題 guess 趨近 0），ECM 收斂會很慢。GDINA 預設的收斂標準會太早停，比對時要用 control = list(conv.crit = 1e-9)。


## 效能（2026-12-21）

- R/nodes.R：node_stack（積分變數在所有節點上的值，ecm_run 開始時算一次放進 setup$stacked）、stack_expr、eval_decl_nodes、decl_loglik_nodes、child_normal_part_nodes。node_loglik、latent_log_prior（joint）、cm_normal 先走這條路，回傳 NULL 時退回逐節點迴圈。cm_beta、cm_gamma、expected_block_target 還是逐節點。
- eval_env：資料放在 cm$input_env，求值時只把參數值放進子環境（不再每次複製資料）。
- .jc_rowreduce 以讀到的變數值為鍵快取（identical 比對，每個呼叫點最多 32 筆）。
- 宣告圖 cm$graph（build_graph、cond_graph）。ECM 與 Gibbs 的區塊更新原本就只算馬可夫毯（先驗宣告加子宣告），沒有再改。
- 沒做的：版本號快取（改值的路徑太多，漏一處就會給錯值，用值比對較安全）、C++ 節點核心（剩下的時間是 120 萬元素的向量算術，C++ 估計只再快 2 到 3 倍）。
- 邊界 ML：每次迭代重複 CM 步（精確化）沒有用，根源是邊界。drifting_elements 偵測，建議 MAP。

- C++ 核心（src/nodes.cpp）：.pg_normal_nodes、.logit_loglik_nodes。注意 devtools::load_all() 用 -O0 編譯，量速度要用 R CMD INSTALL 裝到暫存 library。
- eval_decl_nodes 的重複索引快取在 setup$stack_cache（環境，ecm_run 開始時建）。
- bounds（apply_bounds、jump_to_bounds、elements_at_bounds）。cond_check_ecm 把停在範圍上的元素（無界尺度 ±Inf）固定，只檢查其他元素。
- newton_on_drift：漂移子空間的數值牛頓方向加步長加倍線搜尋，接在 jump_to_bounds 之後（同一個每 25 次的掛點），只接受上升。fit$toward_boundary 記錄被它推動過的元素。
- 還沒做：用 log(Δℓ) 對 log k 的斜率判斷冪律收斂的停止規則（見 lab-log/survey_em_boundary.md）。
- 多類別題目：R/ordinal.R（ordinal_logp、eval_decl_mat、ordinal_loglik_nodes、cat_loglik_nodes）、src/nodes.cpp 的 .ordinal_loglik_nodes。單位區塊：plan_unit_block、unit_logtarget（plan.R）、mh_unit_step（gibbs.R）、expected_unit_target、cm_newton_unit（ecm.R）。fix()／ordered()：model.R 的 enforce_fixed、start_ordered、order_penalty；cond_simulate 會排序 ordered 變數。
- 積分變數只要先驗是常態就能用 quadrature()，Gibbs 的更新是 MH 也可以。
- 模型盤點：lab-log/inventory_tppcm_kits_birt.md。下一批可搬：birtRcpp 的 null／latreg／latent／cross（反應時間聯合模型，有 ECM logLik 參考值）、testlet、二維 MIRT 加 RT、LNIRT。
- 個人分數：R/scores.R 的 cond_scores()（wle、jeffreys、map、eap），只支援一個一維 quadrature() 變數。
- CML：R/cml.R（cml_setup、cml_step、cml_mode），src/nodes.cpp 的 .cml_loglik。cond_model(cml = "theta") 之後，cond_plan 把題目參數合成 ".cml" 區塊，cond_ecm 改走 cml_mode，cond_gibbs 走 cml_step。
- 測試輔助 expect_close(x, y, tol) 是絕對誤差。testthat 3e 的 expect_equal 不吃 scale。
- C++：抽樣器與分配核心在 ../libjaba（header-only，inst/include/libjaba/）。jaba.cond 的 src/blocks.cpp、nodes.cpp include 它，後端 libjaba::RBackend。src/rng.cpp、rng.h 已刪除。安裝 jaba.cond 前要先裝 libjaba（暫存 lib040 已有）。
- 基準：bench/bench.R、bench/run.sh，結果在 lab-log/bench_2026-12-21.tsv。安裝前刪 src/*.o。
