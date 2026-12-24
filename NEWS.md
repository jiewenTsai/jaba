# jaba 0.10.0

- A vignette, `vignette("jaba")`: one 2PL model fitted by ECM and by Gibbs sampling, the steps of the fit, a callback
  and the standard methods.
- `cond_ecm()` fits have the standard methods: `coef()`, `vcov()`, `confint()`, `logLik()`, `nobs()`, `AIC()`,
  `BIC()` and `summary()`. With `prior = "ml"` `logLik()` is the marginal log-likelihood with `df` the number of
  free parameters. With `prior = "map"` it is the log-likelihood at the posterior mode and `df` is `NA`, so `AIC()`
  and `BIC()` are `NA`.
- `cond_gibbs()` returns a `jaba_cond_gibbs` object (still a list). `print()` and `summary()` give posterior
  means, standard deviations, quantiles, the effective sample size (Geyer's initial monotone sequence) and the
  split R-hat of the one chain. `coef()`, `vcov()` and `as.matrix()` work on it.
- `cond_gibbs(chains = )` runs several chains, one after another. `summary()` then splits every chain in two and
  gives the R-hat over all halves (equal to `posterior::rhat_basic(split = TRUE)`), and sums the effective sample
  sizes. `init` can be a list with one set of starting values per chain. A 2-class LCA started from swapped
  labels: R-hat 1.002 from one chain, 8.974 from two.
- `cond_ecm()` warns when a mixture ends with identical classes (every unit has the same class probabilities).
  That is the symmetric point where ECM stops when it starts from equal classes; it used to be reported as
  converged with no message. `print()` says so too. When only some of the classes coincide (two of three, say) it
  names them. Classes that the model cannot tell apart by design are not reported.
- A Gibbs sweep is faster with the same draws, bit for bit. One thread, time per sweep: 2PL with 200 persons and 10
  items 1.75 times faster, 2000 persons and 20 items 1.18 times, a normal hierarchy 1.62 times, a 2-class LCA 1.66
  times. The group moves evaluate the arguments of the priors once per move, and rewritten expressions are kept.
- Printing a `cond_model()` object shows its variables and graph; it used to print the whole list with the data.
- `?cond_model`, `?cond_ecm` and `?cond_gibbs` have examples.
- The help pages are now rendered from markdown (`code` and links were shown as typed before).
- The package is renamed from jaba.cond to jaba. Load it with `library(jaba)`. The functions and the classes
  keep their names (`cond_model()`, `cond_gibbs()`, `cond_ecm()`, class `jaba_cond`). Messages start with
  `jaba:`, and the options are `jaba.memory_limit_gb`, `jaba.rng` and `jaba.collapse_da` (they were
  `jaba.cond.memory_limit_gb`, ...).
- The version jumps from 0.4.0 to 0.10.0. The package that was called jaba (the RTMB engine, last version
  0.9.3) is now jaba.rtmb, and a requirement such as `jaba (>= 0.10.0)` has to tell the two apart.
- `cond_mermaid()`, `cond_dot()` and `plot()` draw a model as Mermaid text, Graphviz DOT text or a base R plot.

# jaba 0.3.0

這一版以 jaba.cond 的名稱釋出。

下面的 `cond_code()`、`cond_messages()`、`cond_rules()` 現在放在 jaba.code 套件，用法相同。

- **寫出可以跑的程式**：`cond_code(cm, "gibbs")` 或 `cond_code(cm, "ecm")` 把一個模型的 Gibbs 抽樣器或 ECM 寫成純 R 的程式（含 Metropolis 區塊），可以讀、可以改、可以直接跑。`file =` 存成檔案。
- **訊息圖**：`cond_messages(cm)` 給出模型的訊息圖，Gibbs 與 ECM 的程式都從同一組訊息寫出來。圖可以改：`set_message()`、`add_message()`、`drop_message()` 改訊息，`change_node()`、`add_node()` 改節點。改過的圖交給 `cond_code(g)`、`cond_gibbs(g)`、`cond_ecm(g)`。
- **用規則定義演算法**：`cond_rules(g, "gibbs" | "em" | "ecm" | "marginal")` 把演算法寫成圖上每個節點一條規則（抽、取眾數、加總掉）。`set_rule()` 改一個節點的規則，`set_order()` 改順序，`cond_fit(r)` 執行。沒改過的圖配內建規則就交給引擎跑。
- **邊際抽樣的 Gibbs 重寫**：`cond_gibbs(collapse = TRUE)` 每輪從三種動作挑一種：整組的獨立提議（常態近似混 t 分配）、隨機漫步、格點上的資料擴充掃描。掃描讓鏈走得進漏斗形的尾巴（斜率接近 0 的題目的難度）。結果多了 `moves`、`accept_rw`、`accept_da`、`proposal`，可以給 `init`。`cond_check_grid()` 檢查格點夠不夠細。
  - 格點跟著參數走的模型（能力的標準差或共變異數要估、多個積分變數）：每算一次邊際概似就依那組參數重放格點。這類模型不做掃描，改用沿單一參數的切片抽樣補尾巴。每輪比不用 `collapse` 慢 10 到 30 倍。
  - 起點不在眾數時會自己處理：鞍點（NRM）沿往上彎的方向離開，鏡像的眾數取斜率為正的那邊；ECM 把參數放在界上時照樣抽。
  - 階層先驗套在參數區塊上（`b ~ normal(0, sg)`）、尺度被 ECM 送到 0 時會報錯，請改用 `collapse = FALSE`。
- **ECM 離開鞍點**：`cond_ecm(saddle = TRUE)`（預設）。對稱的起點（NRM 的斜率、高階 DINA 的高階斜率從 0 出發）會讓 ECM 停在鞍點卻回報收斂。現在停下來後檢查曲率，是鞍點就走出去再跑，`left_saddle` 記離開幾次。適應式格點、bifactor、參數在界上時不檢查。

# jaba 0.2.0

這一版以 jaba.cond 的名稱釋出。

- **自訂分配**：`cond_distribution("gumbel", c("mu", "beta"), logd = function(x, mu, beta) ...)` 登記之後，模型裡可以寫 `y ~ gumbel(m[g], s, observed = TRUE)` 或 `b ~ gumbel(0, 1, dim = J)`。只收每列一個數、引數都是純量的分配。套件不知道它的形式，所以相關的參數在 Gibbs 用 MH，在 ECM 用數值牛頓法。需要 jaba.ir 的 feat/inv-gamma 分支。
- **邊際抽樣的 Gibbs**：`cond_gibbs(collapse = TRUE)`。能力用和 ECM 相同的格點消去，後驗相同的人合併成一類，參數直接從邊際後驗抽（collapsed Gibbs）。抽的是 `cond_ecm(prior = "map")` 求眾數的那個後驗。先跑 ECM，再算眾數的曲率，之後每次從常態近似一次提議全部參數（MH），只算一次邊際概似，成本看類數，不看人數。每個人的能力回傳事後平均與標準差（`eap`、`psd`）。需要一個 `quadrature()` 變數，參數區塊的元素要彼此獨立。預設關閉。
- **步驟、ctx 與回呼**：`cond_setup()`、`set_step()`、`add_step()`、`cond_fit()`、`cond_callback()`，仿 luz（見上面）。Gibbs 的一次掃描與 ECM 的一輪改成一串有名字的步驟，內建的抽樣與估計結果不變。
- **修正**：ECM 遇到某些節點上機率在數值上是 0 或 1 的式子（例如把互補 log-log 連結寫成 `1 - exp(-exp(eta))`），權重 0 乘上 −Inf 變成 NaN，CM 步不動卻回報收斂。現在這些節點不計入；期望值算不出來時會警告。
- **仿射快速路徑**：線性預測式對積分變數是仿射時，E 步與 CM 步在 C++ 裡展開節點（`R/affine.R`、`src/nodes.cpp`），多類別模型快 3 到 4 倍，二元與常態模型快 2 到 3 倍。
- **多緒**：`cond_threads(n)`。ECM 的核心用 RcppParallel，結果和執行緒數無關。`cond_gibbs(rng = "stream")` 讓 PG 與 probit 擴充變數平行抽，每 4096 列一條 xoshiro256++ 亂數流，種子由 `set.seed()` 決定。
- **概似與梯度一次算完**：PCM、GPCM、TPPCM、NRM 與 GRM（logit、probit）的 Newton 提議（Gibbs）與牛頓 CM 步（ECM），值、梯度、Hessian 走過資料一次就算好（`.score_by`、`.affine_score`），不用逐方向差分。二元與常態模型照舊。
- **多群組的多類別模型**：`theta ~ normal(mu[g], sqrt(s2[g])) |> quadrature()` 現在也能配 `partial_credit()`。適應式格點在事後分配移動太遠時會自動更換。沒給 `init` 時，`cond_ecm()` 用 `cond_start()` 從條件概似得到起始難度。
- **位置的參數擴展**：能力先驗的平均用 `fix()` 固定一個元素時（參照組），ML 先放開它收斂，再平移回來，概似不變。少了這一步，EM 沿整體平移的方向每步只走一點點。
- **多群組的 Gibbs 移動**：整體平移會帶著各群的平均走。和其他群連結弱的群，連同主要由它們作答的題目一起移動，方向在燒入期由作答資訊算出。
- **標準誤**：`cond_se(fit)`，ECM 的 ML 或 MAP 用觀察資訊（數值 Hessian）加 delta 法。`method = "xpd"` 是分數外積。不可識別的元素給 NA。Gibbs 用事後標準差，不需要這個。
- **貝氏 lasso**：`b ~ double_exponential(0, s)`（要 jaba.ir 0.4.2）。ECM 是軟門檻，Gibbs 是 Park 與 Casella 的尺度混合。
- **尖峰與厚板**：`gam ~ bernoulli(pi)` 與 `lam ~ normal(0, sqrt(gam * v1 + (1 - gam) * v0))` 是 SSVS。`gam` 加 `|> enumerate()` 是 EMVS，要從好的起始值（例如 ML）開始，不然會停在全部是尖峰的局部極大。
- **bifactor**：一般因素 `g ~ normal(0, 1, dim = N) |> quadrature()` 加特定因素 `s ~ normal(0, 1, dim = c(N, S)) |> quadrature()` 自動做維度縮減，每人的成本是 S Q^2。
- **Stroud 7**：`cond_ecm(n_nodes = "stroud7")` 給 3 到 6 維的 multi_normal，3 維 27 點。不做適應時偏粗，不是預設。
- **多維 GRM**：multi_normal 的非共軛子宣告（次序反應）在 Gibbs 改用逐單位 MH。
- **探索式 CDM**：二元、加法主效果的 SSVS 版（見 `tests/testthat/test-ecdm.R`）。
- **廣義 EM**：沒有封閉解的 CM 步（次序與名義題目的參數）預設只走一步牛頓（`cond_ecm(cm_steps = 1)`）。PCM、GPCM、GRM、TPPCM 快 7 到 13 倍，收斂到同一個解。
- **觀測資料檢查**：`cond_model()` 擋下超出定義域的觀測值（bernoulli 的 2、poisson 的負數或小數、NA）。截斷常數在兩尾不再下溢。
- **記憶體保護**：ECM 建格點前估計主要陣列大小，超過實體記憶體一半就報錯。`options(jaba.memory_limit_gb = )` 可改，`Inf` 關掉。
- **Gibbs 的 MH 提議**：`cond_gibbs(mh = "newton")`（預設）把共用單位的區塊（一題的 `a` 與 `cc`）合成一組，用燒入期學到的曲率一次提議整組。每 5 次掃描有一次改用隨機漫步。`mh = "rw"` 回到逐元素隨機漫步。
- **群移動**：`cond_gibbs(moves = TRUE)`（預設）自動找出讓概似不變的平移、縮放與剪切（`theta + d` 配切點 `+ a d`，`theta * k` 配 `a / k`，`zeta + d theta` 配 `rho - d`），沿著軌道用切片抽樣。`cond_check_mixing()` 用完整的對數聯合密度檢查這兩種步驟。GRM、PCM、GPCM、NRM、TPPCM 的 ESS／秒明顯提高（數字見 lab-log E43）。共軛的 2PL 只提高一點（每秒 55 → 64）。
- **式子的 C++ 求值**（`R/expr.R`、`src/expr.cpp`）：宣告的式子第一次用到時編譯，索引只算一次，之後求值、算概似、加總在一個多緒的 C++ 迴圈做完。每個式子先抽幾列和逐列求值比對，不一致就改走逐列求值。經過類別變數的索引與不認得的函數照舊走 R。Gibbs（N = 1000，J = 8，3000 次掃描，4 執行緒）：GRM 37.8 → 10.0 秒，TPPCM 48.7 → 13.0，NRM 222.8 → 10.4，2PL（J = 10）12.2 → 4.9。
- **亂數**：`cond_gibbs(rng = "stream")` 成為預設，PG 與 probit 擴充變數多緒抽，結果和執行緒數無關。`rng = "r"` 用 R 的亂數，單緒。
- **修正**：`X %*% b` 與 `inprod()` 以前把所有列加總成一個數，平均是錯的。
- **聯合 CM 步**：同一題的斜率與截距走一步聯合牛頓。NRM 的 ML 從 5.9 秒降到 1.1 秒（N = 1000，J = 8），和 TPPCM 同速。
- **非對稱 Laplace**：`asymmetric_laplace()` 的概似在 Gibbs 用常態混合（Kozumi 與 Kobayashi，2011），平均的區塊是共軛的。ECM 會警告：密度有折點，積分不準。
- **測過的 RT 與其他模型**（`tests/testthat/test-rt.R`）：聯合 RT-IRT（null、latreg、cross）、testlet、條件相依、右設限、MNLFA、rank-1 TPPCM、LNIRT。右設限寫成 `one ~ bernoulli(probit = (mu - lim) / s)`，rank-1 寫成 `disc = al[item] * g[1:L]`。
- **多變量常態抽樣**：`mvn_draw` 改用 libjaba 的 `rmvn_prec`，一次呼叫抽所有單位，抽樣和舊版相同，CFA 的 Gibbs 快 4.6 倍。
