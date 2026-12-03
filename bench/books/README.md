# 六本書與論文的例子寫成 jaba（2026-12-04）

`bayes_books_rtmb/` 的 28 個例子（BUGS Book、Depaoli 2021、Kaplan 2024、Kruschke DBDA2、Statistical Rethinking 2e、Wang–Ryan–Faraway 的 INLA 書，以及 irt_extra 的論文 IRT 模式）用 jaba 的 BUGS 寫法重寫，和同一例子的 RTMB 手寫版（ML）及書上的表格比較。資料不在這裡：腳本從 `bayes_books_rtmb/data/` 讀。

- 每個例子：`<書>/<例子>.R`（腳本）與 `<例子>.csv`（`jaba_ml`、`rtmb_ml`、`diff`、`book_value`、`book_sd`、`diff_in_book_sd`；部分有 ELGM 欄位）。
- 寫法規範：`BRIEF.md`。執行：`run_r.sh`（排隊、記憶體上限 20 GB）。
- `compare_v1_v2.R`：修正 jaba 前後的比較。

## 結果（jaba 修正後，簡易介面）

| 例子 | 對 RTMB ML | 備註 |
|---|---|---|
| bugs/b06_ordinal | 一致（參數差 5e−6） | 序位 logit + 捐贈者截距 |
| bugs/b10_salm | 一致（8e−8） | 修正前不給 inits 會失敗 |
| bugs/b10_seeds | 一致（3e−7） | ELGM k = 5 和 RTMB 一致 |
| bugs/b10_surgical | full11、full12 一致；tenth12 中心化寫法在變異成分邊界有差 | 非中心化寫法一致 |
| inla_book/i02_iid_binary | 可辨識的量一致 | σ 本身無法辨識 |
| inla_book/i05_nitrofen | 一致（6e−7） | |
| inla_book/i05_ohio | 一致（5e−4；修正前 0.017） | 自動加倍求積點 |
| inla_book/i05_ohio_ar1 | 進階引數＋起始值才一致 | 每人 4 維 AR(1)，簡易介面只能 Laplace |
| depaoli/d03_bsem_crossload | 一致（9e−7） | 解析 MVN 寫法 |
| depaoli/d05_approx_mi | 一致（3e−6） | |
| depaoli/d07_cfa_3level_cat | **未解決**：SR(學生)＋Laplace(學校、國家) 的目標函數 NaN | 全 Laplace 版和 RTMB all-Laplace 一致 |
| depaoli/d10_lgmm | 一致（5e−5） | 要給起始值 |
| kaplan/kp07_multilevel | 一致（2e−3，−logLik 1e−7） | |
| kaplan/kp07_pisa_grm_school | −logLik 26064.25，等於 RTMB LE-MML（修正前 +73） | 之後 summary() 在 20 GB 上限下崩潰 |
| kaplan/kp08_cfa_grm | 常態 CFA 一致；二維 GRM 在 20 GB 上限下 bad_alloc | 修正前（10 點）−logLik 差 0.55 |
| kaplan/kp08_lca | 一致（3e−6） | |
| kruschke/k09_baseball | 一致（7e−6；修正前 −ll 差 0.205） | θ 改由求積處理 |
| kruschke/k09_therapeutic_touch | 一致 | |
| kruschke/k17_hier_regression | 一致（修正前 t 版不給 inits 停在錯的解） | |
| kruschke/k23_ordinal | 一致（給有序切點 inits） | |
| kruschke/k24_poisson | 一致，等於 RTMB LE-MML（修正前等於全 Laplace） | |
| irt_extra/x01_verbagg_crossed | 一致（對全 Laplace／glmer） | θ 用 SR 的版本見腳本 |
| irt_extra/x02_2pl_item_sweep | 一致（求積誤差 1e−3 等級） | |
| irt_extra/x03_few_raters | 一致（修正前 T(…, 0, ) 出錯） | |
| rethinking/r12_trolley | −logLik 15694.465，等於 RTMB LE-MML（修正前 +1.3） | 之後 summary() 在 20 GB 上限下崩潰 |
| rethinking/r13_chimpanzees | 一致；actor 改用求積，−ll 比 RTMB 全 Laplace 低 0.047 | |
| rethinking/r13_reedfrogs | 一致（ML、ELGM） | |
| rethinking/r14_social | dyad 效果改用二維求積，−ll 比 RTMB 全 Laplace 低 2.3 | RTMB 版認為 SR 不可行 |

## 待解決

1. 大型序位模式（每人一個 θ 用求積、學校或 story 用 Laplace）的記憶體：pisa、trolley 估計得出，但 summary() 的數值 Hessian 在 20 GB 上限下崩潰；kp08 的二維 GRM bad_alloc。RTMB 手寫版（`dbinom_robust`、累積 logit 的緊湊寫法）不會。方向：序位類別分配（`dordlogit`）直接寫成緊湊的 RTMB 程式，而不是 15 萬個 nimble 節點。
2. d07：三層類別 CFA 的 SR＋Laplace 版在起始值與 Laplace 估計值都是 NaN，原因未查明。
3. 每單位 3 維以上的相關潛在變數（AR(1)）只能用 Laplace；簡易介面會提醒。
