# 算 nimble 對 helper-ir-cases.R 例子的結果，存成 nimble_reference.rds（測試只讀檔，不需要 nimble）。
# 從套件根目錄執行：Rscript bench/golden/make_nimble_reference.R
# 需要 nimble（只在這裡用）。參數名稱用 jaba 標準化後的名稱（ir_dist_args），向 nimble 的 getParam 取值
suppressMessages(pkgload::load_all(".", quiet = TRUE))
suppressMessages(library(nimble))
source("tests/testthat/helper-ir-cases.R")

ir_reference <- function(cs) {
  m <- suppressMessages(nimble::nimbleModel(cs$code, constants = cs$constants, data = cs$data, inits = cs$inits,
    check = FALSE, calculate = FALSE))
  suppressMessages(m$calculate())
  ir <- bugs_ir(cs$code, c(cs$data, cs$constants))
  stoch <- Filter(\(d) d$kind != "det", ir$decls)
  params <- list()
  for (d in stoch) {
    nodes <- ir_node_names(d)
    for (nd in nodes) {
      p_names <- names(ir_dist_args(d))
      params[[nd]] <- vapply(p_names, \(p) as.numeric(m$getParam(nd, p)), numeric(1))
    }
  }
  stoch_nodes <- as.character(m$getNodeNames(stochOnly = TRUE, includeData = TRUE))
  mp <- m$modelDef$maps
  list(
    stoch = stoch_nodes,
    det = as.character(m$getNodeNames(determOnly = TRUE)),
    data = as.character(m$getNodeNames(dataOnly = TRUE)),
    graph = list(node_name = mp$graphID_2_nodeName, from = mp$edgesFrom, to = mp$edgesTo),
    dist = stats::setNames(vapply(stoch_nodes, \(nd) m$getDistribution(nd), character(1)), stoch_nodes),
    params = params,
    values = lapply(stats::setNames(m$getVarNames(), m$getVarNames()), \(v) m[[v]])
  )
}

density_reference <- function(cs) {
  m <- suppressMessages(nimble::nimbleModel(cs$code, data = cs$data, inits = cs$inits, check = FALSE))
  m$calculate()
}

ref <- list(
  nimble_version = as.character(utils::packageVersion("nimble")),
  ir = lapply(ir_cases(), ir_reference),
  density = vapply(density_cases(), density_reference, numeric(1))
)
saveRDS(ref, "tests/testthat/testdata/nimble_reference.rds")
cat("saved", length(ref$ir), "IR cases and", length(ref$density), "density cases (nimble", ref$nimble_version, ")\n")
