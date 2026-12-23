# 畫圖：模型的宣告圖（這個檔），訊息圖與規則（jaba.code 的方法）。輸出都交給 jaba.ir 的三個函數。

# 計畫裡哪些更新有閉式（直接抽或直接取眾數），哪些要 Metropolis 或牛頓步
viz_closed_updates <- c("normal", "mvnormal", "gamma", "invgamma", "wishart", "invwishart", "dirichlet", "beta",
  "discrete", "discrete_joint", "lasso", "collapse")

# 一個節點的顏色：閉式、沒有閉式、被加總掉、使用者自己的步驟
viz_node_colour <- function(kind) {
  switch(kind,
    closed = c(fill = "#E6FFFA", border = "#2C7A7B"),
    open = c(fill = "#FFF5F5", border = "#C53030"),
    summed = c(fill = "#FEFCBF", border = "#B7791F"),
    own = c(fill = "#FAF5FF", border = "#6B46C1"),
    c(fill = "#FFFFFF", border = "#4A5568"))
}

# 模型的圖資料：jaba.ir 的宣告圖，未知變數照計畫的更新方式上色
model_graph_data <- function(cm, view = c("plan", "dag", "moral"), show_determ = TRUE) {
  view <- match.arg(view)
  gd <- jaba.ir::ir_graph_data(cm, view = if (view == "plan") "dag" else view, show_determ = show_determ)
  gd$title <- sprintf("jaba.cond model (%s)", view)
  if (view != "plan") return(gd)
  plan <- tryCatch(cond_plan(cm), error = function(e) NULL)
  if (is.null(plan)) return(gd)
  nodes <- gd$nodes
  nodes$shape <- NA_character_
  nodes$fill <- NA_character_
  nodes$border <- NA_character_
  summed <- cm$latent$quadrature
  for (b in plan) {
    i <- match(b$var, nodes$id)
    if (is.na(i)) next
    kind <- if (b$var %in% summed) "summed" else if (b$update %in% viz_closed_updates) "closed" else "open"
    col <- viz_node_colour(kind)
    nodes$role[i] <- if (kind == "summed") sprintf("%s, quadrature", b$update) else b$update
    nodes$label[i] <- sprintf("%s [%s]\n%s%s", b$var, nodes$dim[i], b$update, if (kind == "summed") " (quadrature)" else "")
    nodes$shape[i] <- "ellipse"
    nodes$fill[i] <- col[["fill"]]
    nodes$border[i] <- col[["border"]]
  }
  gd$nodes <- nodes
  gd$view <- "plan"
  gd
}

#' Draw a model, its messages or the rules of an algorithm
#'
#' `cond_mermaid()` and `cond_dot()` return the graph as text, in Mermaid
#' and in Graphviz DOT syntax; `plot()` draws it with base graphics. They
#' work on
#' * a model from [cond_model()]: one node per variable, an arrow from every
#'   variable a declaration reads. With `view = "plan"` the unknown variables
#'   are labelled and coloured by how [cond_plan()] updates them: a closed
#'   form, no closed form (Metropolis in the sampler, Newton steps in ECM),
#'   or a `quadrature()` variable;
#' * the graph from `jaba.code::cond_messages()`: variable nodes and factor
#'   nodes, one edge per message, with changed, added and dropped edges
#'   marked;
#' * rules from `jaba.code::cond_rules()`: the same graph with what every
#'   node does (`draw`, `mode`, `sum out`) and its place in one pass.
#'
#' The last two need the jaba.code package.
#'
#' @param x A model, a message graph or rules.
#' @param view For a model: `"plan"` (the default), `"dag"` (the variables
#'   as declared) or `"moral"` (adds a dashed line between unknown variables
#'   that meet in one declaration).
#' @param show_determ For a model: keep the deterministic declarations as
#'   nodes.
#' @param ... `direction` (`"TD"` or `"LR"`) for `cond_mermaid()`, `rankdir`
#'   (`"TB"` or `"LR"`) for `cond_dot()`, and `main` or `engine` for `plot()`;
#'   see [jaba.ir::ir_plot()].
#' @return `cond_mermaid()` and `cond_dot()`: one string. `plot()`: the node
#'   and edge tables, invisibly.
#' @examples
#' m <- jaba.ir::jaba_model({
#'   b ~ normal(0, 1.5, dim = 2)
#'   theta ~ normal(0, 1, dim = 3) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' d <- list(y = c(0, 1, 1, 0, 1, 1), person = rep(1:3, 2), item = rep(1:2, each = 3))
#' cm <- cond_model(m, d)
#' cat(cond_mermaid(cm))
#' plot(cm, view = "moral")
#' @export
cond_mermaid <- function(x, ...) UseMethod("cond_mermaid")

#' @rdname cond_mermaid
#' @export
cond_dot <- function(x, ...) UseMethod("cond_dot")

#' @rdname cond_mermaid
#' @export
cond_mermaid.jaba_cond <- function(x, view = c("plan", "dag", "moral"), show_determ = TRUE, ...) {
  jaba.ir::ir_mermaid(model_graph_data(x, match.arg(view), show_determ), ...)
}

#' @rdname cond_mermaid
#' @export
cond_dot.jaba_cond <- function(x, view = c("plan", "dag", "moral"), show_determ = TRUE, ...) {
  jaba.ir::ir_dot(model_graph_data(x, match.arg(view), show_determ), ...)
}

#' @rdname cond_mermaid
#' @export
plot.jaba_cond <- function(x, view = c("plan", "dag", "moral"), show_determ = TRUE, ...) {
  jaba.ir::ir_plot(model_graph_data(x, match.arg(view), show_determ), ...)
}
