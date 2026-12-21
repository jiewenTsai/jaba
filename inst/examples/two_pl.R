# 2PL：同一份 jaba_model() 跑 Gibbs、ECM 和三種檢查
library(jaba.ir)
library(jaba.cond)

set.seed(1)
n_person <- 300
n_item <- 6
theta_true <- rnorm(n_person)
a_true <- runif(n_item, 0.7, 1.6)
b_true <- rnorm(n_item)
person <- rep(seq_len(n_person), times = n_item)
item <- rep(seq_len(n_item), each = n_person)
eta <- a_true[item] * (theta_true[person] - b_true[item])
y <- rbinom(n_person * n_item, 1, plogis(eta))
data <- list(y = y, person = person, item = item, N = n_person, J = n_item)

model <- jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})

cm <- cond_model(model, data)
plan <- cond_plan(cm)
print(plan)

spread <- cond_check_conditionals(cm, plan)
print(spread)

fit_gibbs <- cond_gibbs(cm, plan, n_iter = 2000, n_burn = 1000)
posterior_mean <- colMeans(fit_gibbs$draws)

fit_ecm <- cond_ecm(cm, plan, prior = "ml")
print(fit_ecm)
print(unlist(cond_check_ecm(fit_ecm)))

comparison <- data.frame(
  a_true = a_true,
  a_gibbs = posterior_mean[sprintf("a[%d]", seq_len(n_item))],
  a_ml = fit_ecm$values$a,
  b_true = b_true,
  b_gibbs = posterior_mean[sprintf("b[%d]", seq_len(n_item))],
  b_ml = fit_ecm$values$b
)
print(round(comparison, 2))
