# Blimp UG 5.8：二元指標的 CFA（2PL IRT），(a) logit，(b) probit
source("tutorials/blimp/R/ch05/ex5_common.R")

d <- read_blimp("5.8", 1)
Ymat <- as.matrix(d[, paste0("y", 1:6)])
# jaba 0.3.0 不接受有 NA 的 dbern 資料節點（見 notes）：改成長格式，只放觀察到的反應
obs <- which(!is.na(Ymat), arr.ind = TRUE)
dat <- list(resp = Ymat[obs], person = obs[, 1], item = obs[, 2], K = nrow(obs), N = nrow(d), J = 6)

code_a <- nimbleCode({
  for (i in 1:N) {
    ability[i] ~ dnorm(0, sd = 1)
  }
  for (k in 1:K) {
    resp[k] ~ dbern(ilogit(icept[item[k]] + load[item[k]] * ability[person[k]]))
  }
  for (j in 1:J) {
    icept[j] ~ dnorm(0, sd = 10)
    load[j] ~ dnorm(0, sd = 10)
  }
})
code_b <- nimbleCode({
  for (i in 1:N) {
    ability[i] ~ dnorm(0, sd = 1)
  }
  for (k in 1:K) {
    resp[k] ~ dbern(phi(icept[item[k]] + load[item[k]] * ability[person[k]]))
  }
  for (j in 1:J) {
    icept[j] ~ dnorm(0, sd = 10)
    load[j] ~ dnorm(0, sd = 10)
  }
})

inits <- list(icept = rep(0, 6), load = rep(1, 6))
t0 <- tic()
fit_a <- jaba_ml(code_a, dat, latent = "ability", inits = inits)
sec_a <- tic() - t0
print(fit_a)
t0 <- tic()
fit_b <- jaba_ml(code_b, dat, latent = "ability", inits = inits)
sec_b <- tic() - t0
print(fit_b)

irt <- \(p) c(stats::setNames(p$load, sprintf("discrim%d", 1:6)),
  stats::setNames(-p$icept / p$load, sprintf("difficulty%d", 1:6)))
ml_a <- ml_table(fit_a, irt)
ml_b <- ml_table(fit_b, irt)

make_spec <- function(prefix) {
  spec <- list()
  for (j in 1:6) {
    blk <- sprintf(prefix, j)
    spec[[sprintf("icept[%d]", j)]] <- bp(blk, "Intercept", "Coefficients")
    spec[[sprintf("load[%d]", j)]] <- bp(blk, "ability", "Coefficients")
  }
  for (j in 1:6) spec[[sprintf("difficulty%d", j)]] <- bp(NULL, sprintf("difficulty%d", j), part = "GENERATED PARAMETERS")
  spec
}
# .blimp-out 依檔名排序：1 = 5.8a，2 = 5.8a.loop，3 = 5.8b，4 = 5.8b.loop
tab <- rbind(
  compare_and_write("5.8", ml_a, parse_blimp_out("5.8", 1), make_spec("logit(y%d)"), write = FALSE,
    model = "a: logit"),
  compare_and_write("5.8", ml_b, parse_blimp_out("5.8", 3), make_spec("y%d"), write = FALSE,
    model = "b: probit"))
write_compare(tab, "5.8")
write_fit_rows(list(fit_row(fit_a, "a: logit", nrow(d), sum(is.na(Ymat)), sec_a),
  fit_row(fit_b, "b: probit", nrow(d), sum(is.na(Ymat)), sec_b)), "5.8")
