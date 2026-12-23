// 條件概似（Rasch 家族）的值、梯度與資訊矩陣：多執行緒調度層（核心演算法位於 libjaba/esf.hpp）。
// [[Rcpp::depends(RcppArmadillo, RcppParallel, libjaba)]]
#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <libjaba/esf.hpp>
#include <algorithm>
#include <cstddef>
#include <vector>

namespace {

struct CmlWorker : public RcppParallel::Worker {
  const std::vector<libjaba::EsfPattern>& pat;
  const std::vector<double>& tau;  // J x (L + 1)，列優先
  const int L;
  const bool hess;
  const std::size_t offset;
  std::vector<libjaba::EsfPatternOut>& out;

  CmlWorker(const std::vector<libjaba::EsfPattern>& pat_, const std::vector<double>& tau_, int L_, bool hess_,
            std::size_t offset_, std::vector<libjaba::EsfPatternOut>& out_)
      : pat(pat_), tau(tau_), L(L_), hess(hess_), offset(offset_), out(out_) {}

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t g = begin; g < end; ++g) {
      libjaba::esf_pattern_score(pat[offset + g], tau.data(), L, hess, out[g]);
    }
  }
};

}  // namespace

// delta、m 是 J x L。回傳值、梯度（J x L）、資訊矩陣（JL x JL，索引是 i + l J，和 R 的矩陣攤平相同）
// [[Rcpp::export(.cml_score)]]
Rcpp::List cml_score(const Rcpp::NumericMatrix& delta, const Rcpp::NumericMatrix& m, const Rcpp::List& patterns,
                     const Rcpp::List& counts, bool hess) {
  const int J = delta.nrow(), L = delta.ncol(), K = L + 1;
  std::vector<double> tau(static_cast<std::size_t>(J * K), 0.0);
  double value = 0.0;
  Rcpp::NumericMatrix grad(J, L);
  for (int i = 0; i < J; ++i) {
    for (int l = 0; l < L; ++l) {
      tau[i * K + l + 1] = tau[i * K + l] + delta(i, l);
      value -= delta(i, l) * m(i, l);
      grad(i, l) = -m(i, l);
    }
  }
  std::vector<libjaba::EsfPattern> pat(patterns.size());
  for (R_xlen_t g = 0; g < patterns.size(); ++g) {
    pat[g].items = Rcpp::as<std::vector<int>>(patterns[g]);
    pat[g].n = Rcpp::as<std::vector<double>>(counts[g]);
    if (pat[g].n.size() != pat[g].items.size() * static_cast<std::size_t>(L) + 1) {
      Rcpp::stop("cml_score: counts have the wrong length");
    }
  }
  arma::mat info(hess ? J * L : 0, hess ? J * L : 0, arma::fill::zeros);
  bool ok = true;
  // 每次處理 64 個型態，再依序單緒加總：記憶體有上限，結果和執行緒數無關
  const std::size_t chunk = 64;
  std::vector<libjaba::EsfPatternOut> out(std::min(chunk, pat.size()));
  for (std::size_t from = 0; from < pat.size() && ok; from += chunk) {
    const std::size_t len = std::min(chunk, pat.size() - from);
    CmlWorker w(pat, tau, L, hess, from, out);
    RcppParallel::parallelFor(0, len, w, 1);
    for (std::size_t g = 0; g < len; ++g) {
      const libjaba::EsfPatternOut& o = out[g];
      if (!o.ok) {
        ok = false;
        break;
      }
      const std::vector<int>& it = pat[from + g].items;
      const std::size_t P = it.size() * static_cast<std::size_t>(L);
      value += o.value;
      for (std::size_t a = 0; a < P; ++a) grad(it[a / L], a % L) += o.grad[a];
      if (hess) {
        for (std::size_t a = 0; a < P; ++a) {
          double* col = info.colptr(it[a / L] + (a % L) * J);
          for (std::size_t b = 0; b < P; ++b) col[it[b / L] + (b % L) * J] += o.info[a * P + b];
        }
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("ok") = ok, Rcpp::Named("value") = value, Rcpp::Named("grad") = grad,
                            Rcpp::Named("info") = info);
}
