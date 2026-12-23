// 區塊抽樣：每個函數從一個全條件分配抽一整塊，逐元素獨立。
// 設計和 birtRcpp 的 src/blocks_r.cpp 相同，全部用 R 的亂數，所以 set.seed() 可以重現。
// 抽樣器本身在 libjaba（header-only，LinkingTo），這裡只是逐元素的迴圈。
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <libjaba.hpp>
#include <libjaba/backend_r.hpp>

using B = libjaba::RBackend;

// N(num / prec, 1 / prec)，逐元素
// [[Rcpp::export(.draw_gauss)]]
arma::vec draw_gauss(const arma::vec& prec, const arma::vec& num) {
  if (prec.n_elem != num.n_elem) Rcpp::stop("prec and num must have the same length");
  arma::vec x(prec.n_elem);
  for (arma::uword j = 0; j < x.n_elem; ++j) {
    x(j) = num(j) / prec(j) + R::norm_rand() / std::sqrt(prec(j));
  }
  return x;
}

// N(num / prec, 1 / prec) 截斷在 (lower, upper)，逐元素
// [[Rcpp::export(.draw_tgauss)]]
arma::vec draw_tgauss(const arma::vec& prec, const arma::vec& num,
                      const arma::vec& lower, const arma::vec& upper) {
  if (prec.n_elem != num.n_elem || lower.n_elem != prec.n_elem || upper.n_elem != prec.n_elem) {
    Rcpp::stop("draw_tgauss: prec, num, lower and upper must have the same length");
  }
  arma::vec x(prec.n_elem);
  for (arma::uword j = 0; j < x.n_elem; ++j) {
    x(j) = libjaba::rtnorm<B>(num(j) / prec(j), 1.0 / std::sqrt(prec(j)), lower(j), upper(j));
  }
  return x;
}

// N(mean, sd) 截斷在 (lower, upper)，逐元素。cond_code() 產生的程式用它（和 .draw_tgauss、.draw_probit_z
// 抽到同樣的值：兩者都是照元素順序呼叫 rtnorm）
// [[Rcpp::export(.draw_tnorm)]]
arma::vec draw_tnorm(const arma::vec& mean, const arma::vec& sd, const arma::vec& lower, const arma::vec& upper) {
  if (sd.n_elem != mean.n_elem || lower.n_elem != mean.n_elem || upper.n_elem != mean.n_elem) {
    Rcpp::stop("draw_tnorm: mean, sd, lower and upper must have the same length");
  }
  arma::vec x(mean.n_elem);
  for (arma::uword j = 0; j < x.n_elem; ++j) x(j) = libjaba::rtnorm<B>(mean(j), sd(j), lower(j), upper(j));
  return x;
}

// PG(n, z)：n 是非負整數時，等於 n 個 PG(1, z) 的和
// [[Rcpp::export(.draw_pg)]]
arma::vec draw_pg(const arma::vec& n, const arma::vec& z) {
  if (n.n_elem != 1 && n.n_elem != z.n_elem) Rcpp::stop("draw_pg: n and z must have compatible lengths");
  arma::vec w(z.n_elem, arma::fill::zeros);
  for (arma::uword r = 0; r < z.n_elem; ++r) {
    const double nr = n(n.n_elem == 1 ? 0 : r);
    if (!std::isfinite(nr) || nr < 0.0 || nr != std::floor(nr)) Rcpp::stop("draw_pg: size must be a non-negative integer");
    w(r) = libjaba::rpg<B>(static_cast<int>(nr), z(r));
  }
  return w;
}

// Albert 與 Chib（1993）的潛在常態反應：z ~ N(eta, 1)，y = 1 時截在 (0, Inf)，y = 0 時截在 (-Inf, 0)
// [[Rcpp::export(.draw_probit_z)]]
arma::vec draw_probit_z(const arma::vec& y, const arma::vec& eta) {
  if (y.n_elem != eta.n_elem) Rcpp::stop("draw_probit_z: y and eta must have the same length");
  arma::vec z(y.n_elem);
  for (arma::uword r = 0; r < y.n_elem; ++r) {
    if (!std::isfinite(y(r))) Rcpp::stop("draw_probit_z: response y contains missing or non-finite values");
    if (y(r) > 0.5) {
      z(r) = libjaba::rtnorm<B>(eta(r), 1.0, 0.0, R_PosInf);
    } else {
      z(r) = libjaba::rtnorm<B>(eta(r), 1.0, R_NegInf, 0.0);
    }
  }
  return z;
}

// 反 Gamma(shape, scale)，逐元素
// [[Rcpp::export(.draw_invgamma)]]
arma::vec draw_invgamma(const arma::vec& shape, const arma::vec& scale) {
  if (shape.n_elem != scale.n_elem) Rcpp::stop("draw_invgamma: shape and scale must have the same length");
  arma::vec x(shape.n_elem);
  for (arma::uword j = 0; j < x.n_elem; ++j) x(j) = libjaba::rinvgamma<B>(shape(j), scale(j));
  return x;
}

// ---- 平行抽樣（批次亂數流）------------------------------------------------------------
// 列分成固定大小的批（4096 列），第 c 批用 (種子, c) 的 xoshiro256++ 亂數流，由某一個執行緒從頭
// 抽到尾。結果只由種子決定，和執行緒數無關；和 R 亂數的 .draw_pg() 抽到的值不同。
#include <RcppParallel.h>
#include <libjaba/backend_stream.hpp>
using SB = libjaba::StreamBackend<libjaba::PureMath>;  // worker 不碰 R

static const std::size_t stream_chunk = 4096;

struct StreamAug : public RcppParallel::Worker {
  int what;  // 0：PG(size, eta)；1：probit 截斷常態
  const arma::vec &a, &eta;
  std::uint64_t seed;
  arma::vec& out;
  StreamAug(int what_, const arma::vec& a_, const arma::vec& eta_, std::uint64_t seed_, arma::vec& out_)
      : what(what_), a(a_), eta(eta_), seed(seed_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t c = begin; c < end; ++c) {
      SB::seed(seed, c);
      const std::size_t r0 = c * stream_chunk, r1 = std::min<std::size_t>(r0 + stream_chunk, eta.n_elem);
      for (std::size_t r = r0; r < r1; ++r) {
        if (what == 0) {
          out(r) = libjaba::rpg<SB>(static_cast<int>(a(a.n_elem == 1 ? 0 : r)), eta(r));
        } else {
          out(r) = a(r) > 0.5 ? libjaba::rtnorm<SB>(eta(r), 1.0, 0.0, R_PosInf)
                              : libjaba::rtnorm<SB>(eta(r), 1.0, R_NegInf, 0.0);
        }
      }
    }
  }
};

// [[Rcpp::export(.draw_aug_stream)]]
arma::vec draw_aug_stream(int what, const arma::vec& a, const arma::vec& eta, double s1, double s2) {
  if ((what == 0 && a.n_elem != 1 && a.n_elem != eta.n_elem) || (what != 0 && a.n_elem != eta.n_elem)) {
    Rcpp::stop("draw_aug_stream: incompatible vector lengths");
  }
  for (arma::uword r = 0; r < a.n_elem; ++r) {
    if (!std::isfinite(a(r)) || (what == 0 && (a(r) < 0.0 || a(r) != std::floor(a(r))))) {
      Rcpp::stop(what == 0 ? "draw_aug_stream: binomial size must be a non-negative integer"
                           : "draw_aug_stream: probit response contains missing or non-finite values");
    }
  }
  for (arma::uword r = 0; r < eta.n_elem; ++r) {
    if (!std::isfinite(eta(r))) {
      Rcpp::stop(what == 0 ? "non-finite linear predictor in the Polya-Gamma step: a parameter diverged (e.g. a "
                             "discrimination, a variance going to 0 or a person value running off); check the data "
                             "(items without variation, extreme times) or simplify the model"
                           : "non-finite linear predictor in the probit step: a parameter diverged");
    }
  }
  const std::uint64_t seed = ((std::uint64_t) s1 << 31) ^ (std::uint64_t) s2;
  arma::vec out(eta.n_elem);
  StreamAug w(what, a, eta, seed, out);
  const std::size_t n_chunks = (eta.n_elem + stream_chunk - 1) / stream_chunk;
  RcppParallel::parallelFor(0, n_chunks, w, 1);
  return out;
}

// 逆高斯(mean, shape)，逐元素（貝氏 lasso 的 1 / tau2）
// [[Rcpp::export(.draw_invgauss)]]
arma::vec draw_invgauss(const arma::vec& mean, const arma::vec& shape) {
  if (mean.n_elem != shape.n_elem) Rcpp::stop("draw_invgauss: mean and shape must have the same length");
  arma::vec x(mean.n_elem);
  for (arma::uword j = 0; j < x.n_elem; ++j) x(j) = libjaba::rinvgauss<B>(mean(j), shape(j));
  return x;
}
