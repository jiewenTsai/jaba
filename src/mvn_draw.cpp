// 多變量常態區塊的抽樣：每個單位從 N(Q_i^-1 b_i, Q_i^-1) 抽一次，所有單位一次呼叫。
// 抽樣器是 libjaba 的 rmvn_prec（Cholesky Q = U'U，平均兩次三角解，再加 U^-1 z）。
// 亂數用 R 的 norm_rand()（RBackend），所以 set.seed() 可以重現。
// 演算法和 R 版（mvn_draw_units_r()）相同，亂數順序也相同。
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <libjaba/backend_r.hpp>
#include <libjaba/mvn.hpp>

// Q：D × D × 單位的精確度，num：單位 × D 的線性項。回傳單位 × D
// [[Rcpp::export(.mvn_draw_prec)]]
arma::mat mvn_draw_prec(const arma::cube& Q, const arma::mat& num) {
  const arma::uword D = Q.n_rows;
  const arma::uword n = Q.n_slices;
  if (Q.n_cols != D || num.n_rows != n || num.n_cols != D) {
    Rcpp::stop("Q must be D x D x n and num n x D");
  }
  arma::mat x(n, D);
  for (arma::uword i = 0; i < n; ++i) {
    // 和 R 的 chol() 一樣只讀上三角
    x.row(i) = libjaba::rmvn_prec<libjaba::RBackend>(Q.slice(i), num.row(i).t()).t();
  }
  return x;
}
