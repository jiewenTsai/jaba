// ECM 所有節點一次算的固定形狀算術（R/nodes.R 用）。
// 輸入都是「列 × 節點」的矩陣（column-major），融合成一個迴圈，不產生暫存矩陣。
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppParallel)]]
#include <RcppParallel.h>
#include <cmath>
#include <libjaba.hpp>
#include <libjaba/backend_r.hpp>

using B = libjaba::RBackend;
// 多緒 worker 裡只用純 C++ 的分配函數（libjaba/math_pure.hpp），不呼叫 R 的 Rmath
using PM = libjaba::PureMath;

// logit 子宣告對常態區塊的期望貢獻，逐列加總所有節點：
// eta = c0 + c1 x，omega = PG 平均 size tanh(eta / 2) / (2 eta)，
// prec_row = sum_q W omega c1^2，num_row = sum_q W c1 ((y - size / 2) - omega c0)
// [[Rcpp::export(.pg_normal_nodes)]]
Rcpp::List pg_normal_nodes(const arma::mat& c0, const arma::mat& c1, const arma::vec& x,
                           const arma::mat& W, const arma::mat& y, const arma::mat& size) {
  const arma::uword n = c0.n_rows, Q = c0.n_cols;
  arma::vec prec(n, arma::fill::zeros), num(n, arma::fill::zeros);
  for (arma::uword q = 0; q < Q; ++q) {
    for (arma::uword i = 0; i < n; ++i) {
      const double a = c0(i, q), b = c1(i, q), w = W(i, q), s = size(i, q);
      // 事後權重極小的節點（每人權重和為 1）跳過，影響低於浮點精度
      if (w < 1e-14 || b == 0.0) continue;
      const double eta = a + b * x(i);
      const double omega = libjaba::pg_mean(eta, s);
      prec(i) += w * omega * b * b;
      num(i) += w * b * ((y(i, q) - s / 2.0) - omega * a);
    }
  }
  return Rcpp::List::create(Rcpp::Named("prec") = prec, Rcpp::Named("num") = num);
}

// logit 概似 lchoose(size, x) + x eta - size softplus(eta)，逐元素
// [[Rcpp::export(.logit_loglik_nodes)]]
arma::mat logit_loglik_nodes(const arma::mat& x, const arma::mat& eta, const arma::mat& size) {
  arma::mat out(eta.n_rows, eta.n_cols);
  for (arma::uword j = 0; j < eta.n_elem; ++j) {
    const double e = eta(j), s = size(j), y = x(j);
    const double softplus = libjaba::softplus(e);
    const double lc = (s == 1.0) ? 0.0 : R::lchoose(s, y);
    out(j) = lc + y * e - s * softplus;
  }
  return out;
}

// 多類別題目被選到那一類的對數機率，每列 r、每個節點 q（eta 是 n × Q，cut、disc 是 n × L）。
// type 0：部分給分（PCM／GPCM／TPPCM），log P(k) = sum_{h<k} disc_h (eta - cut_h) - logsumexp
// type 1：累積 logit，type 2：累積 probit，P(k) = F(cut_k - eta) - F(cut_{k-1} - eta)
// x 是類別 1..L+1，不合法時給 -Inf
// [[Rcpp::export(".ordinal_loglik_nodes")]]
arma::mat ordinal_loglik_nodes(int type, const arma::mat& eta, const arma::mat& cut, const arma::mat& disc,
                               const arma::vec& x) {
  const arma::uword n = eta.n_rows, Q = eta.n_cols, L = cut.n_cols;
  const bool disc_full = disc.n_cols == L && disc.n_rows == n;
  const bool disc_row = disc.n_cols == 1 && disc.n_rows == n;
  arma::mat out(n, Q);
  const double ninf = -std::numeric_limits<double>::infinity();
  for (arma::uword r = 0; r < n; r++) {
    const double xr = x[r];
    const int k = (int) xr;
    if (!std::isfinite(xr) || xr != (double) k || k < 1 || k > (int) L + 1) {
      out.row(r).fill(ninf);
      continue;
    }
    const double* dr = disc_full || disc_row ? &disc(r, 0) : &disc(0, 0);
    const long ds = disc_full ? (long) n : 0;
    for (arma::uword q = 0; q < Q; q++) {
      out(r, q) = libjaba::ordinal_logp<B>(type, eta(r, q), &cut(r, 0), (long) n, dr, ds, (int) L, k);
    }
  }
  return out;
}

// 條件概似（Rasch 家族）：log CL = -sum(delta * m) - sum_g sum_r n_gr log gamma_gr。
// delta 是 J x L 的步驟參數，m[i, l] 是第 i 題得分 >= l 的人數。gamma_g 是第 g 個作答型態
// （一組題目）的初等對稱函數：每題的多項式 sum_k exp(-tau_ik) z^k 相乘，tau_ik = delta_i1 + ... + delta_ik。
// 在對數尺度做卷積，避免溢位
// [[Rcpp::export(.cml_loglik)]]
double cml_loglik(Rcpp::NumericMatrix delta, Rcpp::NumericMatrix m, Rcpp::List patterns, Rcpp::List counts) {
  const int J = delta.nrow(), L = delta.ncol();
  std::vector<double> le;
  double out = libjaba::cml_prepare(&delta[0], &m[0], J, L, le);
  for (int g = 0; g < patterns.size(); g++) {
    Rcpp::IntegerVector items = patterns[g];
    Rcpp::NumericVector n = counts[g];
    std::vector<double> lg = libjaba::log_esf(le.data(), L, items.begin(), items.size());
    for (int r = 0; r < n.size(); r++) if (n[r] > 0) out -= n[r] * lg[r];
  }
  return out;
}

// ---- 仿射積分變數的融合核心 ---------------------------------------------------------
//
// 線性預測式對積分變數是仿射的：eta(r, q) = g0[r] + sum_d G(r, d) T(u_r, q, d)，
// u_r 是第 r 列讀的單位（1 起算，NA 表示不讀），T 是「單位 × 節點 × 維度」的節點值。
// g0、G 在 R 以列為單位求值（求值 1 + D 次，不必展開節點），這裡逐列逐節點算概似，
// 不產生「列 × 節點」的暫存矩陣。

static inline double affine_eta(const arma::vec& g0, const arma::mat& G, const arma::cube& T,
                                arma::uword r, arma::uword u, arma::uword q) {
  double e = g0[r];
  const arma::uword ut = T.n_rows == 1 ? 0 : u;  // 共用格點：T 只有一列
  for (arma::uword d = 0; d < G.n_cols; ++d) e += G(r, d) * T(ut, q, d);
  return e;
}

// kind 0：logit 二項（a1 = size）；1：probit 二元；2：常態（a1 = 標準差，a2 = 每列加上的常數，
// 對數常態時是 −log y）；3：次序與部分給分（otype、cut、disc 同 .ordinal_loglik_nodes）；
// 4：名目 logit（D = 1，cut 是 z 的常數項、disc 是 z 對積分變數的斜率，都是 n × K）。
// W 有列時回傳每列 sum_q W(u, q) ll(r, q)（n_rows × 1），否則回傳每個單位的對數概似（n_units × Q）。
//
// 多緒（RcppParallel）：加權模式依列分給執行緒，單位模式依節點（欄）分，每個執行緒只寫自己的
// 列或欄，加總順序和單緒相同，所以結果和執行緒數無關（逐位相同）。執行緒裡只用純數學函數，不碰 R 物件。
struct AffineLL : public RcppParallel::Worker {
  int kind, otype;
  const arma::vec &y, &g0, &a1, &a2;
  const arma::mat &G, &cut, &disc, &W;
  const int* unit;
  const arma::cube& T;
  arma::mat& out;
  // 每列先算好的常數
  std::vector<double> lc, sd, add;
  std::vector<int> k;
  std::vector<char> bad;
  arma::uword n, Q, L;
  bool weighted, disc_full, disc_row;

  AffineLL(int kind_, const arma::vec& y_, const arma::vec& g0_, const arma::mat& G_, const int* unit_,
           const arma::cube& T_, const arma::vec& a1_, const arma::vec& a2_, int otype_, const arma::mat& cut_,
           const arma::mat& disc_, const arma::mat& W_, arma::mat& out_)
      : kind(kind_), otype(otype_), y(y_), g0(g0_), a1(a1_), a2(a2_), G(G_), cut(cut_), disc(disc_), W(W_),
        unit(unit_), T(T_), out(out_) {
    n = y.n_elem;
    Q = T.n_cols;
    L = cut.n_cols;
    weighted = W.n_rows > 0;
    disc_full = disc.n_cols == L && disc.n_rows == n;
    disc_row = disc.n_cols == 1 && disc.n_rows == n;
    lc.assign(n, 0.0);
    sd.assign(n, 0.0);
    add.assign(n, 0.0);
    k.assign(n, 0);
    bad.assign(n, 0);
    for (arma::uword r = 0; r < n; ++r) {
      const double yr = y[r];
      if (kind == 0) {
        const double s = a1[a1.n_elem == 1 ? 0 : r];
        lc[r] = (s == 1.0) ? 0.0 : R::lchoose(s, yr);
      } else if (kind == 2) {
        sd[r] = a1[a1.n_elem == 1 ? 0 : r];
        add[r] = a2.n_elem == 0 ? 0.0 : a2[a2.n_elem == 1 ? 0 : r];
      } else if (kind == 3 || kind == 4) {
        const arma::uword K = kind == 3 ? L + 1 : L;
        k[r] = (int) yr;
        bad[r] = !std::isfinite(yr) || yr != (double) k[r] || k[r] < 1 || k[r] > (int) K;
      }
    }
  }

  inline double ll(arma::uword r, arma::uword u, arma::uword q) const {
    if (bad[r]) return libjaba::neg_inf;
    if (kind == 4) {
      const double t = T(T.n_rows == 1 ? 0 : u, q, 0);
      double m = libjaba::neg_inf;
      for (arma::uword j = 0; j < L; ++j) m = std::max(m, cut(r, j) + disc(r, j) * t);
      double se = 0.0;
      for (arma::uword j = 0; j < L; ++j) se += std::exp(cut(r, j) + disc(r, j) * t - m);
      return cut(r, k[r] - 1) + disc(r, k[r] - 1) * t - (m + std::log(se));
    }
    const double eta = affine_eta(g0, G, T, r, u, q);
    if (kind == 0) {
      const double s = a1[a1.n_elem == 1 ? 0 : r];
      return libjaba::lpmf_binomial_logit(y[r], s, eta, lc[r]);
    }
    if (kind == 1) return libjaba::lpmf_bernoulli_probit<PM>(y[r], eta);
    if (kind == 2) return libjaba::lpdf_normal(y[r], eta, sd[r]) + add[r];
    const double* dr = disc_full || disc_row ? &disc(r, 0) : &disc(0, 0);
    const long ds = disc_full ? (long) n : 0;
    return libjaba::ordinal_logp<PM>(otype, eta, &cut(r, 0), (long) n, dr, ds, (int) L, k[r]);
  }

  void operator()(std::size_t begin, std::size_t end) {
    if (weighted) {
      for (std::size_t r = begin; r < end; ++r) {
        if (unit[r] == NA_INTEGER) continue;
        const arma::uword u = (arma::uword) unit[r] - 1;
        double acc = 0.0;
        for (arma::uword q = 0; q < Q; ++q) acc += W(u, q) * ll(r, u, q);
        out(r, 0) = acc;
      }
    } else {
      for (std::size_t q = begin; q < end; ++q) {
        for (arma::uword r = 0; r < n; ++r) {
          if (unit[r] == NA_INTEGER) continue;
          const arma::uword u = (arma::uword) unit[r] - 1;
          out(u, q) += ll(r, u, q);
        }
      }
    }
  }
};

// [[Rcpp::export(.affine_loglik)]]
arma::mat affine_loglik(int kind, const arma::vec& y, const arma::vec& g0, const arma::mat& G,
                        const Rcpp::IntegerVector& unit, const arma::cube& T, const arma::vec& a1,
                        const arma::vec& a2, int otype, const arma::mat& cut, const arma::mat& disc,
                        const arma::mat& W, int n_units_in) {
  // T 只有一列時是所有單位共用的格點，單位數由 n_units_in 給
  const arma::uword n = y.n_elem, Q = T.n_cols, n_units = T.n_rows == 1 ? (arma::uword) n_units_in : T.n_rows;
  for (arma::uword r = 0; r < n; ++r) {
    if (unit[r] != NA_INTEGER && (unit[r] < 1 || (arma::uword) unit[r] > n_units)) {
      Rcpp::stop("unit index out of range");
    }
  }
  const bool weighted = W.n_rows > 0;
  arma::mat out = weighted ? arma::mat(n, 1, arma::fill::zeros) : arma::mat(n_units, Q, arma::fill::zeros);
  AffineLL w(kind, y, g0, G, unit.begin(), T, a1, a2, otype, cut, disc, W, out);
  if (weighted) RcppParallel::parallelFor(0, n, w, 2048);
  else RcppParallel::parallelFor(0, Q, w, 1);
  return out;
}

// 常態區塊一個子宣告的期望貢獻（每列 prec、num，對所有節點加總）。線性預測式對區塊變數 x
// 與積分變數雙線性：c0 = A + sum_d C_d t_d，c1 = B + sum_d D_d t_d，eta = c0 + c1 x。
// kind 0：logit（a1 = size，PG 平均），1：probit（截斷常態平均），2：常態（y 已是反應尺度，a1 = 標準差）
struct AffineNormalPart : public RcppParallel::Worker {
  int kind;
  const arma::vec &A, &Bc, &x, &y, &a1;
  const arma::mat &C, &Dc, &W;
  const int* unit;
  const arma::cube& T;
  arma::vec &prec, &num;
  AffineNormalPart(int kind_, const arma::vec& A_, const arma::vec& Bc_, const arma::mat& C_, const arma::mat& Dc_,
                   const arma::vec& x_, const int* unit_, const arma::cube& T_, const arma::mat& W_, const arma::vec& y_,
                   const arma::vec& a1_, arma::vec& prec_, arma::vec& num_)
      : kind(kind_), A(A_), Bc(Bc_), x(x_), y(y_), a1(a1_), C(C_), Dc(Dc_), W(W_), unit(unit_), T(T_), prec(prec_),
        num(num_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const arma::uword Q = T.n_cols, D = C.n_cols;
    for (std::size_t r = begin; r < end; ++r) {
      if (unit[r] == NA_INTEGER) continue;
      const arma::uword u = (arma::uword) unit[r] - 1;
      const double s = a1[a1.n_elem == 1 ? 0 : r];
      double pr = 0.0, nm = 0.0;
      for (arma::uword q = 0; q < Q; ++q) {
        double c0 = A[r], c1 = Bc[r];
        for (arma::uword d = 0; d < D; ++d) {
          const double t = T(T.n_rows == 1 ? 0 : u, q, d);
          c0 += C(r, d) * t;
          c1 += Dc(r, d) * t;
        }
        const double w = W(u, q);
        if (kind == 0) {
          if (w < 1e-14 || c1 == 0.0) continue;
          const double omega = libjaba::pg_mean(c0 + c1 * x[r], s);
          pr += w * omega * c1 * c1;
          nm += w * c1 * ((y[r] - s / 2.0) - omega * c0);
        } else if (kind == 1) {
          const double z = libjaba::probit_latent_mean<PM>(y[r], c0 + c1 * x[r]);
          pr += w * c1 * c1;
          nm += w * c1 * (z - c0);
        } else {
          const double s2 = s * s;
          pr += w * c1 * c1 / s2;
          nm += w * c1 * (y[r] - c0) / s2;
        }
      }
      prec[r] = pr;
      num[r] = nm;
    }
  }
};

// 常態區塊一個子宣告的期望貢獻（多緒，依列分）
// [[Rcpp::export(.affine_normal_part)]]
Rcpp::List affine_normal_part(int kind, const arma::vec& A, const arma::vec& Bc, const arma::mat& C,
                              const arma::mat& Dc, const arma::vec& x, const Rcpp::IntegerVector& unit,
                              const arma::cube& T, const arma::mat& W, const arma::vec& y, const arma::vec& a1) {
  const arma::uword n = A.n_elem;
  arma::vec prec(n, arma::fill::zeros), num(n, arma::fill::zeros);
  AffineNormalPart w(kind, A, Bc, C, Dc, x, unit.begin(), T, W, y, a1, prec, num);
  RcppParallel::parallelFor(0, n, w, 1024);
  return Rcpp::List::create(Rcpp::Named("prec") = prec, Rcpp::Named("num") = num);
}

// 依群組加總（群組 1..n，NA 略過），逐列依序累加，和 rowsum(reorder = FALSE) 的加總順序相同
// [[Rcpp::export(.sum_by)]]
Rcpp::NumericVector sum_by_cpp(const Rcpp::NumericVector& x, const Rcpp::IntegerVector& group, int n) {
  Rcpp::NumericVector out(n);
  const R_xlen_t m = x.size();
  if (group.size() != m) Rcpp::stop("sum_by: x and group differ in length");
  for (R_xlen_t i = 0; i < m; ++i) {
    const int g = group[i];
    if (g == NA_INTEGER) continue;
    if (g < 1 || g > n) Rcpp::stop("sum_by: group out of range");
    out[g - 1] += x[i];
  }
  return out;
}
