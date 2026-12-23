// 條件概似（Rasch 家族）的值、梯度與資訊矩陣，一次算完。
//
// 作答型態 g（一組題目）、總分 r 的條件機率是 P(X_i = k | r) = e_ik gamma^(-i)_{r-k} / gamma_r，
// e_ik = exp(-tau_ik)，gamma^(-i) 是拿掉第 i 題的初等對稱函數。所以
//   d log CL / d delta_il = -m_il + sum_r n_r P(X_i >= l | r)
//   資訊 (il, jm) = sum_r n_r Cov(1[X_i >= l], 1[X_j >= m] | r)
// 兩題的聯合機率只需要對 r 加權後的和：固定 i，其餘題目由前往後乘出前綴多項式，權重 n_r / gamma_r
// 由後往前遞推，兩者的內積就是要的和。每個型態的成本是 題數^2 x 總分 x 類別數，全是正數相加，沒有相消。
//
// 為了不在對數尺度做（慢約十倍），每題先平移（乘 exp(k c)）再除以最大值，係數都不超過 (L + 1)^題數。
// 平移不影響條件機率。gamma_r 太小（難度範圍極大）時回傳 ok = false，由 R 改走對數尺度與數值差分。
// [[Rcpp::depends(RcppArmadillo, RcppParallel)]]
#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <cmath>
#include <vector>

namespace {

struct Pattern {
  std::vector<int> items;
  std::vector<double> n;
};

struct PatternOut {
  double value = 0.0;
  bool ok = true;
  std::vector<double> grad, info;  // nL，(nL) x (nL)，題目優先：索引是 t * L + l
};

struct CmlWorker : public RcppParallel::Worker {
  const std::vector<Pattern>& pat;
  const std::vector<double>& tau;  // J x (L + 1)，列優先
  const int L;
  const bool hess;
  const std::size_t offset;
  std::vector<PatternOut>& out;
  CmlWorker(const std::vector<Pattern>& pat_, const std::vector<double>& tau_, int L_, bool hess_, std::size_t offset_,
            std::vector<PatternOut>& out_)
      : pat(pat_), tau(tau_), L(L_), hess(hess_), offset(offset_), out(out_) {}

  void one(const Pattern& p, PatternOut& o) const {
    const int n = p.items.size(), K = L + 1, R = n * L;
    o = PatternOut();
    o.grad.assign(n * L, 0.0);
    if (hess) o.info.assign((std::size_t) n * L * n * L, 0.0);
    // 總分 0 與滿分的條件機率是 1，對梯度與資訊沒有貢獻，值另外算（gamma_R 是最高類別的乘積）
    double full = 0.0, shift = 0.0;
    for (int t = 0; t < n; ++t) full -= tau[p.items[t] * K + L];
    shift = -full / R;
    std::vector<double> e(n * K);
    double scale = 0.0;
    for (int t = 0; t < n; ++t) {
      const double* ta = &tau[p.items[t] * K];
      double top = 0.0;
      for (int k = 1; k < K; ++k) top = std::max(top, k * shift - ta[k]);
      for (int k = 0; k < K; ++k) e[t * K + k] = std::exp(k * shift - ta[k] - top);
      scale += top;
    }
    std::vector<double> gam(R + 1, 0.0), tmp(R + 1);
    gam[0] = 1.0;
    for (int t = 0, len = 1; t < n; ++t, len += L) mul(gam.data(), len, &e[t * K], tmp);
    std::vector<double> v(R + 1, 0.0);
    bool any = false;
    for (int r = 0; r <= R; ++r) {
      if (!(p.n[r] > 0)) continue;
      if (r == 0) continue;
      if (r == R) { o.value -= p.n[r] * full; continue; }
      if (!(gam[r] > 1e-200) || !std::isfinite(gam[r])) { o.ok = false; return; }
      o.value -= p.n[r] * (std::log(gam[r]) + scale - r * shift);
      v[r] = p.n[r] / gam[r];
      any = true;
    }
    // 滿分的人每一步都通過
    for (int c = 0; c < n * L; ++c) o.grad[c] += p.n[R];
    if (!any) return;

    const int others = n - 1, W = R + 1 + 2 * L;
    std::vector<double> pre((std::size_t) n * (R + 1)), back((std::size_t) n * W, 0.0), cum((std::size_t) n * L * (R + 1), 0.0);
    std::vector<int> idx(others);
    for (int i = 0; i < n; ++i) {
      for (int t = 0, q = 0; t < n; ++t) if (t != i) idx[q++] = t;
      const double* ei = &e[i * K];
      // 前綴：pre[t] 是前 t 題（不含第 i 題）的多項式
      std::fill(pre.begin(), pre.end(), 0.0);
      pre[0] = 1.0;
      for (int t = 1, len = 1; t <= others; ++t, len += L) {
        const double *a = &pre[(std::size_t)(t - 1) * (R + 1)], *ej = &e[idx[t - 1] * K];
        double* b = &pre[(std::size_t) t * (R + 1)];
        for (int k = 0; k < K; ++k) for (int s = 0; s < len; ++s) b[s + k] += a[s] * ej[k];
      }
      // 單題：P(X_i >= l | r)
      const double* g = &pre[(std::size_t) others * (R + 1)];
      double* ci = &cum[(std::size_t) i * L * (R + 1)];
      for (int r = 1; r < R; ++r) {
        if (v[r] == 0.0) continue;
        double tail = 0.0;
        for (int k = L; k >= 1; --k) {
          if (r - k >= 0 && r - k <= others * L) tail += ei[k] * g[r - k];
          const double pr = tail / gam[r];
          ci[(std::size_t)(k - 1) * (R + 1) + r] = pr;
          o.grad[i * L + k - 1] += p.n[r] * pr;
        }
      }
      if (!hess || i == n - 1) continue;
      // 反向：back[t] 是第 t + 1 題以後都加總掉的權重，對總分的位移
      double* last = &back[(std::size_t) others * W];
      std::copy(v.begin(), v.end(), last);
      std::fill(last + R + 1, last + W, 0.0);
      for (int t = others; t > i; --t) {   // 第 i 題之後的題目才需要（下三角）
        const double *a = &back[(std::size_t) t * W], *ej = &e[idx[t - 1] * K];
        double* b = &back[(std::size_t)(t - 1) * W];
        std::fill(b, b + W, 0.0);
        for (int k = 0; k < K; ++k) for (int s = 0; s + k < W; ++s) b[s] += ej[k] * a[s + k];
      }
      std::vector<double> T(2 * L + 1), S(K * K);
      for (int t = i + 1; t <= others; ++t) {  // idx[t - 1] = t，因為 t - 1 >= i
        const int j = idx[t - 1], len = (t - 1) * L + 1;
        const double *a = &pre[(std::size_t)(t - 1) * (R + 1)], *b = &back[(std::size_t) t * W], *ej = &e[j * K];
        for (int d = 0; d <= 2 * L; ++d) {
          double acc = 0.0;
          for (int s = 0; s < len; ++s) acc += a[s] * b[s + d];
          T[d] = acc;
        }
        for (int l = L; l >= 1; --l) for (int m = L; m >= 1; --m) {
          double acc = 0.0;
          for (int k = l; k <= L; ++k) for (int h = m; h <= L; ++h) acc += ei[k] * ej[h] * T[k + h];
          o.info[(std::size_t)(i * L + l - 1) * n * L + j * L + m - 1] = acc;
        }
      }
    }
    if (!std::isfinite(o.value)) { o.ok = false; return; }
    for (double gval : o.grad) if (!std::isfinite(gval)) { o.ok = false; return; }
    if (!hess) return;
    // 減掉各總分內的平均乘積，並補上對角（同一題）與對稱的另一半
    const std::size_t P = n * L;
    std::vector<double> wc(R + 1);
    for (std::size_t a = 0; a < P; ++a) {
      const double* ca = &cum[a * (R + 1)];
      for (int r = 0; r <= R; ++r) wc[r] = (r > 0 && r < R) ? p.n[r] * ca[r] : 0.0;
      for (std::size_t b = a; b < P; ++b) {
        const double* cb = &cum[b * (R + 1)];
        double acc = 0.0, joint = o.info[a * P + b];
        if (!std::isfinite(joint)) { o.ok = false; return; }
        for (int r = 1; r < R; ++r) acc += wc[r] * cb[r];
        if (a / L == b / L) {  // 同一題：P(X >= max(l, m))，b >= a 所以就是 b
          joint = 0.0;
          for (int r = 1; r < R; ++r) joint += p.n[r] * cb[r];
        }
        const double val = joint - acc;
        if (!std::isfinite(val)) { o.ok = false; return; }
        o.info[a * P + b] = o.info[b * P + a] = val;
      }
    }
  }

  void mul(double* g, int len, const double* ek, std::vector<double>& tmp) const {
    std::fill(tmp.begin(), tmp.begin() + len + L, 0.0);
    for (int k = 0; k <= L; ++k) for (int s = 0; s < len; ++s) tmp[s + k] += g[s] * ek[k];
    std::copy(tmp.begin(), tmp.begin() + len + L, g);
  }

  void operator()(std::size_t begin, std::size_t end) {
    for (std::size_t g = begin; g < end; ++g) one(pat[offset + g], out[g]);
  }
};

}  // namespace

// delta、m 是 J x L。回傳值、梯度（J x L）、資訊矩陣（JL x JL，索引是 i + l J，和 R 的矩陣攤平相同）
// [[Rcpp::export(.cml_score)]]
Rcpp::List cml_score(const Rcpp::NumericMatrix& delta, const Rcpp::NumericMatrix& m, const Rcpp::List& patterns,
                     const Rcpp::List& counts, bool hess) {
  const int J = delta.nrow(), L = delta.ncol(), K = L + 1;
  std::vector<double> tau((std::size_t) J * K, 0.0);
  double value = 0.0;
  Rcpp::NumericMatrix grad(J, L);
  for (int i = 0; i < J; ++i) for (int l = 0; l < L; ++l) {
    tau[i * K + l + 1] = tau[i * K + l] + delta(i, l);
    value -= delta(i, l) * m(i, l);
    grad(i, l) = -m(i, l);
  }
  std::vector<Pattern> pat(patterns.size());
  for (R_xlen_t g = 0; g < patterns.size(); ++g) {
    pat[g].items = Rcpp::as<std::vector<int>>(patterns[g]);
    pat[g].n = Rcpp::as<std::vector<double>>(counts[g]);
    if (pat[g].n.size() != pat[g].items.size() * L + 1) Rcpp::stop("cml_score: counts have the wrong length");
  }
  arma::mat info(hess ? J * L : 0, hess ? J * L : 0, arma::fill::zeros);
  bool ok = true;
  // 每次處理 64 個型態，再依序單緒加總：記憶體有上限，結果和執行緒數無關
  const std::size_t chunk = 64;
  std::vector<PatternOut> out(std::min(chunk, pat.size()));
  for (std::size_t from = 0; from < pat.size() && ok; from += chunk) {
    const std::size_t len = std::min(chunk, pat.size() - from);
    CmlWorker w(pat, tau, L, hess, from, out);
    RcppParallel::parallelFor(0, len, w, 1);
    for (std::size_t g = 0; g < len; ++g) {
      const PatternOut& o = out[g];
      if (!o.ok) { ok = false; break; }
      const std::vector<int>& it = pat[from + g].items;
      const std::size_t P = it.size() * L;
      value += o.value;
      for (std::size_t a = 0; a < P; ++a) grad(it[a / L], a % L) += o.grad[a];
      if (hess) for (std::size_t a = 0; a < P; ++a) {
        double* col = info.colptr(it[a / L] + (a % L) * J);
        for (std::size_t b = 0; b < P; ++b) col[it[b / L] + (b % L) * J] += o.info[a * P + b];
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("ok") = ok, Rcpp::Named("value") = value, Rcpp::Named("grad") = grad,
                            Rcpp::Named("info") = info);
}
