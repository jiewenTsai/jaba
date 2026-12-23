// 宣告的式子逐列求值（R/expr.R 編譯，這裡執行）。
// 程式是後序的（運算碼, 引數）序列。葉節點是「變數加上每列讀的元素編號」，編號只由資料決定，
// 編譯時算好；常數節點是編譯時就算好的向量。每次處理 512 列，運算順序和 R 的運算樹相同。
// [[Rcpp::depends(RcppArmadillo, RcppParallel)]]
#include <RcppArmadillo.h>
#include <RcppParallel.h>
#include <cmath>
#include <libjaba.hpp>

using PM = libjaba::PureMath;

namespace {

enum Op { LEAF = 0, CONST = 1, SUB = 2, ADD = 3, MINUS = 4, MUL = 5, DIV = 6, POW = 7, NEG = 8, EXP = 9, LOG = 10,
          SQRT = 11, PLOGIS = 12, PNORM = 13, ABS = 14, LOG1P = 15, EXPM1 = 16 };

const std::size_t BLOCK = 512;

struct Source {            // 一個葉或常數：idx 是 nullptr 時直接讀 x
  const double* x;
  const int* idx;
  std::size_t rows, cols;  // 1 或 n，1 或 L
};

struct Prog {
  std::vector<int> op, arg;
  std::vector<Source> leaf, cons;
  std::vector<std::vector<double>> sub_val;  // 逐列化簡的結果。用編號取，不留指標：Prog 會被複製
  std::vector<Rcpp::NumericVector> hold;  // 整數變數轉成 double 後的保存
  std::size_t depth = 1;
};

// R 的 x ^ y：y = 2 時是 x * x，其餘照 R_pow() 對有限值的規則
inline double r_pow(double x, double y) {
  if (y == 2.0) return x * x;
  if (x == 1.0 || y == 0.0) return 1.0;
  return std::pow(x, y);
}

inline void fetch(const Source& s, std::size_t n, std::size_t l, std::size_t from, std::size_t m, double* out) {
  const std::size_t off = s.cols == 1 ? 0 : l * s.rows;
  if (s.rows == 1 && n != 1) {
    const double v = s.idx ? s.x[s.idx[off]] : s.x[off];
    for (std::size_t i = 0; i < m; ++i) out[i] = v;
  } else if (s.idx) {
    const int* id = s.idx + off + from;
    for (std::size_t i = 0; i < m; ++i) out[i] = s.x[id[i]];
  } else {
    const double* x = s.x + off + from;
    for (std::size_t i = 0; i < m; ++i) out[i] = x[i];
  }
}

// 第 l 欄的第 from 到 from + m 列
void run_block(const Prog& p, std::size_t n, std::size_t l, std::size_t from, std::size_t m, double* stack, double* out) {
  std::size_t sp = 0;  // 堆疊元素個數（避免 stack - BLOCK 的指標越界 UB）
  for (std::size_t c = 0; c < p.op.size(); ++c) {
    const int a = p.arg[c];
    switch (p.op[c]) {
      case LEAF: fetch(p.leaf[a], n, l, from, m, stack + sp * BLOCK); ++sp; break;
      case CONST: fetch(p.cons[a], n, l, from, m, stack + sp * BLOCK); ++sp; break;
      case SUB: std::copy_n(p.sub_val[a].data() + from, m, stack + sp * BLOCK); ++sp; break;
      case ADD: { --sp; double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] += top[i + BLOCK]; break; }
      case MINUS: { --sp; double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] -= top[i + BLOCK]; break; }
      case MUL: { --sp; double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] *= top[i + BLOCK]; break; }
      case DIV: { --sp; double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] /= top[i + BLOCK]; break; }
      case POW: { --sp; double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] = r_pow(top[i], top[i + BLOCK]); break; }
      case NEG: { double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] = -top[i]; break; }
      case EXP: { double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] = std::exp(top[i]); break; }
      case LOG: { double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] = std::log(top[i]); break; }
      case SQRT: { double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] = std::sqrt(top[i]); break; }
      case PLOGIS: { double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] = PM::plogis(top[i], true, false); break; }
      case PNORM: { double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] = PM::pnorm(top[i], true, false); break; }
      case ABS: { double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] = std::fabs(top[i]); break; }
      case LOG1P: { double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] = std::log1p(top[i]); break; }
      case EXPM1: { double* top = stack + (sp - 1) * BLOCK; for (std::size_t i = 0; i < m; ++i) top[i] = std::expm1(top[i]); break; }
    }
  }
  const double* top = stack + (sp - 1) * BLOCK;
  for (std::size_t i = 0; i < m; ++i) out[i] = top[i];
}

struct Runner : public RcppParallel::Worker {
  const Prog& p;
  std::size_t n, L;
  double* out;
  Runner(const Prog& p_, std::size_t n_, std::size_t L_, double* out_) : p(p_), n(n_), L(L_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {  // 以列的區段為單位
    std::vector<double> stack(BLOCK * (p.depth + 1));
    for (std::size_t b = begin; b < end; ++b) {
      const std::size_t from = b * BLOCK, m = std::min(BLOCK, n - from);
      for (std::size_t l = 0; l < L; ++l) run_block(p, n, l, from, m, stack.data(), out + l * n + from);
    }
  }
};

void run(const Prog& p, std::size_t n, std::size_t L, double* out) {
  const std::size_t blocks = (n + BLOCK - 1) / BLOCK;
  Runner w(p, n, L, out);
  // 小的式子開執行緒不划算
  if (n * L * p.op.size() < 60000) w(0, blocks);
  else RcppParallel::parallelFor(0, blocks, w, 8);
}

Prog load(const Rcpp::List& prog, const Rcpp::List& values, std::size_t n) {
  Prog p;
  p.op = Rcpp::as<std::vector<int>>(prog["op"]);
  p.arg = Rcpp::as<std::vector<int>>(prog["arg"]);
  p.depth = Rcpp::as<int>(prog["depth"]);
  const Rcpp::List leaf = prog["leaf"], cons = prog["cons"], subs = prog["sub"];
  p.hold.reserve(leaf.size());
  for (R_xlen_t j = 0; j < leaf.size(); ++j) {
    const Rcpp::List f = leaf[j];
    const std::string v = Rcpp::as<std::string>(f["var"]);
    const Rcpp::IntegerVector idx = f["idx"];
    p.hold.push_back(Rcpp::as<Rcpp::NumericVector>(values[v]));
    if (p.hold.back().size() != Rcpp::as<int>(f["size"])) Rcpp::stop("jaba.cond: the length of `%s` changed", v);
    p.leaf.push_back({p.hold.back().begin(), idx.begin(), (std::size_t) Rcpp::as<int>(f["rows"]),
                      (std::size_t) Rcpp::as<int>(f["cols"])});
  }
  for (R_xlen_t j = 0; j < cons.size(); ++j) {
    const Rcpp::List f = cons[j];
    const Rcpp::NumericVector x = f["x"];
    p.cons.push_back({x.begin(), nullptr, (std::size_t) Rcpp::as<int>(f["rows"]), (std::size_t) Rcpp::as<int>(f["cols"])});
  }
  p.sub_val.resize(subs.size());
  for (R_xlen_t j = 0; j < subs.size(); ++j) {  // 逐列化簡：sum 或 prod
    const Rcpp::List f = subs[j];
    const Rcpp::List inner = f["prog"];
    const std::size_t L = Rcpp::as<int>(inner["L"]);
    const bool prod = Rcpp::as<int>(f["prod"]) == 1;
    const Prog q = load(inner, values, n);
    std::vector<double> tmp(n * L);
    run(q, n, L, tmp.data());
    std::vector<double>& s = p.sub_val[j];
    s.assign(tmp.begin(), tmp.begin() + n);
    for (std::size_t l = 1; l < L; ++l) {
      const double* t = tmp.data() + l * n;
      if (prod) for (std::size_t i = 0; i < n; ++i) s[i] *= t[i];
      else for (std::size_t i = 0; i < n; ++i) s[i] += t[i];
    }
  }
  return p;
}

}  // namespace

// [[Rcpp::export(.expr_eval)]]
Rcpp::NumericVector expr_eval(const Rcpp::List& prog, const Rcpp::List& values, int n) {
  const int L = Rcpp::as<int>(prog["L"]);
  Rcpp::NumericVector out(Rcpp::no_init((R_xlen_t) n * L));
  const Prog p = load(prog, values, n);
  run(p, n, L, out.begin());
  if (L > 1) out.attr("dim") = Rcpp::IntegerVector::create(n, L);
  return out;
}

// 名目題目被選到那一類的對數機率：z 是 n × K，log P(k) = z_k - logsumexp(z)
struct CatLL : public RcppParallel::Worker {
  const RcppParallel::RMatrix<double> z;
  const RcppParallel::RVector<double> x;
  RcppParallel::RVector<double> out;
  CatLL(const Rcpp::NumericMatrix& z_, const Rcpp::NumericVector& x_, Rcpp::NumericVector& out_) : z(z_), x(x_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const std::size_t n = z.nrow(), K = z.ncol();
    const double* p = z.begin();
    for (std::size_t r = begin; r < end; ++r) {
      const double xr = x[r];
      if (!std::isfinite(xr) || xr != std::floor(xr) || xr < 1 || xr > (double) K) {
        out[r] = libjaba::neg_inf;
        continue;
      }
      double m = p[r], s = 0.0;
      for (std::size_t k = 1; k < K; ++k) m = std::max(m, p[r + k * n]);
      if (!std::isfinite(m)) { out[r] = libjaba::neg_inf; continue; }
      for (std::size_t k = 0; k < K; ++k) s += std::exp(p[r + k * n] - m);
      out[r] = p[r + ((std::size_t) xr - 1) * n] - m - std::log(s);
    }
  }
};

// [[Rcpp::export(.cat_loglik)]]
Rcpp::NumericVector cat_loglik(const Rcpp::NumericMatrix& z, const Rcpp::NumericVector& x) {
  if (x.size() != z.nrow()) Rcpp::stop("x and z differ in length");
  Rcpp::NumericVector out(Rcpp::no_init(z.nrow()));
  CatLL w(z, x, out);
  RcppParallel::parallelFor(0, z.nrow(), w, 1024);
  return out;
}

// 次序與部分給分題目被選到那一類的對數機率，每列一個（.ordinal_loglik_nodes 的單節點、多緒版）
struct OrdinalLL : public RcppParallel::Worker {
  const int type;
  const arma::vec &eta, &x;
  const arma::mat &cut, &disc;
  double* out;
  OrdinalLL(int type_, const arma::vec& eta_, const arma::mat& cut_, const arma::mat& disc_, const arma::vec& x_, double* out_)
      : type(type_), eta(eta_), x(x_), cut(cut_), disc(disc_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    const arma::uword n = eta.n_elem, L = cut.n_cols;
    const bool full = disc.n_cols == L && disc.n_rows == n, row = disc.n_cols == 1 && disc.n_rows == n;
    const long ds = disc.n_cols == L ? (long) disc.n_rows : 0;
    for (std::size_t r = begin; r < end; ++r) {
      const double xr = x[r];
      if (!std::isfinite(xr) || xr != std::floor(xr) || xr < 1 || xr > (double) L + 1) {
        out[r] = libjaba::neg_inf;
        continue;
      }
      const double* d = full || row ? &disc(r, 0) : &disc(0, 0);
      out[r] = libjaba::ordinal_logp<PM>(type, eta[r], &cut(r, 0), (long) n, d, ds, (int) L, (int) xr);
    }
  }
};

// [[Rcpp::export(.ordinal_loglik)]]
Rcpp::NumericVector ordinal_loglik(int type, const arma::vec& eta, const arma::mat& cut, const arma::mat& disc,
                                   const arma::vec& x) {
  if (cut.n_rows != eta.n_elem || x.n_elem != eta.n_elem) Rcpp::stop("eta, cut and x differ in length");
  Rcpp::NumericVector out(Rcpp::no_init(eta.n_elem));
  OrdinalLL w(type, eta, cut, disc, x, out.begin());
  RcppParallel::parallelFor(0, eta.n_elem, w, 1024);
  return out;
}

// ---- 融合的迴圈：求值、每列的量、逐組加總 ---------------------------------------------
// 每列的中間結果放在主執行緒保留的暫存區（不用每次配置，也不回到 R）。
// 執行緒只算自己的列，加總依列的順序單緒做，所以結果和執行緒數無關

static double* scratch(int which, std::size_t n) {
  static std::vector<double> buf[2];
  if (buf[which].size() < n) buf[which].resize(n);
  return buf[which].data();
}

// 一個引數：編譯過的程式，或現成的值（1 或 n 列，1 或 L 欄）
struct Arg {
  bool compiled = false;
  Prog prog;
  Source src{nullptr, nullptr, 1, 1};
  Rcpp::NumericVector hold;
  std::size_t L = 1;
  Arg() {}
  Arg(const Rcpp::List& a, const Rcpp::List& values, std::size_t n) {
    if (a.containsElementNamed("prog")) {
      compiled = true;
      const Rcpp::List p = a["prog"];
      prog = load(p, values, n);
      L = Rcpp::as<int>(p["L"]);
    } else {
      hold = Rcpp::as<Rcpp::NumericVector>(a["x"]);
      src = {hold.begin(), nullptr, (std::size_t) Rcpp::as<int>(a["rows"]), (std::size_t) Rcpp::as<int>(a["cols"])};
      if ((src.rows != 1 && src.rows != n) || (std::size_t) hold.size() != src.rows * src.cols) Rcpp::stop("jaba.cond: bad argument shape");
      L = src.cols;
    }
  }
  std::size_t depth() const { return compiled ? prog.depth + 1 : 1; }
  void block(std::size_t n, std::size_t l, std::size_t from, std::size_t m, double* stack, double* out) const {
    if (compiled) run_block(prog, n, l, from, m, stack, out);
    else fetch(src, n, l, from, m, out);
  }
};

static void run_rows(std::size_t n, RcppParallel::Worker& w) {
  const std::size_t blocks = (n + BLOCK - 1) / BLOCK;
  if (n < 4 * BLOCK) w(0, blocks);
  else RcppParallel::parallelFor(0, blocks, w, 2);
}

// 每列的對數機率。kind 0：logit 二項（args：eta、size），1：probit，2：常態（eta、sd），
// 3：次序與部分給分（eta、cut、disc），4：名目 logit（z）
struct RowLL : public RcppParallel::Worker {
  const int kind, otype;
  const std::vector<Arg>& a;
  const double* y;
  const std::size_t n;
  double* out;
  RowLL(int kind_, int otype_, const std::vector<Arg>& a_, const double* y_, std::size_t n_, double* out_)
      : kind(kind_), otype(otype_), a(a_), y(y_), n(n_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    std::size_t depth = 1, cols = 0;
    for (const Arg& x : a) { depth = std::max(depth, x.depth()); cols += x.L; }
    std::vector<double> stack(BLOCK * depth), val(BLOCK * cols);
    for (std::size_t b = begin; b < end; ++b) {
      const std::size_t from = b * BLOCK, m = std::min(BLOCK, n - from);
      const double* v[3] = {nullptr, nullptr, nullptr};
      double* to = val.data();
      for (std::size_t j = 0; j < a.size(); ++j) {
        v[j] = to;
        for (std::size_t l = 0; l < a[j].L; ++l, to += BLOCK) a[j].block(n, l, from, m, stack.data(), to);
      }
      for (std::size_t i = 0; i < m; ++i) out[from + i] = one(i, y[from + i], v);
    }
  }
  inline double one(std::size_t i, double yi, const double* const* v) const {
    if (kind == 0) {
      const double s = v[1][i];
      return libjaba::lpmf_binomial_logit(yi, s, v[0][i], s == 1.0 ? 0.0 : PM::lchoose(s, yi));
    }
    if (kind == 1) return libjaba::lpmf_bernoulli_probit<PM>(yi, v[0][i]);
    if (kind == 2) return libjaba::lpdf_normal(yi, v[0][i], v[1][i]);
    const std::size_t L = a[kind == 3 ? 1 : 0].L, K = kind == 3 ? L + 1 : L;
    if (!std::isfinite(yi) || yi != std::floor(yi) || yi < 1 || yi > (double) K) return libjaba::neg_inf;
    if (kind == 3) {
      return libjaba::ordinal_logp<PM>(otype, v[0][i], v[1] + i, (long) BLOCK, v[2] + i, a[2].L == 1 ? 0 : (long) BLOCK,
                                       (int) L, (int) yi);
    }
    const double* z = v[0] + i;
    double top = z[0], s = 0.0;
    for (std::size_t k = 1; k < K; ++k) top = std::max(top, z[k * BLOCK]);
    if (!std::isfinite(top)) return libjaba::neg_inf;
    for (std::size_t k = 0; k < K; ++k) s += std::exp(z[k * BLOCK] - top);
    return z[((std::size_t) yi - 1) * BLOCK] - top - std::log(s);
  }
};

// 對數機率依 group 加總（NA 的列略過）
// [[Rcpp::export(.loglik_by)]]
Rcpp::NumericVector loglik_by(int kind, int otype, const Rcpp::List& args, const Rcpp::List& values,
                              const Rcpp::NumericVector& y, const Rcpp::IntegerVector& group, int n_group) {
  const std::size_t n = y.size();
  if ((std::size_t) group.size() != n) Rcpp::stop("loglik_by: y and group differ in length");
  std::vector<Arg> a;
  for (R_xlen_t j = 0; j < args.size(); ++j) a.emplace_back(Rcpp::as<Rcpp::List>(args[j]), values, n);
  if (kind == 3 && a[2].L != 1 && a[2].L != a[1].L) Rcpp::stop("loglik_by: disc and cut differ in length");
  double* ll = scratch(0, n);
  RowLL w(kind, otype, a, y.begin(), n, ll);
  run_rows(n, w);
  Rcpp::NumericVector out(n_group);
  double* o = out.begin();
  for (std::size_t i = 0; i < n; ++i) {
    const int g = group[i];
    if (g == NA_INTEGER) continue;
    if (g < 1 || g > n_group) Rcpp::stop("loglik_by: group out of range");
    o[g - 1] += ll[i];
  }
  return out;
}

// 常態區塊一個子宣告的精確度與線性項，逐元素加總。線性預測式是 c0 + c1 x：
// eta0、eta1 是同一個式子在 x = 0 與 x = 1 時的值，c0 = eta0，c1 = eta1 - eta0。
// kind 0：logit（a1 = size，aug = PG 變數），1：probit（aug = 潛在反應），2：常態（a1 = 變異數）
struct NormalRows : public RcppParallel::Worker {
  const int kind;
  const std::size_t n;
  const Arg &eta0, &eta1, &a1;
  const double *y, *aug, *w;
  const bool one;
  double *pr, *nm;
  NormalRows(int kind_, std::size_t n_, const Arg& eta0_, const Arg& eta1_, const Arg& a1_, const double* y_,
             const double* aug_, const double* w_, bool one_, double* pr_, double* nm_)
      : kind(kind_), n(n_), eta0(eta0_), eta1(eta1_), a1(a1_), y(y_), aug(aug_), w(w_), one(one_), pr(pr_), nm(nm_) {}
  void operator()(std::size_t begin, std::size_t end) {
    std::vector<double> stack(BLOCK * std::max(std::max(eta0.depth(), eta1.depth()), a1.depth()));
    double e0[BLOCK], e1[BLOCK], s[BLOCK];
    for (std::size_t blk = begin; blk < end; ++blk) {
      const std::size_t from = blk * BLOCK, m = std::min(BLOCK, n - from);
      eta0.block(n, 0, from, m, stack.data(), e0);
      eta1.block(n, 0, from, m, stack.data(), e1);
      a1.block(n, 0, from, m, stack.data(), s);
      for (std::size_t i = 0; i < m; ++i) {
        const std::size_t r = from + i;
        const double wi = one ? w[0] : w[r], c0 = e0[i], b = e1[i] - e0[i];
        if (kind == 0) {
          pr[r] = wi * aug[r] * (b * b);
          nm[r] = wi * b * ((y[r] - s[i] / 2.0) - aug[r] * c0);
        } else if (kind == 1) {
          pr[r] = wi * (b * b);
          nm[r] = wi * b * (aug[r] - c0);
        } else {
          pr[r] = wi * (b * b) / s[i];
          nm[r] = wi * b * (y[r] - c0) / s[i];
        }
      }
    }
  }
};

// [[Rcpp::export(.normal_part)]]
Rcpp::List normal_part(int kind, const Rcpp::List& eta0, const Rcpp::List& eta1, const Rcpp::List& a1,
                       const Rcpp::List& values0, const Rcpp::List& values1, const Rcpp::NumericVector& y,
                       const Rcpp::NumericVector& aug, const Rcpp::NumericVector& w, const Rcpp::IntegerVector& elem,
                       int n_elem) {
  const std::size_t n = elem.size();
  if ((w.size() != 1 && (std::size_t) w.size() != n) || (kind != 2 && (std::size_t) aug.size() != n) ||
      (std::size_t) y.size() != n) {
    Rcpp::stop("normal_part: lengths differ");
  }
  const Arg e0(eta0, values0, n), e1(eta1, values1, n), s(a1, values0, n);
  double *pr = scratch(0, n), *nm = scratch(1, n);
  NormalRows rows(kind, n, e0, e1, s, y.begin(), aug.begin(), w.begin(), w.size() == 1, pr, nm);
  run_rows(n, rows);
  Rcpp::NumericVector prec(n_elem), num(n_elem);
  double *P = prec.begin(), *N = num.begin();
  for (std::size_t i = 0; i < n; ++i) {
    const int e = elem[i];
    if (e == NA_INTEGER) continue;
    if (e < 1 || e > n_elem) Rcpp::stop("normal_part: element out of range");
    P[e - 1] += pr[i];
    N[e - 1] += nm[i];
  }
  return Rcpp::List::create(Rcpp::Named("prec") = prec, Rcpp::Named("num") = num);
}

// 類別概似與梯度一次算完（Newton 提議的 MH 用）。類別 k 的線性預測 z_k 由引數組成：
// 部分給分是 sum_{h<=k} disc_h (eta - cut_h)，名目 logit 就是 z。第 j 個方向把每組的第 j 個參數
// 加上 h，只重算讀到它的引數，dz_k = (z_k' - z_k) / h。z 對參數是一次式時這個差分沒有截斷誤差。
// 每列的分數是 sum_k (1[y = k] - p_k) dz_k，指數與對數每列只算一次，和方向數無關
struct RowScore : public RcppParallel::Worker {
  const int kind;
  const std::vector<Arg>& a;
  const std::vector<std::vector<int>>& at;  // at[j][i]：方向 j 的第 i 個引數在 moved 的位置，-1 表示沒變
  const std::vector<Arg>& moved;
  const double* y;
  const std::size_t n, J, K;
  const double h;
  double* out;                               // n × (1 + J)
  RowScore(int kind_, const std::vector<Arg>& a_, const std::vector<std::vector<int>>& at_, const std::vector<Arg>& moved_,
           const double* y_, std::size_t n_, std::size_t K_, double h_, double* out_)
      : kind(kind_), a(a_), at(at_), moved(moved_), y(y_), n(n_), J(at_.size()), K(K_), h(h_), out(out_) {}
  void logits(const double* const* v, const std::size_t* L, std::size_t m, double* z) const {
    if (kind == 4) {
      std::copy_n(v[0], K * BLOCK, z);
      return;
    }
    std::fill_n(z, m, 0.0);
    for (std::size_t k = 1; k < K; ++k) {
      const double *eta = v[0], *cut = v[1] + (k - 1) * BLOCK, *disc = v[2] + (L[2] == 1 ? 0 : (k - 1) * BLOCK);
      const double* before = z + (k - 1) * BLOCK;
      double* now = z + k * BLOCK;
      for (std::size_t i = 0; i < m; ++i) now[i] = before[i] + disc[i] * (eta[i] - cut[i]);
    }
  }
  void operator()(std::size_t begin, std::size_t end) {
    std::size_t depth = 1, cols = 0, L[3] = {1, 1, 1};
    for (std::size_t i = 0; i < a.size(); ++i) { depth = std::max(depth, a[i].depth()); cols += a[i].L; L[i] = a[i].L; }
    for (const Arg& x : moved) depth = std::max(depth, x.depth());
    std::vector<double> stack(BLOCK * depth), base(BLOCK * cols), bump(BLOCK * cols), z(BLOCK * K), z1(BLOCK * K), p(BLOCK * K);
    for (std::size_t b = begin; b < end; ++b) {
      const std::size_t from = b * BLOCK, m = std::min(BLOCK, n - from);
      const double* v[3] = {nullptr, nullptr, nullptr};
      double* to = base.data();
      for (std::size_t i = 0; i < a.size(); ++i) {
        v[i] = to;
        for (std::size_t l = 0; l < a[i].L; ++l, to += BLOCK) a[i].block(n, l, from, m, stack.data(), to);
      }
      logits(v, L, m, z.data());
      for (std::size_t i = 0; i < m; ++i) {
        const double yi = y[from + i];
        double top = z[i], s = 0.0;
        for (std::size_t k = 1; k < K; ++k) top = std::max(top, z[i + k * BLOCK]);
        for (std::size_t k = 0; k < K; ++k) s += (p[i + k * BLOCK] = std::exp(z[i + k * BLOCK] - top));
        for (std::size_t k = 0; k < K; ++k) p[i + k * BLOCK] /= s;
        const bool ok = std::isfinite(yi) && yi == std::floor(yi) && yi >= 1 && yi <= (double) K;
        out[from + i] = ok ? z[i + ((std::size_t) yi - 1) * BLOCK] - top - std::log(s) : libjaba::neg_inf;
      }
      for (std::size_t j = 0; j < J; ++j) {
        const double* w[3] = {v[0], v[1], v[2]};
        to = bump.data();
        for (std::size_t i = 0; i < a.size(); ++i) {
          if (at[j][i] < 0) continue;
          w[i] = to;
          for (std::size_t l = 0; l < a[i].L; ++l, to += BLOCK) moved[at[j][i]].block(n, l, from, m, stack.data(), to);
        }
        logits(w, L, m, z1.data());
        double* g = out + (j + 1) * n + from;
        std::fill_n(g, m, 0.0);
        for (std::size_t k = 0; k < K; ++k) {
          const double *zk = z.data() + k * BLOCK, *z1k = z1.data() + k * BLOCK, *pk = p.data() + k * BLOCK;
          for (std::size_t i = 0; i < m; ++i) g[i] += ((y[from + i] == (double) (k + 1)) - pk[i]) * (z1k[i] - zk[i]);
        }
        for (std::size_t i = 0; i < m; ++i) g[i] /= h;
      }
    }
  }
};

// 累積模型（kind 5：logit，6：probit）：每列只用到上下兩個切點。引數是 eta、cut
struct RowCum : public RcppParallel::Worker {
  const bool logit;
  const std::vector<Arg>& a;
  const std::vector<std::vector<int>>& at;
  const std::vector<Arg>& moved;
  const double* y;
  const std::size_t n, J, L;
  const double h;
  double* out;
  RowCum(int kind, const std::vector<Arg>& a_, const std::vector<std::vector<int>>& at_, const std::vector<Arg>& moved_,
         const double* y_, std::size_t n_, double h_, double* out_)
      : logit(kind == 5), a(a_), at(at_), moved(moved_), y(y_), n(n_), J(at_.size()), L(a_[1].L), h(h_), out(out_) {}
  void operator()(std::size_t begin, std::size_t end) {
    std::size_t depth = 1;
    for (const Arg& x : a) depth = std::max(depth, x.depth());
    for (const Arg& x : moved) depth = std::max(depth, x.depth());
    std::vector<double> stack(BLOCK * depth), base(BLOCK * (1 + L)), bump(BLOCK * (1 + L)), sa(BLOCK), sb(BLOCK);
    std::vector<int> k(BLOCK);
    for (std::size_t b = begin; b < end; ++b) {
      const std::size_t from = b * BLOCK, m = std::min(BLOCK, n - from);
      double *eta = base.data(), *cut = eta + BLOCK;
      a[0].block(n, 0, from, m, stack.data(), eta);
      for (std::size_t l = 0; l < L; ++l) a[1].block(n, l, from, m, stack.data(), cut + l * BLOCK);
      for (std::size_t i = 0; i < m; ++i) {
        const double yi = y[from + i];
        const bool ok = std::isfinite(yi) && yi == std::floor(yi) && yi >= 1 && yi <= (double) (L + 1);
        k[i] = ok ? (int) yi : 0;
        sa[i] = sb[i] = 0.0;
        if (!ok) { out[from + i] = libjaba::neg_inf; continue; }
        const bool ha = k[i] > 1, hb = k[i] <= (int) L;
        const libjaba::CumTerms t = libjaba::cum_terms<PM>(logit, ha, hb, ha ? cut[i + (k[i] - 2) * BLOCK] - eta[i] : 0.0,
                                                           hb ? cut[i + (k[i] - 1) * BLOCK] - eta[i] : 0.0);
        out[from + i] = t.logp;
        sa[i] = t.sa;
        sb[i] = t.sb;
      }
      for (std::size_t j = 0; j < J; ++j) {
        double* g = out + (j + 1) * n + from;
        std::fill_n(g, m, 0.0);
        if (at[j][0] >= 0) {
          moved[at[j][0]].block(n, 0, from, m, stack.data(), bump.data());
          for (std::size_t i = 0; i < m; ++i) g[i] -= (sa[i] + sb[i]) * (bump[i] - eta[i]);
        }
        if (at[j][1] >= 0) {
          for (std::size_t l = 0; l < L; ++l) moved[at[j][1]].block(n, l, from, m, stack.data(), bump.data() + l * BLOCK);
          for (std::size_t i = 0; i < m; ++i) {
            if (k[i] > 1) g[i] += sa[i] * (bump[i + (k[i] - 2) * BLOCK] - cut[i + (k[i] - 2) * BLOCK]);
            if (k[i] >= 1 && k[i] <= (int) L) g[i] += sb[i] * (bump[i + (k[i] - 1) * BLOCK] - cut[i + (k[i] - 1) * BLOCK]);
          }
        }
        for (std::size_t i = 0; i < m; ++i) g[i] /= h;
      }
    }
  }
};

// 回傳 n_group × (1 + J)：對數概似與各方向的導數，依 group 加總
// [[Rcpp::export(.score_by)]]
Rcpp::NumericMatrix score_by(int kind, const Rcpp::List& args, const Rcpp::List& values, const Rcpp::List& moved_args,
                             const Rcpp::List& moved_values, double h, const Rcpp::NumericVector& y,
                             const Rcpp::IntegerVector& group, int n_group) {
  const std::size_t n = y.size(), J = moved_args.size();
  if ((std::size_t) group.size() != n) Rcpp::stop("score_by: y and group differ in length");
  std::vector<Arg> a, moved;
  for (R_xlen_t i = 0; i < args.size(); ++i) a.emplace_back(Rcpp::as<Rcpp::List>(args[i]), values, n);
  if (kind == 3 && a[2].L != 1 && a[2].L != a[1].L) Rcpp::stop("score_by: disc and cut differ in length");
  std::vector<std::vector<int>> at(J, std::vector<int>(a.size(), -1));
  for (std::size_t j = 0; j < J; ++j) {
    const Rcpp::List mj = moved_args[j], vj = moved_values[j];
    for (std::size_t i = 0; i < a.size(); ++i) {
      if (Rf_isNull(mj[i])) continue;
      at[j][i] = (int) moved.size();
      moved.emplace_back(Rcpp::as<Rcpp::List>(mj[i]), vj, n);
      if (moved.back().L != a[i].L) Rcpp::stop("score_by: an argument changed its number of columns");
    }
  }
  double* rows = scratch(0, n * (1 + J));
  if (kind >= 5) {
    RowCum w(kind, a, at, moved, y.begin(), n, h, rows);
    run_rows(n, w);
  } else {
    RowScore w(kind, a, at, moved, y.begin(), n, kind == 3 ? a[1].L + 1 : a[0].L, h, rows);
    run_rows(n, w);
  }
  Rcpp::NumericMatrix out(n_group, 1 + J);
  for (std::size_t c = 0; c <= J; ++c) {
    double* o = out.begin() + c * n_group;
    const double* r = rows + c * n;
    for (std::size_t i = 0; i < n; ++i) {
      const int g = group[i];
      if (g == NA_INTEGER) continue;
      if (g < 1 || g > n_group) Rcpp::stop("score_by: group out of range");
      o[g - 1] += r[i];
    }
  }
  return out;
}
