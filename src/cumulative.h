// 累積模型（GRM）一列的對數機率與導數：P = F(b) - F(a)，b 是上切點減 eta，a 是下切點減 eta。
// 最低一類沒有 a，最高一類沒有 b。logP 對 (a, b) 是凹函數，所以負的二階導數矩陣半正定。
#ifndef JABA_COND_CUMULATIVE_H
#define JABA_COND_CUMULATIVE_H

#include <cmath>
#include <libjaba.hpp>

struct CumTerms {
  double logp, sa, sb;        // sa = dlogP/da，sb = dlogP/db
  double haa, hbb, hab;       // 二階導數
};

template <class M>
inline CumTerms cum_terms(bool logit, bool has_a, bool has_b, double a, double b) {
  CumTerms o = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (has_a && has_b && !(b > a)) {
    o.logp = libjaba::neg_inf;
    return o;
  }
  if (logit) {
    // F(b) - F(a) = (e^b - e^a) / ((1 + e^b)(1 + e^a))，兩個 softplus 就夠，尾端不相消
    const double pa = has_a ? libjaba::softplus(a) : 0.0, pb = has_b ? libjaba::softplus(b) : 0.0;
    const double Fa = has_a ? std::exp(a - pa) : 0.0, Fb = has_b ? std::exp(b - pb) : 1.0;
    if (!has_a) {
      o.logp = b - pb;
      o.sb = std::exp(-pb);
    } else if (!has_b) {
      o.logp = -pa;
      o.sa = -Fa;
    } else {
      const double d = b - a, gap = -std::expm1(-d), r = std::exp(pa - pb);
      o.logp = b - pb - pa + std::log(gap);
      o.sb = r / gap;
      o.sa = -std::exp(-d) / (r * gap);
    }
    o.haa = o.sa * (1.0 - 2.0 * Fa) - o.sa * o.sa;
    o.hbb = o.sb * (1.0 - 2.0 * Fb) - o.sb * o.sb;
  } else {
    if (!has_a) o.logp = M::pnorm(b, true, true);
    else if (!has_b) o.logp = M::pnorm(a, false, true);
    else {
      const bool up = a > 0;
      const double big = up ? M::pnorm(a, false, true) : M::pnorm(b, true, true);
      const double small = up ? M::pnorm(b, false, true) : M::pnorm(a, true, true);
      o.logp = big + std::log1p(-std::exp(small - big));
    }
    const double c = -0.9189385332046727418;  // -log(2 pi) / 2
    if (has_a) o.sa = -std::exp(c - 0.5 * a * a - o.logp);
    if (has_b) o.sb = std::exp(c - 0.5 * b * b - o.logp);
    o.haa = has_a ? -a * o.sa - o.sa * o.sa : 0.0;
    o.hbb = has_b ? -b * o.sb - o.sb * o.sb : 0.0;
  }
  o.hab = -o.sa * o.sb;
  return o;
}

#endif
