#ifndef WALK_CTMC_COMMON_H
#define WALK_CTMC_COMMON_H

// Pieces shared by the likelihood (ctmc_n2ll_arma.cpp, ctmc_n2ll_joint.cpp),
// prediction (ctmc_predict_arma.cpp) and matrix-exponential (v_exp_Q_t.cpp) code.

#include "walk_types.h"

// Rate matrix for either model form (1 = "mult", 2 = "sde"). The R form "logistic" is form 1 with
// link_m = 3 (logistic movement link) and norm = false. sde_a: drift transform of "sde"
// (0 = hard plus, the default; a > 0 = soft plus with scale a).
inline arma::sp_mat build_Q(const arma::umat& from_to, const arma::vec& Xb_q_r,
                            const arma::vec& Xb_q_m, const arma::vec& hij, int ns,
                            int link_r, double a_r, double l_r, double u_r,
                            int link_m, double a_m, int form, double k, bool norm,
                            double clip, double sde_a = 0.0) {
  if (form == 1)
    return load_Q(from_to, Xb_q_r, Xb_q_m, ns, link_r, a_r, l_r, u_r, link_m, a_m, norm, clip);
  return load_Q_sde(from_to, Xb_q_r, Xb_q_m, hij, ns, k, clip, sde_a);
}

// Observation update with the outlier mixture:  v <- v % ((1-p) L_i) + (p/ns) v.
// An observation with no information (all-zero L_i) leaves v unchanged.
inline void emission_update(arma::rowvec& v, const arma::sp_mat& Li, double p, int ns) {
  if (arma::accu(Li) > 0) v = v % ((1.0 - p) * Li) + (p / ns) * v;
}

// Poisson truncation window [m_lower, m] for uniformization rate alpha at
// tolerance tol. Uses a per-tail tolerance of tol / 4 (clamped at 1e-15) so the
// two-sided window and step-adaptive local rate stay within O(tol) of the exact
// exponential. Walks outward from the mode with geometric tail bounds
// (sum_{n>m} p_n <= p_{m+1} / (1 - alpha/(m+2)); sum_{n<L} p_n <= p_{L-1} / (1 - (L-1)/alpha)),
// so it costs one lgamma call and O(sqrt(alpha)) multiplications instead of summing
// the series from n = 0 (which lost the lower tail to cancellation for large alpha).
// Identical to moveMMPP's mmpp_common.h::poisson_window().
inline void poisson_window(double alpha, double tol, int& m_lower, int& m) {
  if (!(alpha > 0.0)) { m_lower = 0; m = 0; return; }
  const double tw = std::max(0.25 * tol, 1e-15);
  const int mode = (int)std::floor(alpha);
  const double la = std::log(alpha);
  const double p_mode = std::exp(mode * la - alpha - std::lgamma(mode + 1.0));
  m = mode;
  double p_cur = p_mode;
  while (m < 10000000) {
    const double p_next = p_cur * (alpha / (double)(m + 1));
    const double r = alpha / (double)(m + 2);
    if (p_next <= tw * (1.0 - r)) break;
    p_cur = p_next;
    ++m;
  }
  m_lower = 0;
  if (mode > 0) {
    p_cur = p_mode;
    for (int L = mode; L > 0; --L) {
      const double p_prev = p_cur * ((double)L / alpha);
      const double r = (double)(L - 1) / alpha;
      if (r < 1.0 && p_prev <= tw * (1.0 - r)) { m_lower = L; break; }
      p_cur = p_prev;
    }
  }

  // One extra term on each side (same as ctmcCore >= 0.1.1). The loops above stop at the first
  // index whose tail BOUND meets tw, so the actual missed mass is often close to tw. 
  // The cost is two more terms per step.
  ++m;
  if (m_lower > 0) --m_lower;
}

// Poisson weight p_n for the propagation loops, computed incrementally
// (p_n = p_{n-1} * alpha / n) with an exact exp/lgamma refresh at the first
// term and every 128 terms to bound round-off. `pn` carries the previous weight.
inline double poisson_weight_next(int n, int m_lower, double alpha, double la, double pn) {
  if (n == m_lower || ((n - m_lower) & 127) == 0)
    return std::exp(n * la - alpha - std::lgamma(n + 1.0));
  return pn * (alpha / (double)n);
}

// Upper truncation point for a RELATIVE accuracy requirement: the smallest m >= floor(alpha)
// whose Poisson upper tail sum_{n>m} p_n is below exp(log_tol), using the bound
// sum_{n>m} p_n <= p_{m+1} / (1 - alpha/(m+2)) (valid for m + 2 > alpha). Works for any log_tol
// (e.g. log(1e-250)), unlike poisson_window(), whose 1 - tol test needs tol >~ 1e-15.
inline int poisson_m_upper(double alpha, double log_tol) {
  if (!(alpha > 0.0)) return 0;
  const double la = std::log(alpha);
  int m = (int)std::floor(alpha);
  for (;; ++m) {
    double lp = (m + 1) * la - alpha - std::lgamma(m + 2.0);
    double lb = lp - std::log1p(-alpha / (m + 2.0));
    if (lb < log_tol || m > 10000000) return m;
  }
}

// The truncated series misses at most 2 * tol (4 * tol with step-adaptive coupling) of probability
// mass, which can change an observation's predictive probability u by at most trunc_fac * tol * max_j L_ij.
// If that exceeds kTruncRelTol * u (an observation in the tail of the prediction, e.g. a fast
// displacement, for which the omitted terms are the ones that reach it), the step is recomputed with
// all terms from n = 0 and a tail bound of kTruncRelTol * u / (10 * trunc_fac * max_j L_ij), so tail
// observations never get probability 0 or a badly underestimated value just because the series was
// cut short. Ordinary observations (u >= trunc_fac * tol * max L / kTruncRelTol) are not affected;
// at the switch, -2 log L can change by at most 2 * kTruncRelTol.
const double kTruncRelTol = 1e-6;
const double kTruncMinLogTol = -690.0;   // ~ log(1e-300): give up beyond this (u underflows anyway)

// Validate 0-based segment starts: seg_start[0] == 0, strictly increasing, < N.
inline void check_seg_start(const arma::uvec& seg_start, arma::uword N) {
  if (seg_start.n_elem == 0 || seg_start(0) != 0) Rcpp::stop("seg_start must start at 0");
  for (arma::uword s = 1; s < seg_start.n_elem; ++s)
    if (seg_start(s) <= seg_start(s - 1) || seg_start(s) >= N)
      Rcpp::stop("seg_start must be strictly increasing and < N");
}

// Flat CSR storage of Q (forward: row i = transitions out of i) or Q^T (backward: row i =
// transitions into i), paired with qdiag[i] = |Q_ii| >= 0.
// - prescaled = false (step-adaptive): stores ONLY off-diagonal entries of Q / Q^T so
//   v * (I + Q / alpha_step) evaluates for any local rate without branches in the edge loop.
// - prescaled = true (fixed global alpha_0, e.g. p > 0 & prune == 0): stores P = I + Q / alpha_0
//   (or P^T) including the diagonal entry so the mat-vec runs a single unified loop with no
//   per-edge division or separate diagonal update.
struct QFlat {
  std::vector<arma::uword> rp, ci;
  std::vector<double> v;
};

inline double build_QFlat(const arma::sp_mat& Q_in, std::vector<double>& qdiag,
                          QFlat* fwd, QFlat* bwd, bool prescaled = false) {
  arma::sp_mat Q(Q_in);
  Q.sync();
  const arma::uword ns = Q.n_rows;
  const arma::uword* cp = Q.col_ptrs;
  const arma::uword* ri = Q.row_indices;
  const double* vv = Q.values;

  qdiag.assign(ns, 0.0);
  std::vector<arma::uword> fcnt(fwd ? ns : 0, 0);
  std::vector<arma::uword> bcnt(bwd ? ns : 0, 0);
  for (arma::uword col = 0; col < ns; ++col) {
    for (arma::uword k = cp[col]; k < cp[col + 1]; ++k) {
      arma::uword row = ri[k];
      if (row == col) {
        qdiag[row] = std::max(0.0, -vv[k]);
      } else {
        if (fwd) fcnt[row]++;
        if (bwd) bcnt[col]++;
      }
    }
  }
  double alpha_0 = 0.0;
  for (arma::uword i = 0; i < ns; ++i) alpha_0 = std::max(alpha_0, qdiag[i]);

  const bool add_diag = prescaled && alpha_0 > 0.0;
  const double inv_a0 = add_diag ? (1.0 / alpha_0) : 1.0;

  std::vector<arma::uword> fpos, bpos;
  if (fwd) {
    fwd->rp.assign(ns + 1, 0);
    for (arma::uword i = 0; i < ns; ++i) fwd->rp[i + 1] = fwd->rp[i] + fcnt[i] + (add_diag ? 1 : 0);
    fwd->ci.assign(fwd->rp[ns], 0);
    fwd->v.assign(fwd->rp[ns], 0.0);
    fpos.assign(fwd->rp.begin(), fwd->rp.begin() + ns);
    if (add_diag) {
      for (arma::uword i = 0; i < ns; ++i) {
        arma::uword q = fpos[i]++;
        fwd->ci[q] = i;
        fwd->v[q] = 1.0 - qdiag[i] * inv_a0;
      }
    }
  }
  if (bwd) {
    bwd->rp.assign(ns + 1, 0);
    for (arma::uword i = 0; i < ns; ++i) bwd->rp[i + 1] = bwd->rp[i] + bcnt[i] + (add_diag ? 1 : 0);
    bwd->ci.assign(bwd->rp[ns], 0);
    bwd->v.assign(bwd->rp[ns], 0.0);
    bpos.assign(bwd->rp.begin(), bwd->rp.begin() + ns);
    if (add_diag) {
      for (arma::uword i = 0; i < ns; ++i) {
        arma::uword q = bpos[i]++;
        bwd->ci[q] = i;
        bwd->v[q] = 1.0 - qdiag[i] * inv_a0;
      }
    }
  }
  for (arma::uword col = 0; col < ns; ++col) {
    for (arma::uword k = cp[col]; k < cp[col + 1]; ++k) {
      arma::uword row = ri[k];
      if (row == col) continue;
      const double val = vv[k] * inv_a0;
      if (fwd) {
        arma::uword q = fpos[row]++;
        fwd->ci[q] = col;
        fwd->v[q] = val;
      }
      if (bwd) {
        arma::uword q = bpos[col]++;
        bwd->ci[q] = row;
        bwd->v[q] = val;
      }
    }
  }
  return alpha_0;
}

#endif // WALK_CTMC_COMMON_H
