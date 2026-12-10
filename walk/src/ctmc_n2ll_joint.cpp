// [[Rcpp::depends(RcppArmadillo)]]
#include "ctmc_common.h"
#include <vector>
#include <deque>
#ifdef _OPENMP
#include <omp.h>
#endif

// ===========================================================================
// Joint (multi-individual) CTMC likelihood with support tracking.
//
// The observations of all individuals are stacked in time order *within*
// individual.  `seg_start` gives the (0-based) first observation of every
// independent chain ("segment": an individual, or a burst of an individual
// split at a long gap).  All segments share one rate matrix Q, so this is a
// single joint model with common parameters:
//
//      -2 log L(theta) = sum_k  -2 log L_k(theta)
//
// Each chain starts from `delta` at its first observation.
//
// Two things make this much faster than calling the single-track forward
// algorithm repeatedly:
//
//  (1) Support tracking.  After the observation update the filtered
//      distribution phi is zero outside the support of L_i (the error
//      ellipse).  Each uniformization mat-vec can only spread mass to the
//      neighbors of currently non-zero cells, so we keep an explicit
//      active set and only touch those cells.  This is EXACT (no
//      approximation): cells outside the active set are structurally 0.
//      An optional `prune` threshold drops filtered probabilities below
//      prune * max(phi) (default 0 = exact).
//
//  (2) Segments are independent given theta, so they are evaluated in
//      parallel with OpenMP when available (`nthreads`).
//
// The uniformization matrix P = I + Q/alpha_0 is built once per call, and
// its transpose is stored in CSC form so that row i of P (the cells that
// cell i can move to) is contiguous in memory.
// ===========================================================================

namespace {

// User interrupts: only the thread that runs R (OpenMP thread 0, or the only thread) asks R
// whether Ctrl-C / Esc was pressed (inside R_ToplevelExec, so R never longjmps out of C++ code);
// it then sets 'abort', which every thread polls and stops at.
void chk_int_fn(void*) { R_CheckUserInterrupt(); }
inline bool user_interrupt() { return R_ToplevelExec(chk_int_fn, NULL) == FALSE; }

struct Ctl {
  volatile int* abort;
  bool main;               // this thread may call R (check for interrupts)
  inline bool stop() { if (main && !*abort && user_interrupt()) *abort = 1; return *abort != 0; }
  double max_at;           // cap on alpha * dt (expected uniformized jumps) per step; <= 0: none
  volatile int* over;      // set when a step exceeds max_at (then abort is set too)
  double* over_at;         // the offending alpha * dt (for the error message)
  inline bool cap(double a) {
    if (max_at > 0.0 && a > max_at) { if (!*over) *over_at = a; *over = 1; *abort = 1; return true; }
    return false;
  }
};

struct Workspace {
  std::vector<double> vc, vn, res;          // current, next, accumulated
  std::vector<unsigned int> mark_n, mark_r; // stamps for active sets
  std::vector<arma::uword> act, nact, ract; // active index lists
  std::vector<arma::uword> sav_i;           // copy of phi before a dropping propagate
  std::vector<double> sav_v;
  unsigned int stamp_n = 0, stamp_r = 0;
  explicit Workspace(arma::uword ns)
      : vc(ns, 0.0), vn(ns, 0.0), res(ns, 0.0), mark_n(ns, 0), mark_r(ns, 0) {
    act.reserve(1024); nact.reserve(1024); ract.reserve(1024);
  }
};

// relative accuracy required of each observation's predictive probability when mass is dropped
const double kDropRelTol = 1e-6;
// Mass dropped at an EARLIER step can matter later: an Argos fix with a large error ellipse keeps
// almost all of the prediction, so dropping its far tail passes the per-step test, but a precise
// fix minutes later may lie exactly in that tail. Each step therefore records the (normalised)
// error it may have introduced, e_j = dropped_j * wmax_j / u_j, and its amplification
// a_j = 2 wmax_j / u_j; an observation i is accepted only if the error carried from the last
// kLookback steps, sum_j e_j prod_{l>j} a_l, times wmax_i is below kCarryRelTol * u_i. Otherwise the
// steps since the earliest contributing one are recomputed with drop = 0.
const int kLookback = 4;
const double kCarryRelTol = 1e-4;
struct Ckpt {
  arma::uword step;                 // observation index whose propagation starts from this state
  std::vector<arma::uword> idx;     // phi before that step
  std::vector<double> val;
  double ll;                        // log-likelihood before that step
  double e, amp;
};

// poisson_window(): see ctmc_common.h (shared with v_exp_Q_t.cpp so results match).

// phi (given by values ws.vc on index list ws.act) -> phi * exp(Q t)
// stored in ws.res on index list ws.ract.  On exit ws.vc/ws.act are cleared.
// drop > 0: after every uniformization mat-vec, entries below drop / (m * |active set|) are set
// to 0 (m = number of mat-vecs), so at most 'drop' probability mass (phi has mass 1) is removed
// per call -- the same order as the Poisson truncation error 'tol'. Without it the active set
// grows by one ring of neighbors per mat-vec even where the probability is negligible.
// ctl.stop() (user interrupt) makes the series stop early; the result is then discarded.
// log_tol_ext < 0: extended series (see kTruncRelTol): all terms from n = 0 up to
// poisson_m_upper(alpha, log_tol_ext).
// Dense gather fast path when prescaled (p > 0 & prune == 0), drop == 0, and most/all cells
// are active: computes vn[j] = sum_k vc[Pt.ci[k]] * Pt.v[k] with zero stamp tracking.
double propagate_dense(Workspace& ws, const QFlat& Pt, double alpha_0, double t, double tol,
                       Ctl& ctl, double log_tol_ext) {
  const arma::uword ns = ws.vc.size();
  ws.ract.clear();
  ++ws.stamp_r;
  double* vc = ws.vc.data();
  double* vn = ws.vn.data();
  double* res = ws.res.data();
  if (t <= 0.0 || alpha_0 <= 0.0) {
    for (arma::uword i : ws.act) {
      res[i] = vc[i]; ws.mark_r[i] = ws.stamp_r; ws.ract.push_back(i); vc[i] = 0.0;
    }
    ws.act.clear();
    return 0.0;
  }
  const arma::uword* Trp = Pt.rp.data();
  const arma::uword* Tci = Pt.ci.data();
  const double* Tv = Pt.v.data();
  double alpha = alpha_0 * t;
  int m_lower, m;
  if (log_tol_ext < 0.0) { m_lower = 0; m = poisson_m_upper(alpha, log_tol_ext); }
  else poisson_window(alpha, tol, m_lower, m);
  if (ctl.cap(alpha)) { m_lower = 0; m = 0; }   // runaway rate: see max_unif
  double la = std::log(alpha);
  double pn = 0.0;

  for (int n = 0; n <= m; ++n) {
    if (n >= m_lower) {
      pn = poisson_weight_next(n, m_lower, alpha, la, pn);
      for (arma::uword i = 0; i < ns; ++i) res[i] += pn * vc[i];
    }
    if (n < m) {
      for (arma::uword j = 0; j < ns; ++j) {
        double acc = 0.0;
        for (arma::uword k = Trp[j]; k < Trp[j + 1]; ++k) acc += vc[Tci[k]] * Tv[k];
        vn[j] = acc;
      }
      std::swap(ws.vc, ws.vn);
      vc = ws.vc.data();
      vn = ws.vn.data();
      if ((n & 63) == 63 && ctl.stop()) break;
    }
  }
  std::fill(ws.vc.begin(), ws.vc.end(), 0.0);
  std::fill(ws.vn.begin(), ws.vn.end(), 0.0);
  ws.act.clear();
  unsigned int* mr = ws.mark_r.data();
  const unsigned int str = ws.stamp_r;
  for (arma::uword i = 0; i < ns; ++i) {
    if (res[i] > 0.0) { mr[i] = str; ws.ract.push_back(i); }
  }
  return 0.0;
}

// Fast path for fixed global rate (p > 0 & prune == 0): P = I + Q / alpha_0 pre-scaled in Q.
double propagate_prescaled(Workspace& ws, const QFlat& Q, const QFlat* Qb,
                           double alpha_0, double t, double tol, double drop,
                           Ctl& ctl, double log_tol_ext) {
  if (drop == 0.0 && Qb != nullptr && ws.act.size() * 2 >= ws.vc.size()) {
    return propagate_dense(ws, *Qb, alpha_0, t, tol, ctl, log_tol_ext);
  }
  const arma::uword* Pcp = Q.rp.data();
  const arma::uword* Pri = Q.ci.data();
  const double* Pv = Q.v.data();
  double dropped = 0.0;
  ws.ract.clear();
  ++ws.stamp_r;
  if (t <= 0.0 || alpha_0 <= 0.0) {
    for (arma::uword i : ws.act) {
      ws.res[i] = ws.vc[i];
      ws.mark_r[i] = ws.stamp_r;
      ws.ract.push_back(i);
      ws.vc[i] = 0.0;
    }
    ws.act.clear();
    return 0.0;
  }
  double alpha = alpha_0 * t;
  int m_lower, m;
  if (log_tol_ext < 0.0) { m_lower = 0; m = poisson_m_upper(alpha, log_tol_ext); }
  else poisson_window(alpha, tol, m_lower, m);
  if (ctl.cap(alpha)) { m_lower = 0; m = 0; }   // runaway rate: see max_unif
  double la = std::log(alpha);
  double pn = 0.0;

  for (int n = 0; n <= m; ++n) {
    if (n >= m_lower) {
      pn = poisson_weight_next(n, m_lower, alpha, la, pn);
      for (arma::uword i : ws.act) {
        if (ws.mark_r[i] != ws.stamp_r) {
          ws.mark_r[i] = ws.stamp_r;
          ws.res[i] = 0.0;
          ws.ract.push_back(i);
        }
        ws.res[i] += pn * ws.vc[i];
      }
    }
    if (n < m) {
      ++ws.stamp_n;
      ws.nact.clear();
      const double* vc = ws.vc.data();
      double* vn = ws.vn.data();
      unsigned int* mn = ws.mark_n.data();
      const unsigned int stn = ws.stamp_n;
      for (arma::uword i : ws.act) {
        const double vi = vc[i];
        for (arma::uword k = Pcp[i]; k < Pcp[i + 1]; ++k) {
          const arma::uword j = Pri[k];
          if (mn[j] != stn) {
            mn[j] = stn;
            vn[j] = 0.0;
            ws.nact.push_back(j);
          }
          vn[j] += vi * Pv[k];
        }
      }
      for (arma::uword i : ws.act) ws.vc[i] = 0.0;
      std::swap(ws.vc, ws.vn);
      std::swap(ws.act, ws.nact);
      if (drop > 0.0 && !ws.act.empty()) {
        const double thr = drop / ((double)std::max(m, 1) * (double)ws.act.size());
        std::size_t w = 0;
        for (std::size_t q = 0; q < ws.act.size(); ++q) {
          arma::uword j = ws.act[q];
          if (ws.vc[j] < thr) { dropped += ws.vc[j]; ws.vc[j] = 0.0; } else ws.act[w++] = j;
        }
        ws.act.resize(w);
      }
      if ((n & 63) == 63 && ctl.stop()) break;
    }
  }
  for (arma::uword i : ws.act) ws.vc[i] = 0.0;
  ws.act.clear();
  return dropped;
}

// Step-adaptive uniformization: phi (ws.vc on ws.act) -> phi * exp(Q t)
// stored in ws.res on ws.ract. On exit ws.vc/ws.act are cleared.
// Uses local rate alpha_step (P = I + Q / alpha_step). If any surviving active cell
// has qdiag[j] > alpha_step, aborts early, clears ws.vc/ws.res, and sets alpha_req
// to the max violated rate so the caller can bump alpha_step and retry.
double propagate(Workspace& ws, const QFlat& Q, const QFlat* Qb, const double* qdiag,
               double alpha_step, double alpha_0, double t, double tol, double drop,
               Ctl& ctl, double log_tol_ext, double& alpha_req, bool prescaled) {
  alpha_req = 0.0;
  if (prescaled) {
    return propagate_prescaled(ws, Q, Qb, alpha_0, t, tol, drop, ctl, log_tol_ext);
  }
  double dropped = 0.0;
  ws.ract.clear();
  ++ws.stamp_r;
  if (t <= 0.0 || alpha_step <= 0.0) {
    for (arma::uword i : ws.act) {
      ws.res[i] = ws.vc[i];
      ws.mark_r[i] = ws.stamp_r;
      ws.ract.push_back(i);
      ws.vc[i] = 0.0;
    }
    ws.act.clear();
    return 0.0;
  }
  const arma::uword* Qrp = Q.rp.data();
  const arma::uword* Qci = Q.ci.data();
  const double* Qv = Q.v.data();
  const double inv_a = 1.0 / alpha_step;
  double alpha = alpha_step * t;
  int m_lower, m;
  if (log_tol_ext < 0.0) { m_lower = 0; m = poisson_m_upper(alpha, log_tol_ext); }
  else poisson_window(alpha, tol, m_lower, m);
  if (ctl.cap(alpha)) { m_lower = 0; m = 0; }   // runaway rate: see max_unif
  double la = std::log(alpha);
  double pn = 0.0;

  for (int n = 0; n <= m; ++n) {
    if (n >= m_lower) {
      pn = poisson_weight_next(n, m_lower, alpha, la, pn);
      for (arma::uword i : ws.act) {
        if (ws.mark_r[i] != ws.stamp_r) {
          ws.mark_r[i] = ws.stamp_r;
          ws.res[i] = 0.0;
          ws.ract.push_back(i);
        }
        ws.res[i] += pn * ws.vc[i];
      }
    }
    if (n < m) {
      ++ws.stamp_n;
      ws.nact.clear();
      const double* vc = ws.vc.data();
      double* vn = ws.vn.data();
      unsigned int* mn = ws.mark_n.data();
      const unsigned int stn = ws.stamp_n;
      for (arma::uword i : ws.act) {
        const double vi = vc[i];
        const double vi_a = vi * inv_a;
        if (mn[i] != stn) {
          mn[i] = stn;
          vn[i] = 0.0;
          ws.nact.push_back(i);
        }
        vn[i] += vi - vi_a * qdiag[i];
        for (arma::uword k = Qrp[i]; k < Qrp[i + 1]; ++k) {
          const arma::uword j = Qci[k];
          if (mn[j] != stn) {
            mn[j] = stn;
            vn[j] = 0.0;
            ws.nact.push_back(j);
          }
          vn[j] += vi_a * Qv[k];
        }
      }
      for (arma::uword i : ws.act) ws.vc[i] = 0.0;
      std::swap(ws.vc, ws.vn);
      std::swap(ws.act, ws.nact);
      double max_viol = 0.0;
      const bool check_viol = (alpha_step < alpha_0);
      if (drop > 0.0 && !ws.act.empty()) {
        const double thr = drop / ((double)std::max(m, 1) * (double)ws.act.size());
        std::size_t w = 0;
        for (std::size_t q = 0; q < ws.act.size(); ++q) {
          arma::uword j = ws.act[q];
          if (ws.vc[j] < thr) {
            dropped += ws.vc[j];
            ws.vc[j] = 0.0;
          } else {
            ws.act[w++] = j;
            if (check_viol && qdiag[j] > alpha_step) max_viol = std::max(max_viol, qdiag[j]);
          }
        }
        ws.act.resize(w);
      } else if (check_viol) {
        for (arma::uword j : ws.act) {
          if (qdiag[j] > alpha_step) max_viol = std::max(max_viol, qdiag[j]);
        }
      }
      if (max_viol > 0.0) {
        for (arma::uword i : ws.act) ws.vc[i] = 0.0;
        for (arma::uword j : ws.ract) ws.res[j] = 0.0;
        ws.act.clear();
        ws.ract.clear();
        alpha_req = max_viol;
        return 0.0;
      }
      if ((n & 63) == 63 && ctl.stop()) break;
    }
  }
  for (arma::uword i : ws.act) ws.vc[i] = 0.0;
  ws.act.clear();
  return dropped;
}

// One independent chain over observations [i0, i1).
double segment_n2ll(arma::uword i0, arma::uword i1, const arma::uword* Lcp,
                    const arma::uword* Lri, const double* Lv,
                    const arma::vec& dt, const arma::rowvec& delta, double p,
                    arma::uword ns, const QFlat& Q, const QFlat* Qb, const double* qdiag,
                    double alpha_0, bool prescaled, double tol, double prune, double drop,
                    Ctl& ctl, std::vector<int>& zobs, Workspace& ws) {
  double ll = 0.0;
  bool full = (p > 0.0);  // outlier mixture => support is everything we reach

  // ---- first observation: phi = delta * L_i (or delta if L_i empty) -----
  {
    ws.act.clear();
    double u = 0.0;
    arma::uword k0 = Lcp[i0], k1 = Lcp[i0 + 1];
    if (k1 > k0 && !full) {
      for (arma::uword k = k0; k < k1; ++k) {
        arma::uword j = Lri[k];
        double val = delta[j] * Lv[k];
        if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); u += val; }
      }
    } else {
      // empty L row, or outlier mixture: start from all of delta
      std::vector<double> Ld;
      if (k1 > k0) { Ld.assign(ns, 0.0); for (arma::uword k = k0; k < k1; ++k) Ld[Lri[k]] = Lv[k]; }
      for (arma::uword j = 0; j < ns; ++j) {
        double val = delta[j];
        if (k1 > k0) val = val * ((1.0 - p) * Ld[j]) + (p / ns) * val;
        if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); u += val; }
      }
    }
    if (!(u > 0.0)) return R_PosInf;
    ll += std::log(u);
    for (arma::uword j : ws.act) ws.vc[j] /= u;
  }

  // ---- forward recursion ------------------------------------------------
  std::deque<Ckpt> hist;
  arma::uword exact_until = 0;          // steps i <= exact_until: recomputed with drop = 0
  for (arma::uword i = i0 + 1; i < i1; ++i) {
    if (*ctl.abort || (((i - i0) & 7) == 0 && ctl.stop())) break;
    const double ll_before = ll;
    // Mass dropping is controlled in absolute terms (at most 'drop' per step), but the
    // likelihood needs the predictive probability u of the observation to RELATIVE accuracy.
    // The error in u is at most (mass actually dropped) * max_j(weight_j), so if that bound
    // exceeds kDropRelTol * u (a surprising observation in the tail of the prediction, where
    // the dropped mass lived) the step is recomputed exactly (drop = 0).
    double dcur = (i <= exact_until) ? 0.0 : drop;
    double ltol = 0.0;                  // < 0: extended series (kTruncRelTol)
    double last_dropped = 0.0, last_wmax = 1.0;
    ws.sav_i.assign(ws.act.begin(), ws.act.end()); ws.sav_v.clear();
    double a_max_act = 0.0;
    if (prescaled) {
      for (arma::uword j : ws.act) ws.sav_v.push_back(ws.vc[j]);
    } else {
      for (arma::uword j : ws.act) {
        ws.sav_v.push_back(ws.vc[j]);
        if (qdiag[j] > a_max_act) a_max_act = qdiag[j];
      }
    }
    double alpha_step = (!prescaled && a_max_act > 0.0 && 1.5 * a_max_act < alpha_0) ? (1.5 * a_max_act) : alpha_0;
    const double trunc_fac = prescaled ? 2.0 : 4.0;
    arma::uword k0 = Lcp[i], k1 = Lcp[i + 1];
    double u = 0.0;
    for (;;) {
    double alpha_req = 0.0;
    const double dropped = propagate(ws, Q, Qb, qdiag, alpha_step, alpha_0, dt(i), tol, dcur, ctl, ltol, alpha_req, prescaled);   // -> ws.res on ws.ract
    if (alpha_req > 0.0 && !*ctl.abort) {
      ws.act.assign(ws.sav_i.begin(), ws.sav_i.end());
      for (std::size_t q = 0; q < ws.sav_i.size(); ++q) ws.vc[ws.sav_i[q]] = ws.sav_v[q];
      double next_a = std::max(2.0 * alpha_step, 1.5 * alpha_req);
      alpha_step = (next_a < 0.85 * alpha_0) ? next_a : alpha_0;
      continue;
    }
    double wmax = 1.0;
    last_dropped = dcur > 0.0 ? dropped : 0.0;
    u = 0.0;
    ws.act.clear();
    if (k1 == k0) {
      // no information at this time: v = phi exp(Qt)
      for (arma::uword j : ws.ract) { double val = ws.res[j]; if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); u += val; } }
    } else if (!full) {
      // v = phi exp(Qt) % L_i, on supp(L_i) intersect supp(res)
      for (arma::uword k = k0; k < k1; ++k) {
        arma::uword j = Lri[k];
        if (ws.mark_r[j] != ws.stamp_r) continue;
        double val = ws.res[j] * Lv[k];
        if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); u += val; }
      }
    } else {
      // outlier mixture: v = res % ((1-p) L + p/ns)
      for (arma::uword j : ws.ract) ws.vn[j] = (p / ns) * ws.res[j];
      for (arma::uword k = k0; k < k1; ++k) {
        arma::uword j = Lri[k];
        if (ws.mark_r[j] == ws.stamp_r) ws.vn[j] += (1.0 - p) * Lv[k] * ws.res[j];
      }
      for (arma::uword j : ws.ract) { double val = ws.vn[j]; ws.vn[j] = 0.0; if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); u += val; } }
    }
    if (k1 > k0) { double lm = 0.0; for (arma::uword k = k0; k < k1; ++k) lm = std::max(lm, Lv[k]);
                   wmax = full ? (1.0 - p) * lm + p / ns : lm; }
    last_wmax = wmax;
    const bool redo_drop = dcur > 0.0 && dropped > 0.0 && !(dropped * wmax <= kDropRelTol * u);
    // truncation (+ local-rate coupling when !prescaled)
    const double cur_tol = (ltol < 0.0) ? std::exp(ltol) : tol;
    const bool redo_trunc = dt(i) > 0.0 && alpha_step > 0.0 && ltol > kTruncMinLogTol &&
                            !(trunc_fac * cur_tol * wmax <= kTruncRelTol * u);
    if ((redo_drop || redo_trunc) && !*ctl.abort) {
      for (arma::uword j : ws.act) ws.vc[j] = 0.0;
      for (arma::uword j : ws.ract) ws.res[j] = 0.0;
      ws.act.assign(ws.sav_i.begin(), ws.sav_i.end());
      for (std::size_t q = 0; q < ws.sav_i.size(); ++q) ws.vc[ws.sav_i[q]] = ws.sav_v[q];
      if (redo_drop) dcur = 0.0;
      if (redo_trunc) {
        double target = (u > 0.0) ? std::log(kTruncRelTol * u / (10.0 * trunc_fac * wmax)) : std::log(cur_tol) - 46.0;
        ltol = std::max(kTruncMinLogTol, std::min(target, std::log(cur_tol) - 2.3));
      }
      continue;
    }
    break;
    }
    // error carried from mass dropped at the previous steps (see kLookback)
    if (drop > 0.0 && !hist.empty() && !*ctl.abort) {
      double carry = 0.0, f = 1.0; int jstar = -1;
      for (int h = (int)hist.size() - 1; h >= 0; --h) {
        if (hist[h].e > 0.0) { carry += hist[h].e * f; jstar = h; }
        f *= hist[h].amp;
      }
      if (jstar >= 0 && !(carry * last_wmax <= kCarryRelTol * u)) {
        for (arma::uword j : ws.act) ws.vc[j] = 0.0;
        for (arma::uword j : ws.ract) ws.res[j] = 0.0;
        const Ckpt& c = hist[jstar];
        ws.act.assign(c.idx.begin(), c.idx.end());
        for (std::size_t q = 0; q < c.idx.size(); ++q) ws.vc[c.idx[q]] = c.val[q];
        ll = c.ll; exact_until = i;
        i = c.step - 1;                 // the loop's ++i restarts at step c.step
        hist.erase(hist.begin() + jstar, hist.end());
        continue;
      }
    }
    if (drop > 0.0) {
      Ckpt c; c.step = i; c.idx.swap(ws.sav_i); c.val.swap(ws.sav_v); c.ll = ll_before;
      c.e = (u > 0.0) ? last_dropped * last_wmax / u : 0.0;
      c.amp = (u > 0.0) ? 2.0 * last_wmax / u : 0.0;
      hist.push_back(std::move(c));
      if ((int)hist.size() > kLookback) hist.pop_front();
    }
    if (!(u > 0.0)) {
      // The observation is impossible under the current Q (its error
      // support does not overlap the propagated distribution).
      for (arma::uword j : ws.act) ws.vc[j] = 0.0;
      ws.act.clear();
      // Reported (1-based) so the user can identify it.
      zobs.push_back((int)i + 1);
      for (arma::uword j : ws.ract) ws.res[j] = 0.0;
      return R_PosInf;
    }
    for (arma::uword j : ws.ract) ws.res[j] = 0.0;
    ll += std::log(u);
    double mx = 0.0;
    for (arma::uword j : ws.act) { ws.vc[j] /= u; if (ws.vc[j] > mx) mx = ws.vc[j]; }
    if (prune > 0.0) {
      double thr = prune * mx, kept = 0.0;
      ws.nact.clear();
      for (arma::uword j : ws.act) {
        if (ws.vc[j] >= thr) { ws.nact.push_back(j); kept += ws.vc[j]; }
        else ws.vc[j] = 0.0;
      }
      std::swap(ws.act, ws.nact);
      for (arma::uword j : ws.act) ws.vc[j] /= kept;
    }
  }
  for (arma::uword j : ws.act) ws.vc[j] = 0.0;
  ws.act.clear();
  return -2.0 * ll;
}

}  // namespace

//' Joint multi-segment CTMC -2 log-likelihood (internal)
//' @return list(n2ll = per-segment -2 log L, zero_obs = 1-based index of the first
//'   observation with zero predictive probability in each segment where that happens)
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List ctmc_n2ll_joint_arma(
    const arma::sp_mat& L,          // ns x N, one column per observation
    const arma::vec& dt,
    const arma::uvec& seg_start,    // 0-based, increasing, seg_start[0] == 0
    int ns,
    const arma::umat& from_to,
    const arma::vec& Xb_q_r, const arma::vec& Xb_q_m,
    double p,
    const arma::rowvec& delta,
    const arma::vec& hij,
    double eq_prec,
    int link_r, double a_r, double l_r, double u_r,
    int link_m, double a_m,
    int form, double k, bool norm, double clip,
    int nthreads = 1, double prune = 0.0, double drop = 0.0, double sde_a = 0.0, double max_unif = 0.0)
{
  arma::uword N = dt.n_elem;
  if (L.n_cols != N) Rcpp::stop("ncol(L) must equal length(dt)");
  if ((int)L.n_rows != ns) Rcpp::stop("nrow(L) must equal ns");
  check_seg_start(seg_start, N);

  arma::sp_mat Q = build_Q(from_to, Xb_q_r, Xb_q_m, hij, ns, link_r, a_r, l_r, u_r,
                           link_m, a_m, form, k, norm, clip, sde_a);
  const bool prescaled = (p > 0.0 && prune == 0.0);
  std::vector<double> qdiag;
  QFlat Qf, Qb;
  double alpha_0 = build_QFlat(Q, qdiag, &Qf, prescaled ? &Qb : nullptr, prescaled);
  arma::sp_mat Lc(L);
  Lc.sync();

  const arma::uword* Lcp = Lc.col_ptrs;
  const arma::uword* Lri = Lc.row_indices;
  const double* Lv = Lc.values;

  arma::uword S = seg_start.n_elem;
  arma::vec out(S, arma::fill::zeros);
  std::vector< std::vector<int> > zo(S);

  // Thread count: never more than requested, than segments, or than OpenMP allows.
  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, nthreads);
  nt = std::min(nt, omp_get_thread_limit());
  nt = std::min(nt, (int)std::max<arma::uword>(1, S));
#else
  (void)nthreads;
#endif

  // All allocation happens here, on the main thread, BEFORE the parallel
  // region: a std::bad_alloc is then caught by Rcpp and becomes an R error.
  // Inside the region nothing allocates except push_back() on the per-thread
  // index vectors / zero-obs lists, which is guarded below so that an
  // exception can never escape the OpenMP region (that would terminate R).
  // No R API is called inside the region.
  std::vector<Workspace> wss;
  wss.reserve(nt);
  for (int t = 0; t < nt; ++t) wss.emplace_back(ns);
  for (arma::uword s = 0; s < S; ++s) zo[s].reserve(4);
  int failed = 0;
  volatile int abort = 0;
  volatile int over = 0;     // a step exceeded max_unif
  double over_at = 0.0;   // set by thread 0 when the user interrupts (Ctrl-C / Esc)

  // Work distribution: a plain parallel region in which threads take the next
  // segment from a shared atomic counter (dynamic load balancing without
  // `schedule(dynamic)`). We deliberately avoid `omp for schedule(dynamic)`:
  // clang >= 19 compiles it to a call to __kmpc_dispatch_deinit, which older
  // libomp runtimes (e.g. some Homebrew / CRAN-shipped macOS builds) do not
  // export, so walk.so then fails to load ("symbol not found in flat
  // namespace '___kmpc_dispatch_deinit'"). This form needs only
  // __kmpc_fork_call. Each segment writes only its own slot out(s), and the
  // slots are summed later in a fixed order, so results do not depend on the
  // number of threads or on which thread ran which segment.
  long long next_seg = 0;
  const long long S_ll = (long long)S;
#ifdef _OPENMP
  #pragma omp parallel num_threads(nt)
#endif
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    Ctl ctl{&abort, tid == 0, max_unif, &over, &over_at};
    for (;;) {
      long long sl;
#ifdef _OPENMP
      #pragma omp atomic capture
#endif
      sl = next_seg++;
      if (sl >= S_ll) break;
      arma::uword s = (arma::uword)sl;
      arma::uword i0 = seg_start(s), i1 = (s + 1 < S) ? seg_start(s + 1) : N;
      if (abort) break;
      try {
        out(s) = segment_n2ll(i0, i1, Lcp, Lri, Lv, dt, delta, p, ns, Qf,
                              prescaled ? &Qb : nullptr, qdiag.data(),
                              alpha_0, prescaled, eq_prec, prune, drop, ctl, zo[s], wss[tid]);
      } catch (...) {
#ifdef _OPENMP
        #pragma omp atomic write
#endif
        failed = 1;
        out(s) = R_NaN;
      }
    }
  }
  if (over) Rcpp::stop("walk_unif_cap: a time step needs about %.3g uniformization terms (exit rate x dt), more than "
        "max_unif = %.3g. The parameters imply extremely fast movement relative to the time between "
        "observations. Use smaller (starting) values for the rate parameters, or raise max_unif "
        "(fit_ctmc(max_unif = ...), or data_list$max_unif; 0 = no cap).", over_at, max_unif);
  if (abort) throw Rcpp::internal::InterruptedException();   // R sees a normal user interrupt
  if (failed) Rcpp::stop("ctmc_n2ll_joint_arma: out of memory (or other C++ error) in a worker thread.");

  std::vector<int> zall;
  for (arma::uword s = 0; s < S; ++s) zall.insert(zall.end(), zo[s].begin(), zo[s].end());
  return Rcpp::List::create(Rcpp::Named("n2ll") = out,
                                      Rcpp::Named("zero_obs") = Rcpp::wrap(zall),
                                      Rcpp::Named("alpha_0") = alpha_0);
}

