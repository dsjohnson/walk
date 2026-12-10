// [[Rcpp::depends(RcppArmadillo)]]
#include "ctmc_common.h"
#include <vector>
#include <cstdint>
#ifdef _OPENMP
#include <omp.h>
#endif

// ===========================================================================
// Smoothed location probabilities (forward-backward) for all segments in one call.
//
// Same model and the same numbers as ctmc_predict_arma() (one segment per call, dense), but
//
//  (1) Support tracking, as in the likelihood (ctmc_n2ll_joint.cpp): every uniformization
//      mat-vec only visits the cells that currently carry probability (forward) or likelihood
//      (backward) and their neighbors. This is exact: all other cells are structurally zero.
//      ctmc_predict_arma() multiplies dense ns-vectors by P at every term of every step, so its
//      cost grows with the size of the raster even when the animal only uses a small part of it.
//  (2) Memory: the filtered vectors are stored sparsely (indices + values on their support), and
//      the smoothed probabilities are returned as triplets of the entries >= trunc_tol, instead
//      of two dense N x ns matrices (A and G).
//  (3) Segments (individuals / max_gap bursts) are independent given Q and are smoothed in
//      parallel with OpenMP (nthreads), with the same work distribution as the likelihood.
//  (4) A backward vector that is constant over all cells (from the end of the track to the last
//      observation, i.e. trailing prediction times) is kept as a constant: exp(Q t) 1 = 1, so
//      no mat-vecs are needed for it.
//
// Optional 'drop' (forward pass only): after each mat-vec, cells below drop / (m |active set|)
// are set to 0, so at most 'drop' probability is removed per step (as in the likelihood). A
// step is recomputed with drop = 0 if the dropped mass could change its observation's
// predictive probability by more than kDropRelTol (relative). drop = 0 (the default of
// predict_ctmc()) is exact.
//
// The Poisson truncation follows ctmc_predict_arma(): a step whose observation is in the far
// tail of the prediction is recomputed with more terms (kTruncRelTol), and the backward pass
// uses the same series length for that step.
// ===========================================================================

namespace {

void chk_int_fn_p(void*) { R_CheckUserInterrupt(); }
inline bool user_interrupt_p() { return R_ToplevelExec(chk_int_fn_p, NULL) == FALSE; }

struct CtlP {
  volatile int* abort;
  bool main;
  inline bool stop() { if (main && !*abort && user_interrupt_p()) *abort = 1; return *abort != 0; }
  double max_at;           // cap on alpha * dt (expected uniformized jumps) per step; <= 0: none
  volatile int* over;      // set when a step exceeds max_at (then abort is set too)
  double* over_at;         // the offending alpha * dt (for the error message)
  inline bool cap(double a) {
    if (max_at > 0.0 && a > max_at) { if (!*over) *over_at = a; *over = 1; *abort = 1; return true; }
    return false;
  }
};

const double kDropRelTolP = 1e-6;

struct WorkspaceP {
  std::vector<double> vc, vn, res;
  std::vector<unsigned int> mark_n, mark_r, mark_c;
  std::vector<arma::uword> act, nact, ract;
  std::vector<arma::uword> sav_i;
  std::vector<double> sav_v;
  unsigned int stamp_n = 0, stamp_r = 0, stamp_c = 0;
  explicit WorkspaceP(arma::uword ns)
      : vc(ns, 0.0), vn(ns, 0.0), res(ns, 0.0), mark_n(ns, 0), mark_r(ns, 0), mark_c(ns, 0) {
    act.reserve(1024); nact.reserve(1024); ract.reserve(1024);
  }
};

// Dense gather fast path when prescaled, drop == 0, and most/all of the grid is active
// (e.g., p > 0): computes vn[j] = sum_k vc[T.ci[k]] * T.v[k] using the transposed operator T
// (Qb for forward v*P, Qf for backward b*P^T) with zero active-set stamp tracking.
double propagate_p_dense(WorkspaceP& ws, const QFlat& T, double alpha_0, double t, double tol,
                         CtlP& ctl, double log_tol_ext) {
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
  const arma::uword* Trp = T.rp.data();
  const arma::uword* Tci = T.ci.data();
  const double* Tv = T.v.data();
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

double propagate_p_prescaled(WorkspaceP& ws, const QFlat& Q, const QFlat& Qt,
                             double alpha_0, double t, double tol, double drop,
                             CtlP& ctl, double log_tol_ext) {
  if (drop == 0.0 && ws.act.size() * 2 >= ws.vc.size()) {
    return propagate_p_dense(ws, Qt, alpha_0, t, tol, ctl, log_tol_ext);
  }
  const arma::uword* Pcp = Q.rp.data();
  const arma::uword* Pri = Q.ci.data();
  const double* Pv = Q.v.data();
  double dropped = 0.0;
  ws.ract.clear();
  ++ws.stamp_r;
  if (t <= 0.0 || alpha_0 <= 0.0) {
    for (arma::uword i : ws.act) {
      ws.res[i] = ws.vc[i]; ws.mark_r[i] = ws.stamp_r; ws.ract.push_back(i); ws.vc[i] = 0.0;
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
        if (ws.mark_r[i] != ws.stamp_r) { ws.mark_r[i] = ws.stamp_r; ws.res[i] = 0.0; ws.ract.push_back(i); }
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
          if (mn[j] != stn) { mn[j] = stn; vn[j] = 0.0; ws.nact.push_back(j); }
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

// x (values ws.vc on index list ws.act) -> x * exp(M t) via step-adaptive uniformization
// with M = Q (forward) or Q^T (backward) stored in QFlat + qdiag[i] = |Q_ii|.
// Result in ws.res on ws.ract; ws.vc/ws.act are cleared. On rate violation sets alpha_req > 0.
double propagate_p(WorkspaceP& ws, const QFlat& Q, const QFlat& Qt, const double* qdiag,
                   double alpha_step, double alpha_0, double t, double tol, double drop, CtlP& ctl,
                   double log_tol_ext, double& alpha_req, bool prescaled) {
  alpha_req = 0.0;
  if (prescaled) {
    return propagate_p_prescaled(ws, Q, Qt, alpha_0, t, tol, drop, ctl, log_tol_ext);
  }
  double dropped = 0.0;
  ws.ract.clear();
  ++ws.stamp_r;
  if (t <= 0.0 || alpha_step <= 0.0) {
    for (arma::uword i : ws.act) {
      ws.res[i] = ws.vc[i]; ws.mark_r[i] = ws.stamp_r; ws.ract.push_back(i); ws.vc[i] = 0.0;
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
        if (ws.mark_r[i] != ws.stamp_r) { ws.mark_r[i] = ws.stamp_r; ws.res[i] = 0.0; ws.ract.push_back(i); }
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
        if (mn[i] != stn) { mn[i] = stn; vn[i] = 0.0; ws.nact.push_back(i); }
        vn[i] += vi - vi_a * qdiag[i];
        for (arma::uword k = Qrp[i]; k < Qrp[i + 1]; ++k) {
          const arma::uword j = Qci[k];
          if (mn[j] != stn) { mn[j] = stn; vn[j] = 0.0; ws.nact.push_back(j); }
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

// sparse storage of the filtered vectors of one segment
struct Filt {
  std::vector<std::size_t> ptr;     // step k (0-based within segment) -> [ptr[k], ptr[k+1])
  std::vector<std::uint32_t> idx;
  std::vector<double> val;
};

struct SegOut {
  std::vector<int> i, j;
  std::vector<double> x;
  int zero_obs = 0;                 // 1-based global row of an impossible observation (0 = none)
};

// emission v <- v % ((1-p) L_i + p/ns) applied to the values in ws.res on ws.ract (result in
// ws.vc on ws.act), returns sum. k0 == k1: no information (v unchanged).
double emit(WorkspaceP& ws, arma::uword k0, arma::uword k1, const arma::uword* Lri, const double* Lv,
            double p, arma::uword ns, bool full) {
  double u = 0.0;
  ws.act.clear();
  if (k1 == k0) {
    for (arma::uword j : ws.ract) { double val = ws.res[j]; if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); u += val; } }
  } else if (!full) {
    for (arma::uword k = k0; k < k1; ++k) {
      arma::uword j = Lri[k];
      if (ws.mark_r[j] != ws.stamp_r) continue;
      double val = ws.res[j] * Lv[k];
      if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); u += val; }
    }
  } else {
    for (arma::uword j : ws.ract) ws.vn[j] = (p / ns) * ws.res[j];
    for (arma::uword k = k0; k < k1; ++k) {
      arma::uword j = Lri[k];
      if (ws.mark_r[j] == ws.stamp_r) ws.vn[j] += (1.0 - p) * Lv[k] * ws.res[j];
    }
    for (arma::uword j : ws.ract) { double val = ws.vn[j]; ws.vn[j] = 0.0; if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); u += val; } }
  }
  for (arma::uword j : ws.ract) ws.res[j] = 0.0;
  return u;
}

// smoothed row: alpha (stored) % beta, beta = cval (constant) or ws.res on ws.ract (mark_r)
void smooth_row(const Filt& F, arma::uword k, int grow, bool bconst, const WorkspaceP& ws,
                double trunc_tol, SegOut& so, std::vector<double>& tmp) {
  const std::size_t a0 = F.ptr[k], a1 = F.ptr[k + 1];
  tmp.resize(a1 - a0);
  double s = 0.0;
  for (std::size_t q = a0; q < a1; ++q) {
    arma::uword j = F.idx[q];
    double b = bconst ? 1.0 : ((ws.mark_r[j] == ws.stamp_r) ? ws.res[j] : 0.0);
    double ab = F.val[q] * b;
    tmp[q - a0] = ab; s += ab;
  }
  if (!(s > 0.0)) return;
  double s2 = 0.0;
  for (std::size_t q = 0; q < tmp.size(); ++q) { tmp[q] /= s; if (tmp[q] < trunc_tol) tmp[q] = 0.0; s2 += tmp[q]; }
  if (!(s2 > 0.0)) return;
  for (std::size_t q = 0; q < tmp.size(); ++q) if (tmp[q] > 0.0) {
    so.i.push_back(grow); so.j.push_back((int)F.idx[a0 + q]); so.x.push_back(tmp[q] / s2);
  }
}

void segment_smooth(arma::uword i0, arma::uword i1, const arma::uword* Lcp, const arma::uword* Lri,
                    const double* Lv, const arma::vec& dt, const arma::rowvec& delta, double p,
                    arma::uword ns, const QFlat& Qf, const QFlat& Qb, const double* qdiag, double alpha_0,
                    bool prescaled, double tol, double drop, double trunc_tol, CtlP& ctl,
                    WorkspaceP& ws, SegOut& so) {
  const bool full = (p > 0.0);
  const arma::uword n = i1 - i0;
  Filt F;
  F.ptr.assign(n + 1, 0);
  std::vector<double> scale(n, 0.0), ltol_step(n, 0.0), alpha_fwd(n, 0.0);

  // ---- first observation: alpha = delta % emission -------------------------
  {
    ++ws.stamp_r; ws.ract.clear();
    for (arma::uword j = 0; j < ns; ++j) if (delta[j] > 0.0) { ws.res[j] = delta[j]; ws.mark_r[j] = ws.stamp_r; ws.ract.push_back(j); }
    double u = emit(ws, Lcp[i0], Lcp[i0 + 1], Lri, Lv, p, ns, full);
    if (!(u > 0.0)) { for (arma::uword j : ws.act) ws.vc[j] = 0.0; ws.act.clear(); so.zero_obs = (int)i0 + 1; return; }
    scale[0] = u;
    for (arma::uword j : ws.act) { F.idx.push_back((std::uint32_t)j); F.val.push_back(ws.vc[j] / u); ws.vc[j] = 0.0; }
    ws.act.clear();
    F.ptr[1] = F.idx.size();
  }

  // ---- forward ---------------------------------------------------------------
  for (arma::uword k = 1; k < n; ++k) {
    if (*ctl.abort || ((k & 7) == 0 && ctl.stop())) return;
    const arma::uword i = i0 + k;
    const arma::uword k0 = Lcp[i], k1 = Lcp[i + 1];
    double wmax = 1.0;
    if (k1 > k0) { double lm = 0.0; for (arma::uword q = k0; q < k1; ++q) lm = std::max(lm, Lv[q]);
                   wmax = full ? (1.0 - p) * lm + p / ns : lm; }
    double dcur = drop, ltol = 0.0, u = 0.0;
    double a_max_act = 0.0;
    if (!prescaled) {
      for (std::size_t q = F.ptr[k - 1]; q < F.ptr[k]; ++q) {
        if (qdiag[F.idx[q]] > a_max_act) a_max_act = qdiag[F.idx[q]];
      }
    }
    double alpha_step = (!prescaled && a_max_act > 0.0 && 1.5 * a_max_act < alpha_0) ? (1.5 * a_max_act) : alpha_0;
    const double trunc_fac = prescaled ? 2.0 : 4.0;
    for (;;) {
      ws.act.clear();
      for (std::size_t q = F.ptr[k - 1]; q < F.ptr[k]; ++q) { arma::uword j = F.idx[q]; ws.vc[j] = F.val[q]; ws.act.push_back(j); }
      double alpha_req = 0.0;
      const double dropped = propagate_p(ws, Qf, Qb, qdiag, alpha_step, alpha_0, dt(i), tol, dcur, ctl, ltol, alpha_req, prescaled);
      if (alpha_req > 0.0 && !*ctl.abort) {
        double next_a = std::max(2.0 * alpha_step, 1.5 * alpha_req);
        alpha_step = (next_a < 0.85 * alpha_0) ? next_a : alpha_0;
        continue;
      }
      u = emit(ws, k0, k1, Lri, Lv, p, ns, full);
      const bool redo_drop = dcur > 0.0 && dropped > 0.0 && !(dropped * wmax <= kDropRelTolP * u);
      const double cur_tol = (ltol < 0.0) ? std::exp(ltol) : tol;
      const bool redo_trunc = dt(i) > 0.0 && alpha_step > 0.0 && ltol > kTruncMinLogTol &&
                              !(trunc_fac * cur_tol * wmax <= kTruncRelTol * u);
      if ((redo_drop || redo_trunc) && !*ctl.abort) {
        for (arma::uword j : ws.act) ws.vc[j] = 0.0;
        ws.act.clear();
        if (redo_drop) dcur = 0.0;
        if (redo_trunc) {
          double target = (u > 0.0) ? std::log(kTruncRelTol * u / (10.0 * trunc_fac * wmax)) : std::log(cur_tol) - 46.0;
          ltol = std::max(kTruncMinLogTol, std::min(target, std::log(cur_tol) - 2.3));
        }
        continue;
      }
      break;
    }
    if (*ctl.abort) return;
    if (!(u > 0.0)) { for (arma::uword j : ws.act) ws.vc[j] = 0.0; ws.act.clear(); so.zero_obs = (int)i + 1; return; }
    scale[k] = u; ltol_step[k] = ltol; alpha_fwd[k] = alpha_step;
    for (arma::uword j : ws.act) { F.idx.push_back((std::uint32_t)j); F.val.push_back(ws.vc[j] / u); ws.vc[j] = 0.0; }
    ws.act.clear();
    F.ptr[k + 1] = F.idx.size();
  }

  // ---- backward ----------------------------------------------------------------
  // beta_{n-1} = 1 (constant). While beta is constant and the step has no observation,
  // exp(Q t) 1 = 1 keeps it constant (scale = 1 there, since u = sum(alpha exp(Qt)) = 1 up to
  // truncation; the constant cancels in the normalised smoothed row).
  std::vector<double> tmp;
  bool bconst = true;
  ++ws.stamp_r; ws.ract.clear();
  smooth_row(F, n - 1, (int)(i0 + n - 1), true, ws, trunc_tol, so, tmp);
  for (arma::uword k = n - 1; k >= 1; --k) {
    if (*ctl.abort || ((k & 7) == 0 && ctl.stop())) return;
    const arma::uword i = i0 + k;
    const arma::uword k0 = Lcp[i], k1 = Lcp[i + 1];
    if (bconst && k1 == k0) {
      // beta stays constant
      ++ws.stamp_r; ws.ract.clear();
      smooth_row(F, k - 1, (int)(i - 1), true, ws, trunc_tol, so, tmp);
      continue;
    }
    // b = beta_k % emission_k, into ws.vc/ws.act
    ws.act.clear();
    if (bconst) {
      // constant beta (value irrelevant, rows are normalised): b = emission weights
      if (!full) {
        for (arma::uword q = k0; q < k1; ++q) if (Lv[q] > 0.0) { ws.vc[Lri[q]] = Lv[q]; ws.act.push_back(Lri[q]); }
      } else {
        for (arma::uword j = 0; j < ns; ++j) { ws.vc[j] = p / ns; ws.act.push_back(j); }
        for (arma::uword q = k0; q < k1; ++q) ws.vc[Lri[q]] += (1.0 - p) * Lv[q];
      }
      bconst = false;
    } else {
      // current beta lives in ws.res on ws.ract (mark_r)
      if (k1 == k0) {
        for (arma::uword j : ws.ract) { double val = ws.res[j]; if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); } }
      } else if (!full) {
        for (arma::uword q = k0; q < k1; ++q) {
          arma::uword j = Lri[q];
          if (ws.mark_r[j] != ws.stamp_r) continue;
          double val = ws.res[j] * Lv[q];
          if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); }
        }
      } else {
        for (arma::uword j : ws.ract) ws.vn[j] = (p / ns) * ws.res[j];
        for (arma::uword q = k0; q < k1; ++q) { arma::uword j = Lri[q]; if (ws.mark_r[j] == ws.stamp_r) ws.vn[j] += (1.0 - p) * Lv[q] * ws.res[j]; }
        for (arma::uword j : ws.ract) { double val = ws.vn[j]; ws.vn[j] = 0.0; if (val > 0.0) { ws.vc[j] = val; ws.act.push_back(j); } }
      }
      for (arma::uword j : ws.ract) ws.res[j] = 0.0;
    }
    // beta_{k-1} = exp(Q dt) b / scale_k  (row form: b exp(Q^T dt))
    if (prescaled) {
      double alpha_req = 0.0;
      propagate_p(ws, Qb, Qf, qdiag, alpha_0, alpha_0, dt(i), tol, 0.0, ctl, ltol_step[k], alpha_req, true);
    } else {
      ws.sav_i.assign(ws.act.begin(), ws.act.end());
      ws.sav_v.clear();
      double a_max_b = 0.0;
      for (arma::uword j : ws.act) {
        ws.sav_v.push_back(ws.vc[j]);
        if (qdiag[j] > a_max_b) a_max_b = qdiag[j];
      }
      double alpha_b = std::max(alpha_fwd[k], 1.5 * a_max_b);
      alpha_b = (alpha_b > 0.0 && alpha_b < 0.85 * alpha_0) ? alpha_b : alpha_0;
      for (;;) {
        double alpha_req = 0.0;
        propagate_p(ws, Qb, Qf, qdiag, alpha_b, alpha_0, dt(i), tol, 0.0, ctl, ltol_step[k], alpha_req, false);
        if (alpha_req > 0.0 && !*ctl.abort) {
          ws.act.assign(ws.sav_i.begin(), ws.sav_i.end());
          for (std::size_t q = 0; q < ws.sav_i.size(); ++q) ws.vc[ws.sav_i[q]] = ws.sav_v[q];
          double next_a = std::max(2.0 * alpha_b, 1.5 * alpha_req);
          alpha_b = (next_a < 0.85 * alpha_0) ? next_a : alpha_0;
          continue;
        }
        break;
      }
    }
    if (*ctl.abort) return;
    const double sc = scale[k];
    for (arma::uword j : ws.ract) ws.res[j] /= sc;
    smooth_row(F, k - 1, (int)(i - 1), false, ws, trunc_tol, so, tmp);
  }
  for (arma::uword j : ws.ract) ws.res[j] = 0.0;
  ws.ract.clear();
}

}  // namespace

//' Smoothed CTMC location probabilities for all segments (internal)
//' @return list(i, j, x: 0-based row (time step), column (cell) and value of the smoothed
//'   probabilities >= trunc_tol; zero_obs: 1-based rows of impossible observations (their
//'   segments have no output))
//' @keywords internal
// [[Rcpp::export]]
Rcpp::List ctmc_predict_joint_arma(
    const arma::sp_mat& L,          // ns x N, one column per time (empty column = no observation)
    const arma::vec& dt,
    const arma::uvec& seg_start,
    int ns,
    const arma::umat& from_to,
    const arma::vec& Xb_q_r, const arma::vec& Xb_q_m,
    double p,
    const arma::rowvec& delta,
    const arma::vec& hij,
    double eq_prec, double trunc_tol,
    int link_r, double a_r, double l_r, double u_r,
    int link_m, double a_m,
    int form, double k, bool norm, double clip,
    int nthreads = 1, double drop = 0.0, double sde_a = 0.0, double max_unif = 0.0)
{
  arma::uword N = dt.n_elem;
  if (L.n_cols != N) Rcpp::stop("ncol(L) must equal length(dt)");
  if ((int)L.n_rows != ns) Rcpp::stop("nrow(L) must equal ns");
  if ((int)delta.n_elem != ns) Rcpp::stop("length(delta) must equal ns");
  check_seg_start(seg_start, N);

  arma::sp_mat Q = build_Q(from_to, Xb_q_r, Xb_q_m, hij, ns, link_r, a_r, l_r, u_r,
                           link_m, a_m, form, k, norm, clip, sde_a);
  const bool prescaled = (p > 0.0);
  std::vector<double> qdiag;
  QFlat Qf, Qb;
  double alpha_0 = build_QFlat(Q, qdiag, &Qf, &Qb, prescaled);
  arma::sp_mat Lc(L);
  Lc.sync();

  arma::uword S = seg_start.n_elem;
  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, nthreads);
  nt = std::min(nt, omp_get_thread_limit());
  nt = std::min(nt, (int)std::max<arma::uword>(1, S));
#else
  (void)nthreads;
#endif
  std::vector<WorkspaceP> wss;
  wss.reserve(nt);
  for (int t = 0; t < nt; ++t) wss.emplace_back(ns);
  std::vector<SegOut> so(S);
  int failed = 0;
  volatile int abort = 0;
  volatile int over = 0;     // a step exceeded max_unif
  double over_at = 0.0;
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
    CtlP ctl{&abort, tid == 0, max_unif, &over, &over_at};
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
        segment_smooth(i0, i1, Lc.col_ptrs, Lc.row_indices, Lc.values, dt, delta, p, ns,
                       Qf, Qb, qdiag.data(), alpha_0, prescaled, eq_prec, drop, trunc_tol, ctl, wss[tid], so[s]);
      } catch (...) {
#ifdef _OPENMP
        #pragma omp atomic write
#endif
        failed = 1;
      }
    }
  }
  if (over) Rcpp::stop("walk_unif_cap: a time step needs about %.3g uniformization terms (exit rate x dt), more than "
        "max_unif = %.3g. The parameters imply extremely fast movement relative to the time between "
        "observations. Use smaller (starting) values for the rate parameters, or raise max_unif "
        "(fit_ctmc(max_unif = ...), or data_list$max_unif; 0 = no cap).", over_at, max_unif);
  if (abort) throw Rcpp::internal::InterruptedException();
  if (failed) Rcpp::stop("ctmc_predict_joint_arma: out of memory (or other C++ error) in a worker thread.");

  std::size_t nnz = 0;
  for (arma::uword s = 0; s < S; ++s) nnz += so[s].x.size();
  Rcpp::IntegerVector oi(nnz), oj(nnz);
  Rcpp::NumericVector ox(nnz);
  std::vector<int> zall;
  std::size_t w = 0;
  for (arma::uword s = 0; s < S; ++s) {
    if (so[s].zero_obs > 0) { zall.push_back(so[s].zero_obs); }
    else {
      for (std::size_t q = 0; q < so[s].x.size(); ++q) { oi[w] = so[s].i[q]; oj[w] = so[s].j[q]; ox[w] = so[s].x[q]; ++w; }
    }
    std::vector<int>().swap(so[s].i); std::vector<int>().swap(so[s].j); std::vector<double>().swap(so[s].x);
  }
  if (w < nnz) { oi = Rcpp::head(oi, w); oj = Rcpp::head(oj, w); ox = Rcpp::head(ox, w); }
  return Rcpp::List::create(Rcpp::Named("i") = oi, Rcpp::Named("j") = oj, Rcpp::Named("x") = ox,
                            Rcpp::Named("zero_obs") = Rcpp::wrap(zall));
}
