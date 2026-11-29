// Generation of one simulated trial in one enrollment stream (FastSurvival
// 2.1.0; simdata_fast() with adaptable = TRUE, and more than two groups with
// the illness-death model or subgroups). Pure C++ (no R headers): a file that
// includes it defines fs_qnorm_upper_log(lp), the standard normal quantile z
// with log P(Z > z) = lp, before including it (R::qnorm in
// simdata_core_trial.cpp).
//
// The N patients of a trial are taken in the order of enrollment, k = 0, ...,
// N - 1. Patient k receives FS_TRIAL_DRAWS uniform numbers from the patient
// generator of the trial (trial_rng.h), always the same number and in the same
// order, whatever the rules that use them, so that the patient in a given
// place of the enrollment order receives the same numbers when the sample
// size, the allocation, or the rules change:
//    0  position in the accrual
//    1  group (simple randomization)
//    2  subgroup cell (cells drawn from the prevalence)
//    3  unit exponential of the single endpoint, or of T01
//    4  T02
//    5  uniform of the switch at the intermediate event
//    6  post-event survival
//    7  dropout
//    8  - 11  switch before the intermediate event (h0s, h01s, h02s, h12s)
//   12  - 13  switch after the intermediate event (h1s, h12s)
//   14  censoring of the first endpoint only (d1)
//   15  not used
// A unit exponential is -log(1 - u) of the uniform u.
//
// Accrual: patient k is enrolled at A^{-1}(k + u_k0), where A is the expected
// cumulative number enrolled (piecewise linear between the accrual
// breakpoints a_time with the values acc_cum). With accrual rates A does not
// depend on N, so that adding patients leaves the earlier entry times
// unchanged.
//
// Groups: with the permuted allocation (alloc_method 0), the labels of the
// fixed group sizes n_g (group 0 first) are put in a random order by a
// Fisher-Yates shuffle (for i = N - 1, ..., 1, j = floor(u (i + 1)) with a
// uniform u of the trial generator, and swap i and j); with simple
// randomization (1), patient k is in the first group g with u_k1 <
// cum_alloc[g].
//
// Subgroup cells: drawn from the cumulative prevalence of the group of the
// patient (the first cell c with u_k2 <= cum_prev[c]), or, with fixed_alloc,
// the fixed counts of the group (fixed_cell_counts() of R: floor(m p + 1e-8)
// per cell and the remainder added one at a time from the first cell, for the
// m patients of the group) in the order of the cells, put in a random order
// by a Fisher-Yates shuffle of the trial generator, group by group (group 0
// first, after the shuffle of the allocation), and given to the patients of
// the group in the order of enrollment.
//
// Event times: the single endpoint (model 0) by the inverse of the
// cumulative hazard or of the distribution with dist > 0 (Weibull 1,
// lognormal 2, log-logistic 3; as draw_exp() of simdata_core_full.cpp), and
// the illness-death model (model 1) by id_subject() of idsubject_algo.h,
// with dropout and the censoring of the first endpoint only.
//
// The rows of a trial are in the order of the groups and, within a group, of
// enrollment.
#ifndef FASTSURVIVAL_TRIAL_ALGO_H
#define FASTSURVIVAL_TRIAL_ALGO_H

#include <vector>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include "idsubject_algo.h"
#include "trial_rng.h"

#define FS_TRIAL_DRAWS 16

// Single endpoint: survival and dropout of one cell of one group.
struct TrialSingleCell {
  std::vector<double> e_haz, e_fin, e_cum;
  int dist;              // 0 piecewise exponential, 1 Weibull, 2 lognormal,
                         // 3 log-logistic
  double shape, scale;
  std::vector<double> d_haz, d_fin, d_cum;
};

struct TrialSpec {
  int n_groups;
  std::vector<int> n_grp;                       // group sizes
  int n_total;
  std::vector<double> a_time, acc_cum;          // accrual
  int alloc_method;                             // 0 permuted, 1 simple
  std::vector<double> cum_alloc;                // simple randomization
  int n_cell;
  std::vector<std::vector<double>> cum_prev;    // per group
  std::vector<std::vector<double>> cell_prob;   // per group
  bool fixed_alloc;
  int model;                                    // 0 single, 1 illness-death
  std::vector<std::vector<TrialSingleCell>> single;  // [group][cell]
  std::vector<std::vector<IdCellSpec>> id;           // [group][cell]
  bool has_dropout;
  double switch_start;
};

// One simulated trial, rows in the output order.
struct TrialOut {
  std::vector<int> group, cell;                 // 0-based
  std::vector<double> acc;
  std::vector<double> surv, dro, tte, cal;      // single endpoint
  std::vector<int> evt;
  std::vector<double> e1s, e2s, d1, e1t, e2t, e1c, e2c, st;  // illness-death
  std::vector<int> e1e, e2e, inter, sw;
};

// Time with survival function exp(-e) (as dist_time() of simdata_core_full).
static inline double fs_dist_time(double e, int dist, double shape,
                                  double scale) {
  if (dist == 1) return scale * std::pow(e, 1.0 / shape);
  if (dist == 2) return scale * std::exp(shape * fs_qnorm_upper_log(-e));
  return scale * std::pow(std::expm1(e), 1.0 / shape);
}

// fixed_cell_counts() of R.
static inline std::vector<int> fs_fixed_counts(int n,
                                               const std::vector<double>& p) {
  const int nc = (int) p.size();
  std::vector<int> base(nc);
  long long tot = 0;
  for (int c = 0; c < nc; ++c) {
    base[c] = (int) std::floor((double) n * p[c] + 1e-8);
    tot += base[c];
  }
  long long rem = (long long) n - tot;
  for (int c = 0; c < nc && rem > 0; ++c, --rem) base[c] += 1;
  return base;
}

// Fisher-Yates shuffle with the uniforms of g.
template <typename T>
static inline void fs_shuffle(std::vector<T>& x, FsRng& g) {
  for (int i = (int) x.size() - 1; i > 0; --i) {
    int j = (int) (g.unif() * (double) (i + 1));
    if (j > i) j = i;
    std::swap(x[i], x[j]);
  }
}

// Entry time of the k-th patient (0-based) with the uniform u.
static inline double fs_entry_time(int k, double u,
                                   const std::vector<double>& a_time,
                                   const std::vector<double>& acc_cum) {
  const double x = (double) k + u;
  const int n_int = (int) a_time.size() - 1;
  int i = 0;
  while (i < n_int - 1 && x >= acc_cum[i + 1]) ++i;
  const double w = acc_cum[i + 1] - acc_cum[i];
  double t = a_time[i] + (x - acc_cum[i]) / w * (a_time[i + 1] - a_time[i]);
  if (t > a_time[n_int]) t = a_time[n_int];
  return t;
}

static void trial_generate(const TrialSpec& sp, std::uint64_t seed,
                           std::uint64_t stream, int sim, TrialOut& out) {
  const int N = sp.n_total;
  const int G = sp.n_groups;
  FsRng gp = fs_trial_rng(seed, stream, (std::uint64_t) sim, 0);
  FsRng gt = fs_trial_rng(seed, stream, (std::uint64_t) sim, 1);

  std::vector<double> u((std::size_t) N * FS_TRIAL_DRAWS);
  for (std::size_t i = 0; i < u.size(); ++i) u[i] = gp.unif();
  auto U = [&](int k, int j) { return u[(std::size_t) k * FS_TRIAL_DRAWS + j]; };

  // Entry times in the order of enrollment.
  std::vector<double> acc(N);
  for (int k = 0; k < N; ++k) acc[k] = fs_entry_time(k, U(k, 0), sp.a_time,
                                                       sp.acc_cum);

  // Groups.
  std::vector<int> grp(N);
  if (sp.alloc_method == 0) {
    int pos = 0;
    for (int g = 0; g < G; ++g)
      for (int r = 0; r < sp.n_grp[g]; ++r) grp[pos++] = g;
    fs_shuffle(grp, gt);
  } else {
    for (int k = 0; k < N; ++k) {
      int g = 0;
      while (g < G - 1 && !(U(k, 1) < sp.cum_alloc[g])) ++g;
      grp[k] = g;
    }
  }

  // Patients of each group in the order of enrollment.
  std::vector<std::vector<int>> members(G);
  for (int k = 0; k < N; ++k) members[grp[k]].push_back(k);

  // Subgroup cells.
  std::vector<int> cell(N, 0);
  if (sp.n_cell > 1) {
    if (sp.fixed_alloc) {
      for (int g = 0; g < G; ++g) {
        const int m = (int) members[g].size();
        const std::vector<int> cnt = fs_fixed_counts(m, sp.cell_prob[g]);
        std::vector<int> lab;
        lab.reserve(m);
        for (int c = 0; c < sp.n_cell; ++c)
          for (int r = 0; r < cnt[c]; ++r) lab.push_back(c);
        fs_shuffle(lab, gt);
        for (int r = 0; r < m; ++r) cell[members[g][r]] = lab[r];
      }
    } else {
      for (int k = 0; k < N; ++k) {
        const std::vector<double>& cp = sp.cum_prev[grp[k]];
        int c = 0;
        while (c < sp.n_cell - 1 && cp[c] < U(k, 2)) ++c;
        cell[k] = c;
      }
    }
  }

  out.group.assign(N, 0); out.cell.assign(N, 0); out.acc.assign(N, 0.0);
  if (sp.model == 0) {
    out.surv.assign(N, 0.0); out.dro.assign(N, 0.0); out.tte.assign(N, 0.0);
    out.cal.assign(N, 0.0); out.evt.assign(N, 0);
  } else {
    out.e1s.assign(N, 0.0); out.e2s.assign(N, 0.0); out.dro.assign(N, 0.0);
    out.d1.assign(N, 0.0); out.e1t.assign(N, 0.0); out.e2t.assign(N, 0.0);
    out.e1c.assign(N, 0.0); out.e2c.assign(N, 0.0); out.st.assign(N, 0.0);
    out.e1e.assign(N, 0); out.e2e.assign(N, 0); out.inter.assign(N, 0);
    out.sw.assign(N, 0);
  }

  int row = 0;
  for (int g = 0; g < G; ++g) {
    for (std::size_t r = 0; r < members[g].size(); ++r, ++row) {
      const int k = members[g][r];
      const int c = cell[k];
      out.group[row] = g;
      out.cell[row]  = c;
      out.acc[row]   = acc[k];
      if (sp.model == 0) {
        const TrialSingleCell& cs = sp.single[g][c];
        const double e  = fs_exp_of(U(k, 3));
        const double sv = (cs.dist == 0) ?
          inv_cum_hazard(e, cs.e_haz, cs.e_fin, cs.e_cum) :
          fs_dist_time(e, cs.dist, cs.shape, cs.scale);
        const double dr = sp.has_dropout ?
          inv_cum_hazard(fs_exp_of(U(k, 7)), cs.d_haz, cs.d_fin, cs.d_cum) :
          FS_POS_INF;
        const double tt = (sv <= dr) ? sv : dr;
        out.surv[row] = sv;
        out.dro[row]  = dr;
        out.tte[row]  = tt;
        out.evt[row]  = event_first(sv, dr);
        out.cal[row]  = acc[k] + tt;
      } else {
        const IdCellSpec& cs = sp.id[g][c];
        IdDraws x;
        x.e01   = fs_exp_of(U(k, 3));
        x.e02   = fs_exp_of(U(k, 4));
        x.u_sw  = U(k, 5);
        x.e_osp = fs_exp_of(U(k, 6));
        x.dr    = sp.has_dropout ?
          inv_cum_hazard(fs_exp_of(U(k, 7)), cs.d_haz, cs.d_fin, cs.d_cum) :
          FS_POS_INF;
        // The draws of the switching rules are read by id_subject() only in
        // the cells that use the rules (cs.pre, cs.post), so that their
        // logarithms are computed only there; the uniform numbers of the
        // patient are the same either way.
        if (cs.pre) {
          x.e_a = fs_exp_of(U(k, 8));
          x.e_b = fs_exp_of(U(k, 9));
          x.e_c = fs_exp_of(U(k, 10));
          x.e_d = fs_exp_of(U(k, 11));
        } else {
          x.e_a = x.e_b = x.e_c = x.e_d = FS_NA_REAL;
        }
        if (cs.post) {
          x.e_e = fs_exp_of(U(k, 12));
          x.e_f = fs_exp_of(U(k, 13));
        } else {
          x.e_e = x.e_f = FS_NA_REAL;
        }
        x.o   = (sp.switch_start > 0.0) ?
          std::max(sp.switch_start - acc[k], 0.0) : 0.0;
        const double dr1 = cs.has_d1 ?
          inv_cum_hazard(fs_exp_of(U(k, 14)), cs.d1_haz, cs.d1_fin, cs.d1_cum) :
          FS_POS_INF;
        const IdOut s  = id_subject(cs, x);
        const IdObs ob = id_observe(s, x.dr, dr1);
        out.e1s[row]   = s.e1_t;
        out.e2s[row]   = s.e2_t;
        out.dro[row]   = x.dr;
        out.d1[row]    = dr1;
        out.e1t[row]   = ob.e1_tt;
        out.e1e[row]   = ob.e1_evt;
        out.e2t[row]   = ob.e2_tt;
        out.e2e[row]   = ob.e2_evt;
        out.e1c[row]   = acc[k] + ob.e1_tt;
        out.e2c[row]   = acc[k] + ob.e2_tt;
        out.inter[row] = s.intermediate;
        out.sw[row]    = s.switched;
        out.st[row]    = s.sw_time;
      }
    }
  }
}

#endif
