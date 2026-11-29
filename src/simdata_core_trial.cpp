// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <cstdint>
#include <string>
using namespace Rcpp;

// ------------------------------------------------------------------ //
//  Generation in one enrollment stream per simulated trial (2.1.0)
// ------------------------------------------------------------------ //
// Used by simdata_fast() with adaptable = TRUE and for more than two groups
// with the illness-death model or subgroups. The generation of one simulated
// trial is trial_generate() of trial_algo.h, a header without R (see its
// comments for the order of the random numbers, the accrual, the allocation,
// and the subgroup cells), with the generators of trial_rng.h; the random
// numbers do not come from the dqrng stream of the R session. This file reads
// the specification built by simdata_fast_trial() in R and writes the data
// frame.
#define FS_POS_INF R_PosInf
#define FS_NA_REAL NA_REAL
// Standard normal quantile z with log P(Z > z) = lp, for the lognormal
// distribution of trial_algo.h.
static inline double fs_qnorm_upper_log(double lp) {
  return R::qnorm(lp, 0.0, 1.0, 0, 1);
}
#include "trial_algo.h"
#include "idcell_rcpp.h"

static std::vector<double> num_vec(const NumericVector& x) {
  return std::vector<double>(x.begin(), x.end());
}

// [[Rcpp::export]]
DataFrame simdata_core_trial(
    int nsim,
    const IntegerVector& n_grp,       // group sizes
    const NumericVector& a_time,      // accrual breakpoints (complete)
    const NumericVector& acc_cum,     // expected cumulative number enrolled
    int alloc_method,                 // 0 permuted, 1 simple
    const NumericVector& cum_alloc,   // cumulative allocation probabilities
    int n_cell,
    const List& cum_prev,             // per group: cumulative prevalence
    const List& cell_prob,            // per group: cell probabilities
    bool fixed_alloc,
    const IntegerMatrix& level_table, // n_cell x n_fac (0 cols: no subgroups)
    const CharacterVector& sub_names,
    int model,                        // 0 single endpoint, 1 illness-death
    const List& cells,                // per group: list of cell specifications
    bool has_dropout,
    bool has_d1,
    double switch_start,
    double seed,
    double stream
) {
  TrialSpec sp;
  sp.n_groups = n_grp.size();
  sp.n_total  = 0;
  for (int g = 0; g < sp.n_groups; ++g) {
    sp.n_grp.push_back(n_grp[g]);
    sp.n_total += n_grp[g];
  }
  sp.a_time       = num_vec(a_time);
  sp.acc_cum      = num_vec(acc_cum);
  sp.alloc_method = alloc_method;
  sp.cum_alloc    = num_vec(cum_alloc);
  sp.n_cell       = n_cell;
  sp.fixed_alloc  = fixed_alloc;
  sp.model        = model;
  sp.has_dropout  = has_dropout;
  sp.switch_start = switch_start;
  sp.cum_prev.resize(sp.n_groups);
  sp.cell_prob.resize(sp.n_groups);
  sp.single.resize(sp.n_groups);
  sp.id.resize(sp.n_groups);
  for (int g = 0; g < sp.n_groups; ++g) {
    NumericVector cp = cum_prev[g];
    NumericVector pr = cell_prob[g];
    sp.cum_prev[g]  = num_vec(cp);
    sp.cell_prob[g] = num_vec(pr);
    List cg = cells[g];
    if (model == 0) {
      for (int c = 0; c < n_cell; ++c) {
        List x = cg[c];
        TrialSingleCell cs;
        cs.e_haz = list_vec(x, "e_haz");
        cs.e_fin = list_vec(x, "e_fin");
        cs.e_cum = list_vec(x, "e_cum");
        cs.dist  = as<int>(x["dist"]);
        cs.shape = as<double>(x["shape"]);
        cs.scale = as<double>(x["scale"]);
        cs.d_haz = list_vec(x, "d_haz");
        cs.d_fin = list_vec(x, "d_fin");
        cs.d_cum = list_vec(x, "d_cum");
        sp.single[g].push_back(cs);
      }
    } else {
      sp.id[g] = unpack_cells(cg);
    }
  }

  // The seed is a whole number within 2^53 (checked in R); a negative seed
  // is taken in two's complement.
  const std::uint64_t seed64 = (std::uint64_t) (std::int64_t) seed;
  const std::uint64_t stream64 = (std::uint64_t) stream;

  const int N = sp.n_total;
  // nsim * N fits in an int (check_output_size() in R).
  const int total = nsim * N;
  const int n_fac = level_table.ncol();

  IntegerVector sim_col(total), grp_col(total);
  NumericVector acc_col(total);
  std::vector<IntegerVector> sub_store(n_fac);
  for (int f = 0; f < n_fac; ++f) sub_store[f] = IntegerVector(total);
  // single endpoint
  NumericVector surv_col(model == 0 ? total : 0), tte_col(model == 0 ? total : 0),
                cal_col(model == 0 ? total : 0);
  IntegerVector evt_col(model == 0 ? total : 0);
  // both
  NumericVector dro_col(total);
  // illness-death
  const int tid = (model == 1) ? total : 0;
  NumericVector e1s(tid), e2s(tid), e1d(model == 1 && has_d1 ? total : 0),
                e1t(tid), e2t(tid), e1c(tid), e2c(tid), st(tid);
  IntegerVector e1e(tid), e2e(tid), inter(tid), sw(tid);

  TrialOut o;
  for (int s = 0; s < nsim; ++s) {
    if ((s & 255) == 0) Rcpp::checkUserInterrupt();
    trial_generate(sp, seed64, stream64, s, o);
    const int base = s * N;
    for (int r = 0; r < N; ++r) {
      const int i = base + r;
      sim_col[i] = s + 1;
      grp_col[i] = o.group[r] + 1;
      acc_col[i] = o.acc[r];
      for (int f = 0; f < n_fac; ++f)
        sub_store[f][i] = level_table(o.cell[r], f);
      dro_col[i] = o.dro[r];
      if (model == 0) {
        surv_col[i] = o.surv[r];
        tte_col[i]  = o.tte[r];
        evt_col[i]  = o.evt[r];
        cal_col[i]  = o.cal[r];
      } else {
        e1s[i] = o.e1s[r];
        e2s[i] = o.e2s[r];
        if (has_d1) e1d[i] = o.d1[r];
        e1t[i] = o.e1t[r];
        e1e[i] = o.e1e[r];
        e2t[i] = o.e2t[r];
        e2e[i] = o.e2e[r];
        e1c[i] = o.e1c[r];
        e2c[i] = o.e2c[r];
        inter[i] = o.inter[r];
        sw[i]    = o.sw[r];
        st[i]    = o.st[r];
      }
    }
  }

  List cols;
  cols["sim"]   = sim_col;
  cols["group"] = grp_col;
  for (int f = 0; f < n_fac; ++f)
    cols[std::string(sub_names[f])] = sub_store[f];
  cols["accrual_time"] = acc_col;
  if (model == 0) {
    cols["surv_time"]     = surv_col;
    cols["dropout_time"]  = dro_col;
    cols["tte"]           = tte_col;
    cols["event"]         = evt_col;
    cols["calendar_time"] = cal_col;
  } else {
    cols["e1_surv_time"]     = e1s;
    cols["e2_surv_time"]     = e2s;
    cols["dropout_time"]     = dro_col;
    if (has_d1) cols["e1_dropout_time"] = e1d;
    cols["e1_tte"]           = e1t;
    cols["e1_event"]         = e1e;
    cols["e2_tte"]           = e2t;
    cols["e2_event"]         = e2e;
    cols["e1_calendar_time"] = e1c;
    cols["e2_calendar_time"] = e2c;
    cols["intermediate"]     = inter;
    cols["switched"]         = sw;
    cols["switch_time"]      = st;
  }
  return DataFrame(cols);
}
