// Check of trial_generate() of src/trial_algo.h (and of src/trial_rng.h and
// src/idsubject_algo.h) against tools/generation/trial_reference.py.
//
// usage: harness_trial spec.txt > rows.txt
// Reads a specification written by trial_cases.py (with its stages) and
// writes the rows of all its simulated trials (the simulated trial, then the
// columns of COLS_SINGLE or COLS_ID of trial_cases.py) with 17 significant
// digits, or the line "error <trial> <stage> <code>" for a trial to which a
// stage cannot be applied. The lognormal
// quantile fs_qnorm_upper_log() is computed here by bisection on the log of
// the upper tail of the standard normal distribution (R::qnorm in the
// package).
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>

static double log_upper(double z) {
  // log P(Z > z), accurate in both tails
  const double q = 0.5 * std::erfc(z / std::sqrt(2.0));
  if (q > 0.5) return std::log1p(-0.5 * std::erfc(-z / std::sqrt(2.0)));
  return std::log(q);
}

static double fs_qnorm_upper_log(double lp) {
  double lo = -40.0, hi = 40.0;  // log_upper is decreasing
  for (int it = 0; it < 200; ++it) {
    const double mid = 0.5 * (lo + hi);
    if (log_upper(mid) > lp) lo = mid; else hi = mid;
    if (hi - lo <= 1e-16 * std::fmax(1.0, std::fabs(mid))) break;
  }
  return 0.5 * (lo + hi);
}

#include "../../src/trial_algo.h"

static FILE* f;
static double rd() { double x; if (fscanf(f, "%lf", &x) != 1) exit(2); return x; }
static int ri() { int x; if (fscanf(f, "%d", &x) != 1) exit(2); return x; }

static void read_pw(std::vector<double>& haz, std::vector<double>& fin,
                    std::vector<double>& cum) {
  const int k = ri();
  haz.assign(k, 0.0);
  for (int i = 0; i < k; ++i) haz[i] = rd();
  std::vector<double> br(k > 0 ? k - 1 : 0);
  for (int i = 0; i < k - 1; ++i) br[i] = rd();
  fin.clear();
  cum.clear();
  if (k > 1) {
    fin.push_back(0.0);
    for (int i = 0; i < k - 1; ++i) fin.push_back(br[i]);
    cum.push_back(0.0);
    for (int i = 0; i < k - 1; ++i)
      cum.push_back(cum.back() + haz[i] * (fin[i + 1] - fin[i]));
  }
}

static void read_single(TrialSingleCell& cs) {
  read_pw(cs.e_haz, cs.e_fin, cs.e_cum);
  cs.dist = ri();
  cs.shape = rd();
  cs.scale = rd();
  read_pw(cs.d_haz, cs.d_fin, cs.d_cum);
}

static void read_id(IdCellSpec& cs) {
  cs.pre = ri(); cs.post = ri(); cs.forward = ri(); cs.h12s_same = ri();
  cs.censor_e1 = ri(); cs.aft = rd(); cs.sw = rd();
  read_pw(cs.h01_haz, cs.h01_fin, cs.h01_cum);
  read_pw(cs.h02_haz, cs.h02_fin, cs.h02_cum);
  read_pw(cs.h12_haz, cs.h12_fin, cs.h12_cum);
  read_pw(cs.h12s_haz, cs.h12s_fin, cs.h12s_cum);
  read_pw(cs.h0s_haz, cs.h0s_fin, cs.h0s_cum);
  read_pw(cs.h01s_haz, cs.h01s_fin, cs.h01s_cum);
  read_pw(cs.h02s_haz, cs.h02s_fin, cs.h02s_cum);
  read_pw(cs.h1s_haz, cs.h1s_fin, cs.h1s_cum);
  read_pw(cs.d_haz, cs.d_fin, cs.d_cum);
  cs.has_d1 = ri() != 0;
  read_pw(cs.d1_haz, cs.d1_fin, cs.d1_cum);
}

int main(int argc, char** argv) {
  if (argc < 2) return 1;
  f = fopen(argv[1], "r");
  unsigned long long seed;
  int stream, nsim;
  if (fscanf(f, "%llu %d %d", &seed, &stream, &nsim) != 3) return 2;
  TrialSpec sp;
  sp.n_groups = ri();
  sp.n_total = 0;
  for (int g = 0; g < sp.n_groups; ++g) {
    sp.n_grp.push_back(ri());
    sp.n_total += sp.n_grp.back();
  }
  const int I = ri();
  for (int i = 0; i <= I; ++i) sp.a_time.push_back(rd());
  for (int i = 0; i <= I; ++i) sp.acc_cum.push_back(rd());
  sp.alloc_method = ri();
  for (int g = 0; g < sp.n_groups; ++g) sp.cum_alloc.push_back(rd());
  sp.n_cell = ri();
  sp.fixed_alloc = ri() != 0;
  sp.cum_prev.resize(sp.n_groups);
  sp.cell_prob.resize(sp.n_groups);
  for (int g = 0; g < sp.n_groups; ++g) {
    for (int c = 0; c < sp.n_cell; ++c) sp.cum_prev[g].push_back(rd());
    for (int c = 0; c < sp.n_cell; ++c) sp.cell_prob[g].push_back(rd());
  }
  sp.model = ri();
  sp.has_dropout = ri() != 0;
  sp.switch_start = rd();
  sp.single.resize(sp.n_groups);
  sp.id.resize(sp.n_groups);
  for (int g = 0; g < sp.n_groups; ++g) {
    for (int c = 0; c < sp.n_cell; ++c) {
      if (sp.model == 0) {
        TrialSingleCell cs;
        read_single(cs);
        sp.single[g].push_back(cs);
      } else {
        IdCellSpec cs;
        read_id(cs);
        sp.id[g].push_back(cs);
      }
    }
  }
  const int n_stage = ri();
  for (int si = 0; si < n_stage; ++si) {
    TrialStage st;
    st.n_groups = ri();
    st.target_mode = ri();
    const int Gs = st.n_groups;
    for (int s = 0; s < nsim; ++s) {
      st.cutoff.push_back(rd());
      for (int g = 0; g < Gs; ++g) st.arms.push_back(ri());
      st.total.push_back(ri());
      for (int g = 0; g < Gs; ++g) st.n_arm.push_back(ri());
      for (int g = 0; g < Gs; ++g) st.alloc.push_back(rd());
      st.a_rate.push_back(rd());
      for (int c = 0; c < sp.n_cell; ++c) st.cells_ok.push_back(ri());
      for (int g = 0; g < Gs; ++g) st.stop.push_back(ri());
    }
    st.cum_prev.resize(Gs);
    st.cell_prob.resize(Gs);
    for (int g = 0; g < Gs; ++g) {
      for (int c = 0; c < sp.n_cell; ++c) st.cum_prev[g].push_back(rd());
      for (int c = 0; c < sp.n_cell; ++c) st.cell_prob[g].push_back(rd());
    }
    st.single.resize(Gs);
    st.id.resize(Gs);
    for (int g = 0; g < Gs; ++g) {
      for (int c = 0; c < sp.n_cell; ++c) {
        if (sp.model == 0) {
          TrialSingleCell cs;
          read_single(cs);
          st.single[g].push_back(cs);
        } else {
          IdCellSpec cs;
          read_id(cs);
          st.id[g].push_back(cs);
        }
      }
    }
    sp.stages.push_back(st);
  }
  fclose(f);
  TrialOut o;
  for (int s = 0; s < nsim; ++s) {
    const int code = trial_generate(sp, (std::uint64_t) seed,
                                    (std::uint64_t) stream, s, o);
    if (code != 0) {
      printf("error %d %d %d\n", s, o.err_stage, code);
      continue;
    }
    const int n_rows = (int) o.group.size();
    for (int r = 0; r < n_rows; ++r) {
      if (sp.model == 0) {
        printf("%d %d %d %.17g %.17g %.17g %.17g %d %.17g %d\n", s, o.group[r],
               o.cell[r], o.acc[r], o.surv[r], o.dro[r], o.tte[r], o.evt[r],
               o.cal[r], o.stage[r]);
      } else {
        printf("%d %d %d %.17g %.17g %.17g %.17g %.17g %.17g %d %.17g %d "
               "%.17g %.17g %d %d %.17g %d\n", s, o.group[r], o.cell[r],
               o.acc[r], o.e1s[r], o.e2s[r], o.dro[r], o.d1[r], o.e1t[r],
               o.e1e[r], o.e2t[r], o.e2e[r], o.e1c[r], o.e2c[r], o.inter[r],
               o.sw[r], o.st[r], o.stage[r]);
      }
    }
  }
  return 0;
}
