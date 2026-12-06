// Check of graphtest_algo.h against the decisions of graph_reference.py.
// Mode 1: full table of sets. Mode 2: start with the full set only and add
// the sets reported as missing, as graphtest_fast() does in R; the results
// must be the same. Mode 3 (2026-12-06, M7e): bounds for each trial
// (Design::ntrial), as with graphtest_fast(info.type = "observed"): the
// bounds of trial s are those of the case shifted by delta_s = 0.25 ((s mod
// 7) - 3), and so are its statistics and futility bounds, so that its
// decisions are those of mode 1 only when the bounds of the trial itself are
// looked up. The futility bounds are read for each trial.
#include "../../src/graphtest_algo.h"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <map>
#include <cmath>
static std::ifstream in;
static double rd() { std::string s; in >> s; return std::strtod(s.c_str(), 0); }
static int ri() { std::string s; in >> s; return std::atoi(s.c_str()); }
int main(int argc, char** argv) {
  in.open(argv[1]);
  int ncase = ri();
  long n_trial = 0, n_bad = 0, n_bad2 = 0, n_bad3 = 0, n_level_bad = 0, n_rej = 0, n_fut = 0, n_missing_rounds = 0;
  for (int cs = 0; cs < ncase; ++cs) {
    graphtest::Design d;
    d.m = ri(); d.ncol = ri(); d.look_back = ri() != 0; d.fut_hyp = ri(); double alpha = rd();
    d.hyp.resize(d.ncol); d.look.resize(d.ncol); d.nlook.resize(d.m);
    for (int c = 0; c < d.ncol; ++c) d.hyp[c] = ri();
    for (int c = 0; c < d.ncol; ++c) d.look[c] = ri();
    for (int i = 0; i < d.m; ++i) d.nlook[i] = ri();
    int nf = ri(); std::vector<double> fut_design(nf); for (int k = 0; k < nf; ++k) fut_design[k] = rd();
    int nt = ri();
    std::map<long long, std::vector<double> > full_b, full_w;
    for (int r = 0; r < nt; ++r) {
      long long J = ri(); std::vector<double> b(d.ncol), w(d.m);
      for (int c = 0; c < d.ncol; ++c) b[c] = rd();
      for (int i = 0; i < d.m; ++i) w[i] = rd();
      full_b[J] = b; full_w[J] = w;
    }
    graphtest::Design d2 = d;
    int row = 0;
    for (auto& kv : full_b) { d.row_of[kv.first] = row++; d.bounds.insert(d.bounds.end(), kv.second.begin(), kv.second.end()); }
    long long full = (1LL << d.m) - 1;
    d2.row_of[full] = 0; d2.bounds = full_b[full];
    int ntr = ri();
    // mode 3: the table of mode 1 with a block of ntr rows (one per trial)
    // for each set, in the order of the rows of the sets
    graphtest::Design d3 = d;
    d3.ntrial = ntr;
    d3.bounds.clear();
    {
      std::vector<long long> key_of(full_b.size());
      for (auto& kv : d.row_of) key_of[kv.second] = kv.first;
      for (size_t rr = 0; rr < key_of.size(); ++rr) {
        const std::vector<double>& b = full_b[key_of[rr]];
        for (int s = 0; s < ntr; ++s) {
          const double delta = 0.25 * ((s % 7) - 3);
          for (int c = 0; c < d.ncol; ++c) d3.bounds.push_back(b[c] + delta);
        }
      }
    }
    for (int s = 0; s < ntr; ++s) {
      std::vector<double> z(d.ncol), t(d.ncol);
      for (int c = 0; c < d.ncol; ++c) z[c] = rd();
      for (int c = 0; c < d.ncol; ++c) t[c] = rd();
      std::vector<double> fb(nf > 0 ? nf : 1); for (int k = 0; k < nf; ++k) fb[k] = rd();
      const double* fut = d.fut_hyp >= 0 ? fb.data() : 0;
      std::vector<int> ec(d.m), ea(d.m); for (int i = 0; i < d.m; ++i) ec[i] = ri(); for (int i = 0; i < d.m; ++i) ea[i] = ri();
      int ef = ri(); std::vector<double> el(d.m); for (int i = 0; i < d.m; ++i) el[i] = rd();
      ++n_trial;
      graphtest::TrialResult r = graphtest::run_trial(d, z.data(), t.data(), fut);
      bool ok = r.missing == -1 && r.fut_col == ef;
      for (int i = 0; i < d.m; ++i) {
        ok = ok && r.rej_col[i] == ec[i] && r.rej_at[i] == ea[i];
        if (r.rej_col[i] >= 0) {
          ++n_rej;
          double lev = alpha * full_w[r.rej_set[i]][i];
          if (!(std::fabs(lev - el[i]) <= 1e-12)) ++n_level_bad;
        }
      }
      if (r.fut_col >= 0) ++n_fut;
      if (!ok) { ++n_bad; if (n_bad <= 5) std::printf("mismatch case %d trial %d\n", cs, s); }
      // mode 2: lazy table
      graphtest::TrialResult r2;
      while (true) {
        r2 = graphtest::run_trial(d2, z.data(), t.data(), fut);
        if (r2.missing == -1) break;
        ++n_missing_rounds;
        int nr = (int)d2.row_of.size();
        d2.row_of[r2.missing] = nr;
        std::vector<double>& b = full_b[r2.missing];
        d2.bounds.insert(d2.bounds.end(), b.begin(), b.end());
      }
      bool ok2 = r2.fut_col == r.fut_col;
      for (int i = 0; i < d.m; ++i) ok2 = ok2 && r2.rej_col[i] == r.rej_col[i] && r2.rej_at[i] == r.rej_at[i] && r2.rej_set[i] == r.rej_set[i];
      if (!ok2) ++n_bad2;
      // mode 3: bounds of each trial, shifted with the statistics
      const double delta = 0.25 * ((s % 7) - 3);
      std::vector<double> z3(d.ncol), fb3(fb.size());
      for (int c = 0; c < d.ncol; ++c) z3[c] = z[c] + delta;
      for (size_t k = 0; k < fb.size(); ++k) fb3[k] = fb[k] + delta;
      const double* fut3 = d.fut_hyp >= 0 ? fb3.data() : 0;
      graphtest::TrialResult r3 = graphtest::run_trial(d3, z3.data(), t.data(), fut3, s);
      bool ok3 = r3.missing == -1 && r3.fut_col == r.fut_col;
      for (int i = 0; i < d.m; ++i) ok3 = ok3 && r3.rej_col[i] == r.rej_col[i] && r3.rej_at[i] == r.rej_at[i] && r3.rej_set[i] == r.rej_set[i];
      if (!ok3) ++n_bad3;
    }
  }
  std::printf("trials %ld, rejections %ld, futility stops %ld, mismatches %ld, lazy-table mismatches %ld, per-trial-table mismatches %ld, level mismatches %ld, sets added lazily %ld\n",
              n_trial, n_rej, n_fut, n_bad, n_bad2, n_bad3, n_level_bad, n_missing_rounds);
  return (n_bad || n_bad2 || n_bad3 || n_level_bad) ? 1 : 0;
}
