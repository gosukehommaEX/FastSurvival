// Check of graphtest_algo.h against the decisions of graph_reference.py.
// Mode 1: full table of sets. Mode 2: start with the full set only and add
// the sets reported as missing, as graphtest_fast() does in R; the results
// must be the same. The futility bounds are read for each trial.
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
  long n_trial = 0, n_bad = 0, n_bad2 = 0, n_level_bad = 0, n_rej = 0, n_fut = 0, n_missing_rounds = 0;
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
    }
  }
  std::printf("trials %ld, rejections %ld, futility stops %ld, mismatches %ld, lazy-table mismatches %ld, level mismatches %ld, sets added lazily %ld\n",
              n_trial, n_rej, n_fut, n_bad, n_bad2, n_level_bad, n_missing_rounds);
  return (n_bad || n_bad2 || n_level_bad) ? 1 : 0;
}
