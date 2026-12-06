// Check of id_subject() and id_observe() of src/idsubject_algo.h.
//
// Reads cases written by idsubject_cases.py (one subject per line: the flags
// and parameters of a cell, the piecewise hazards, and the random numbers)
// and writes, for every case, the latent times, the switch, and the observed
// times of the first and the terminal endpoint, with 17 significant digits.
// The values are compared with the independent Python reference by
// idsubject_compare.py. The harness also runs id_subject() of FastSurvival
// 2.0.0 (idsubject_2.0.0.inc, the code removed from src/simdata_core_id.cpp
// at commit b3f65d3) and reports any difference from the new code in a case
// without switching from a calendar time (o = 0), where the two must agree
// bit for bit. The last number of a case is gumbel_theta (the Gumbel copula of
// the latent times, added in 2.1.0; 0 without it); the cases with the copula
// are not compared with 2.0.0.
#include <cstdio>
#include <cstring>
#include <cmath>
#include <vector>
#include <limits>
#include <algorithm>
#include "../../src/idsubject_algo.h"

namespace oldv {
#define R_PosInf (std::numeric_limits<double>::infinity())
#define NA_REAL (std::numeric_limits<double>::quiet_NaN())
#include "idsubject_2.0.0.inc"
#undef R_PosInf
#undef NA_REAL
}

struct Pw { std::vector<double> haz, fin, cum; };

static Pw read_pw(FILE* f) {
  int k;
  if (fscanf(f, "%d", &k) != 1) { fprintf(stderr, "bad input\n"); exit(1); }
  Pw p;
  p.haz.resize(k);
  for (int i = 0; i < k; ++i) fscanf(f, "%lf", &p.haz[i]);
  std::vector<double> br(k > 0 ? k - 1 : 0);
  for (int i = 0; i < k - 1; ++i) fscanf(f, "%lf", &br[i]);
  if (k > 1) {
    // piecewise_precompute(): fin_time are the starts of the pieces and
    // cum_haz the cumulative hazard there.
    p.fin.push_back(0.0);
    for (int i = 0; i < k - 1; ++i) p.fin.push_back(br[i]);
    p.cum.push_back(0.0);
    for (int i = 0; i < k - 1; ++i)
      p.cum.push_back(p.cum.back() + p.haz[i] * (p.fin[i + 1] - p.fin[i]));
  }
  return p;
}

template <typename S> static void set_spec(S& sp, const Pw* w) {
  sp.h01_haz = w[0].haz; sp.h01_fin = w[0].fin; sp.h01_cum = w[0].cum;
  sp.h02_haz = w[1].haz; sp.h02_fin = w[1].fin; sp.h02_cum = w[1].cum;
  sp.h12_haz = w[2].haz; sp.h12_fin = w[2].fin; sp.h12_cum = w[2].cum;
  sp.h12s_haz = w[3].haz; sp.h12s_fin = w[3].fin; sp.h12s_cum = w[3].cum;
  sp.h0s_haz = w[4].haz; sp.h0s_fin = w[4].fin; sp.h0s_cum = w[4].cum;
  sp.h01s_haz = w[5].haz; sp.h01s_fin = w[5].fin; sp.h01s_cum = w[5].cum;
  sp.h02s_haz = w[6].haz; sp.h02s_fin = w[6].fin; sp.h02s_cum = w[6].cum;
  sp.h1s_haz = w[7].haz; sp.h1s_fin = w[7].fin; sp.h1s_cum = w[7].cum;
}

static bool same(double a, double b) {
  if (std::isnan(a) && std::isnan(b)) return true;
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: harness cases.txt\n"); return 1; }
  FILE* f = fopen(argv[1], "r");
  int n;
  fscanf(f, "%d", &n);
  long n_old = 0, n_old_diff = 0;
  for (int c = 0; c < n; ++c) {
    int pre, post, fwd, same_clock, cens;
    double aft, sw;
    fscanf(f, "%d %d %d %d %d %lf %lf", &pre, &post, &fwd, &same_clock, &cens,
           &aft, &sw);
    Pw w[8];
    for (int k = 0; k < 8; ++k) w[k] = read_pw(f);
    double d[13];
    for (int k = 0; k < 13; ++k) fscanf(f, "%lf", &d[k]);
    double gumbel_theta;
    if (fscanf(f, "%lf", &gumbel_theta) != 1) { fprintf(stderr, "bad input\n"); exit(1); }
    IdCellSpec sp;
    set_spec(sp, w);
    sp.sw = sw; sp.aft = aft; sp.pre = pre; sp.post = post; sp.forward = fwd;
    sp.h12s_same = same_clock; sp.censor_e1 = cens; sp.has_d1 = false;
    sp.gumbel_theta = gumbel_theta;
    IdDraws x;
    x.e01 = d[0]; x.e02 = d[1]; x.u_sw = d[2]; x.e_osp = d[3]; x.dr = d[4];
    x.e_a = d[5]; x.e_b = d[6]; x.e_c = d[7]; x.e_d = d[8]; x.e_e = d[9];
    x.e_f = d[10]; x.o = d[11];
    const double dr1 = d[12];
    const IdOut s = id_subject(sp, x);
    const IdObs ob = id_observe(s, x.dr, dr1);
    printf("%.17g %.17g %.17g %d %d %d %.17g %d %.17g %d\n", s.e1_t, s.e2_t,
           s.sw_time, s.intermediate, s.switched, (int) s.e1_censored,
           ob.e1_tt, ob.e1_evt, ob.e2_tt, ob.e2_evt);
    if (x.o == 0.0 && gumbel_theta == 0.0) {
      oldv::IdCellSpec so;
      set_spec(so, w);
      so.sw = sw; so.aft = aft; so.pre = pre; so.post = post; so.forward = fwd;
      so.h12s_same = same_clock; so.censor_e1 = cens;
      oldv::IdDraws xo;
      xo.e01 = d[0]; xo.e02 = d[1]; xo.u_sw = d[2]; xo.e_osp = d[3];
      xo.dr = d[4]; xo.e_a = d[5]; xo.e_b = d[6]; xo.e_c = d[7];
      xo.e_d = d[8]; xo.e_e = d[9]; xo.e_f = d[10];
      const oldv::IdOut so2 = oldv::id_subject(so, xo);
      ++n_old;
      // Observed first endpoint of 2.0.0 (simulate_group_id_sub()).
      const double dr = xo.dr;
      const double e1_tt = so2.e1_censored ? so2.sw_time :
        ((so2.e1_t <= dr) ? so2.e1_t : dr);
      const int e1_evt = so2.e1_censored ? 0 : oldv::event_first(so2.e1_t, dr);
      bool ok = same(so2.e1_t, s.e1_t) && same(so2.e2_t, s.e2_t) &&
        same(so2.sw_time, s.sw_time) && so2.intermediate == s.intermediate &&
        so2.switched == s.switched && so2.e1_censored == s.e1_censored;
      if (!std::isfinite(dr1)) {
        ok = ok && same(e1_tt, ob.e1_tt) && e1_evt == ob.e1_evt;
      }
      if (!ok) ++n_old_diff;
    }
  }
  fclose(f);
  fprintf(stderr, "cases %d; with o = 0: %ld, differences from 2.0.0: %ld\n",
          n, n_old, n_old_diff);
  return 0;
}
