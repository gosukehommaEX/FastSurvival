// Invert a unit-exponential target through a piecewise-exponential cumulative
// hazard. For a single hazard this is target / hazard. Mirrors the inversion
// used by draw_exp in simdata_core_full.
static inline double inv_cum_hazard(double tgt,
                                    const std::vector<double>& hazard,
                                    const std::vector<double>& fin_time,
                                    const std::vector<double>& cum_haz) {
  const int n_int = (int) hazard.size();
  if (n_int == 1) return (hazard[0] > 0.0) ? tgt / hazard[0] : R_PosInf;
  int lo = 0, hi = n_int - 1;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (cum_haz[mid] <= tgt) lo = mid + 1; else hi = mid;
  }
  int k = lo;
  if (cum_haz[k] > tgt && k > 0) --k;
  // A zero hazard in the last piece gives an infinite time.
  return (hazard[k] > 0.0) ? fin_time[k] + (tgt - cum_haz[k]) / hazard[k]
                           : R_PosInf;
}

// Event indicator of min(t, dr): ties count as events, and a subject with
// neither a finite event time nor a finite dropout time is censored.
static inline int event_first(double t, double dr) {
  return (t < dr || (t == dr && std::isfinite(t))) ? 1 : 0;
}

// Transition, switching, and dropout specification of one subgroup cell.
struct IdCellSpec {
  std::vector<double> h01_haz, h01_fin, h01_cum;
  std::vector<double> h02_haz, h02_fin, h02_cum;
  std::vector<double> h12_haz, h12_fin, h12_cum;
  std::vector<double> h12s_haz, h12s_fin, h12s_cum;
  std::vector<double> d_haz, d_fin, d_cum;
  double sw;
  // Switching rules added in 2.0.0 (see id_subject()).
  std::vector<double> h0s_haz, h0s_fin, h0s_cum;     // switch before the event
  std::vector<double> h01s_haz, h01s_fin, h01s_cum;  // event after that switch
  std::vector<double> h02s_haz, h02s_fin, h02s_cum;  // death after that switch
  std::vector<double> h1s_haz, h1s_fin, h1s_cum;     // switch after the event
  double aft;      // acceleration factor of the time after a switch; 0 if none
  bool pre;        // h0s is positive in some piece
  bool post;       // h1s is positive in some piece
  bool forward;    // post-event hazards in the time since randomization
  bool h12s_same;  // h12s on the clock of the post-event hazards
  bool censor_e1;  // first endpoint censored at a switch before the event
};

// ---- Switching rules of one subject ---------------------------------- //
// Plain C++ (no R objects apart from R_PosInf and NA_REAL), so that these
// functions can be compiled and checked on their own.

// Cumulative hazard at x of a piecewise-exponential specification (in the
// representation used by inv_cum_hazard()).
static inline double cum_hazard_at(double x,
                                   const std::vector<double>& hazard,
                                   const std::vector<double>& fin_time,
                                   const std::vector<double>& cum_haz) {
  if (!(x > 0.0)) return 0.0;
  if (std::isinf(x)) return R_PosInf;
  const int n_int = (int) hazard.size();
  if (n_int == 1) return hazard[0] * x;
  int k = (int) (std::upper_bound(fin_time.begin(), fin_time.end(), x) -
                 fin_time.begin()) - 1;
  if (k < 0) k = 0;
  return cum_haz[k] + hazard[k] * (x - fin_time[k]);
}

// Event time on a clock, given survival to the clock value 'start', from the
// unit exponential draw 'e' (the inverse of the cumulative hazard).
static inline double draw_after(double start, double e,
                                const std::vector<double>& hazard,
                                const std::vector<double>& fin_time,
                                const std::vector<double>& cum_haz) {
  return inv_cum_hazard(cum_hazard_at(start, hazard, fin_time, cum_haz) + e,
                        hazard, fin_time, cum_haz);
}

// Random numbers of one subject: those of FastSurvival 1.2.0 and those of the
// switching rules (drawn only when the rule is used in the cell).
struct IdDraws {
  double e01, e02, u_sw, e_osp, dr;  // dr is the dropout time
  double e_a, e_b, e_c, e_d;         // switch before the intermediate event
  double e_e, e_f;                   // switch after the intermediate event
};

// Latent times of one subject.
struct IdOut {
  double e1_t, e2_t, sw_time;
  int intermediate, switched;
  bool e1_censored;                  // first endpoint censored at the switch
};

// Times of one subject of the illness-death model with the switching rules.
// The post-event clock has the value u0 at the intermediate event t01: 0 on
// the reset clock and t01 on the forward clock (the time since
// randomization), and a clock value u is the time since randomization
// t01 + (u - u0). Competing events are independent latent times.
static IdOut id_subject(const IdCellSpec& sp, const IdDraws& x) {
  IdOut o;
  o.intermediate = 0;
  o.switched     = 0;
  o.sw_time      = NA_REAL;
  o.e1_censored  = false;
  const double t01 = inv_cum_hazard(x.e01, sp.h01_haz, sp.h01_fin, sp.h01_cum);
  const double t02 = inv_cum_hazard(x.e02, sp.h02_haz, sp.h02_fin, sp.h02_cum);
  const double dr  = x.dr;

  // Switch before the intermediate event, when it comes before the
  // intermediate event, the terminal event, and dropout. The intermediate and
  // terminal events after it follow h01s and h02s (time since randomization,
  // given survival to the switch), and the terminal event after a later
  // intermediate event follows h12s on the post-event clock.
  if (sp.pre) {
    const double s0 = inv_cum_hazard(x.e_a, sp.h0s_haz, sp.h0s_fin, sp.h0s_cum);
    if (s0 < t01 && s0 < t02 && s0 < dr) {
      o.switched    = 1;
      o.sw_time     = s0;
      o.e1_censored = sp.censor_e1;
      const double p = draw_after(s0, x.e_b, sp.h01s_haz, sp.h01s_fin,
                                  sp.h01s_cum);
      const double d = draw_after(s0, x.e_c, sp.h02s_haz, sp.h02s_fin,
                                  sp.h02s_cum);
      if (p < d) {
        o.intermediate = 1;
        o.e1_t = p;
        const double u0 = sp.forward ? p : 0.0;
        const double u  = draw_after(u0, x.e_d, sp.h12s_haz, sp.h12s_fin,
                                     sp.h12s_cum);
        o.e2_t = sp.forward ? u : p + u;
      } else {
        o.e1_t = d;
        o.e2_t = d;
      }
      return o;
    }
  }

  if (t02 <= t01) {
    // Direct terminal event before any intermediate event.
    o.e1_t = t02;
    o.e2_t = t02;
    return o;
  }

  // Intermediate event first. A switch at it requires the intermediate event
  // to be observed, that is, on or before dropout.
  o.intermediate = 1;
  o.e1_t = t01;
  const bool sw_at = (x.u_sw < sp.sw) && (t01 <= dr);
  const bool aft   = sp.aft > 0.0;
  if (!sp.forward && !sp.post && !aft) {
    // Switching at the intermediate event only, on the reset clock: the
    // computation of simdata_core_id().
    double osp;
    if (sw_at) {
      o.switched = 1;
      o.sw_time  = t01;
      osp = inv_cum_hazard(x.e_osp, sp.h12s_haz, sp.h12s_fin, sp.h12s_cum);
    } else {
      osp = inv_cum_hazard(x.e_osp, sp.h12_haz, sp.h12_fin, sp.h12_cum);
    }
    o.e2_t = t01 + osp;
    return o;
  }

  const double u0 = sp.forward ? t01 : 0.0;
  // Clock value of the terminal event without switching.
  const double u = sp.forward ?
    draw_after(u0, x.e_osp, sp.h12_haz, sp.h12_fin, sp.h12_cum) :
    inv_cum_hazard(x.e_osp, sp.h12_haz, sp.h12_fin, sp.h12_cum);
  double u_end = u;
  if (sw_at) {
    o.switched = 1;
    o.sw_time  = t01;
    if (aft) {
      u_end = u0 + sp.aft * (u - u0);
    } else if (sp.forward && sp.h12s_same) {
      u_end = draw_after(u0, x.e_osp, sp.h12s_haz, sp.h12s_fin, sp.h12s_cum);
    } else {
      u_end = u0 + inv_cum_hazard(x.e_osp, sp.h12s_haz, sp.h12s_fin,
                                  sp.h12s_cum);
    }
  } else if (sp.post) {
    // Switch after the intermediate event, when it comes before the terminal
    // event without switching and before dropout.
    const double w = sp.forward ?
      draw_after(u0, x.e_e, sp.h1s_haz, sp.h1s_fin, sp.h1s_cum) :
      inv_cum_hazard(x.e_e, sp.h1s_haz, sp.h1s_fin, sp.h1s_cum);
    const double w_time = sp.forward ? w : t01 + w;
    if (w < u && w_time < dr) {
      o.switched = 1;
      o.sw_time  = w_time;
      if (aft) {
        u_end = w + sp.aft * (u - w);
      } else if (sp.h12s_same) {
        u_end = draw_after(w, x.e_f, sp.h12s_haz, sp.h12s_fin, sp.h12s_cum);
      } else {
        u_end = w + inv_cum_hazard(x.e_f, sp.h12s_haz, sp.h12s_fin,
                                   sp.h12s_cum);
      }
    }
  }
  o.e2_t = sp.forward ? u_end : t01 + u_end;
  return o;
}
// ---- End of the switching rules -------------------------------------- //
