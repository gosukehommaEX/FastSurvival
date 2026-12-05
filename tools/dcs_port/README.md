# Code taken from DesignComplexSurvival

FastSurvival 2.1.0 takes the computation of the group sequential bounds and
of the conditional power under a given mean and covariance (`.cond_probs()`
and `.cond_moments()`, used by `condpower_fast(under = "mean")`) from the
DesignComplexSurvival package (DCS), which has the same author, so that the
two packages give the same results. The function bodies and the algorithms
are not changed; only the names of the exported functions that the code calls
(`gs_spend()` to `gsspend_fast()`, `gs_bounds()` to the internal
`.gs_bounds()`, `gs_prob()` to `gsprob_fast()`), the names of the options
(`DesignComplexSurvival.*` to `FastSurvival.*`), and the names of arguments,
columns and list elements, which FastSurvival writes with a dot in place of
the underscore as its other names (`info_frac` to `info.frac`, `alpha_spent`
to `alpha.spent`, `cond_power` to `cond.power`; the list is `NAME_RENAMES` of
`check_port.py`, decided on 2026-12-02), are changed. The exported
`gsbound_fast()` calls `.gs_bounds()` and adds the bounds of Haybittle-Peto
type, the conversion of futility bounds given as hazard ratios
(`fut.scale = "hr"`, 2026-12-05) and the bounds as hazard ratios, and the
class of the result.

| File | Content |
|------|---------|
| `check_port.py` | Compares the code of each ported function with DCS after the renames; any other difference is FAIL. `--self-check` changes one character of each function in memory and confirms that it is reported, and leaves out each name of `NAME_RENAMES` in turn and confirms that some function is then reported. The result is written to `check_port.log`. |
| `py/gsref.py` | Independent reference: spending functions and first-crossing probabilities by the recursion of Armitage, McPherson and Rowe on a fine grid, and bounds by root finding |
| `py/verify_dcs_values.py` | Checks the expected values of the ported tests of DCS (statistics with independent increments) with `gsref.py` |
| `py/hp_expected.py` | Expected values of the bounds of Haybittle-Peto type |
| `py/hr_expected.py` | Expected values of the futility bounds on the hazard ratio scale (`fut.scale = "hr"`, 2026-12-05): the conversion `z = -log(hr) sqrt(p0 p1 d)`, the efficacy bounds with the converted bounds binding, and the bounds as hazard ratios; run with `python3 -I -B hr_expected.py` from `py/` |
| `py/*_output.txt`, `py/versions.txt` | Outputs of the scripts and the versions of Python, numpy and scipy |

Run the check from the folder that holds the FastSurvival source folder,
with the path of the DesignComplexSurvival source folder, for example:

```
python3 -B FastSurvival/tools/dcs_port/check_port.py \
  --dcs path/to/DesignComplexSurvival \
  --fs FastSurvival --self-check
```

When a ported function is changed in DCS, make the same change in
FastSurvival (or the reverse) and run the check again.
