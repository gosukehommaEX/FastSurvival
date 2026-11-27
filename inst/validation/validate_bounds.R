# Validation of the group sequential bounds of gsbound_fast() (FastSurvival
# 2.1.0) against DesignComplexSurvival, gsDesign, rpact, lrstat and
# gsDesign2.
#
# Run from the package root with the version to be validated installed (for
# example after devtools::install()) or loaded with devtools::load_all():
#   source("inst/validation/validate_bounds.R")
# The run takes less than a minute. It writes to inst/validation/results/:
#   validate_bounds_results.csv  one row per compared bound
#   validate_bounds_summary.md   summary, generated from the results
#
# Each bound of gsbound_fast() is compared with the bound of the same design
# computed by another package:
#   DesignComplexSurvival::gs_bounds() (the code of gsbound_fast() is taken
#     from it; tools/dcs_port/check_port.py checks the code): PASS when the
#     two are identical;
#   gsDesign::gsDesign(), rpact::getDesignGroupSequential(),
#     lrstat::getBound() and gsDesign2::gs_power_npe(): PASS when the
#     absolute difference is at most 1e-5 (the accuracy of the numerical
#     integration of these packages).
# Otherwise the verdict is FAIL. A package that is not installed is reported
# as INFO. The bounds of Haybittle-Peto type (sf_eff = "HP") are compared with
# typeOfDesign = "HP" of rpact. The designs cover two to five looks, the
# levels of a graphical procedure (0.00625 to 0.05) and all spending
# functions, and futility bounds by beta spending (binding and non-binding)
# for gsDesign and gsDesign2.
#
# Self-check: the comparison is run again with the bounds of gsbound_fast()
# increased by 1e-4; every comparison that was PASS must then be FAIL.

if (!"FastSurvival" %in% loadedNamespaces()) library(FastSurvival)
stopifnot(exists("gsbound_fast", envir = asNamespace("FastSurvival")))

res_dir <- file.path("inst", "validation", "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
tol <- 1e-5
has <- function(pkg) requireNamespace(pkg, quietly = TRUE)

info_sets <- list(c(0.5, 1), c(0.3, 0.65, 1), c(0.2, 0.4, 0.6, 0.8, 1))
alphas <- c(0.00625, 0.0125, 0.025, 0.05)
sfs <- list(list(sf = "OF", par = NULL), list(sf = "Pocock", par = NULL),
            list(sf = "HSD", par = -4), list(sf = "HSD", par = 1),
            list(sf = "power", par = 3))

# Bounds of another package for an efficacy-only design, or NULL when the
# package is not installed or has no counterpart.
ref_bounds <- function(pkg, tt, alpha, sf, par) {
  k <- length(tt)
  if (!has(pkg)) {
    return(NULL)
  }
  switch(pkg,
    DesignComplexSurvival = DesignComplexSurvival::gs_bounds(
      tt, alpha = alpha, sf_eff = sf, param_eff = par)$upper,
    gsDesign = {
      fun <- switch(sf, OF = gsDesign::sfLDOF, Pocock = gsDesign::sfLDPocock,
                    HSD = gsDesign::sfHSD, power = gsDesign::sfPower)
      gsDesign::gsDesign(k = k, test.type = 1, alpha = alpha, timing = tt,
                         sfu = fun, sfupar = if (is.null(par)) 0 else par)$upper$bound
    },
    rpact = {
      type <- c(OF = "asOF", Pocock = "asP", HSD = "asHSD", power = "asKD")[[sf]]
      args <- list(kMax = k, alpha = alpha, sided = 1, typeOfDesign = type,
                   informationRates = tt)
      if (!is.null(par)) args$gammaA <- par
      do.call(rpact::getDesignGroupSequential, args)$criticalValues
    },
    lrstat = {
      type <- c(OF = "sfOF", Pocock = "sfP", HSD = "sfHSD", power = "sfKD")[[sf]]
      lrstat::getBound(k = k, informationRates = tt, alpha = alpha,
                       typeAlphaSpending = type,
                       parameterAlphaSpending = if (is.null(par)) NA_real_ else par)
    },
    NULL)
}

rows <- list()
add <- function(design, reference, look, fs, ref, criterion) {
  rows[[length(rows) + 1L]] <<- data.frame(
    design = design, reference = reference, look = look, fastsurvival = fs,
    reference_value = if (is.null(ref)) NA_real_ else ref, criterion = criterion,
    stringsAsFactors = FALSE)
}

# Efficacy-only designs
for (tt in info_sets) {
  for (alpha in alphas) {
    for (s in sfs) {
      design <- sprintf("K%d_alpha%s_%s%s", length(tt), format(alpha), s$sf,
                        if (is.null(s$par)) "" else format(s$par))
      fs <- gsbound_fast(tt, alpha = alpha, sf_eff = s$sf, param_eff = s$par)$upper
      for (pkg in c("DesignComplexSurvival", "gsDesign", "rpact", "lrstat")) {
        ref <- ref_bounds(pkg, tt, alpha, s$sf, s$par)
        crit <- if (pkg == "DesignComplexSurvival") "identical" else "abs:1e-5"
        for (k in seq_along(tt)) {
          add(design, pkg, k, fs[k], if (is.null(ref)) NULL else ref[k], crit)
        }
      }
    }
  }
}

# Haybittle-Peto type against rpact (constant interim bound 3)
for (tt in info_sets[2:3]) {
  for (alpha in c(0.0125, 0.025)) {
    design <- sprintf("K%d_alpha%s_HP3", length(tt), format(alpha))
    fs <- gsbound_fast(tt, alpha = alpha, sf_eff = "HP",
                       param_eff = stats::pnorm(3, lower.tail = FALSE))$upper
    ref <- if (has("rpact")) {
      rpact::getDesignGroupSequential(kMax = length(tt), alpha = alpha, sided = 1,
                                      typeOfDesign = "HP", constantBoundsHP = 3,
                                      informationRates = tt)$criticalValues
    } else NULL
    for (k in seq_along(tt)) {
      add(design, "rpact", k, fs[k], if (is.null(ref)) NULL else ref[k], "abs:1e-5")
    }
  }
}

# Futility bounds by beta spending against gsDesign (test.type 4: non-binding,
# 3: binding) and gsDesign2 (non-binding)
for (tt in info_sets) {
  for (tt_type in c(4, 3)) {
    design <- sprintf("K%d_beta_HSD-2_%s", length(tt),
                      if (tt_type == 3) "binding" else "nonbinding")
    if (!has("gsDesign")) {
      next
    }
    x <- gsDesign::gsDesign(k = length(tt), test.type = tt_type, alpha = 0.025,
                            beta = 0.1, sfu = gsDesign::sfLDOF,
                            sfl = gsDesign::sfHSD, sflpar = -2, timing = tt)
    mu <- x$delta * sqrt(x$n.I)
    b <- gsbound_fast(x$timing, futility = "beta", sf_fut = "HSD", param_fut = -2,
                      beta = 0.1, mean = mu, binding = (tt_type == 3))
    for (k in seq_along(tt)) {
      add(paste0(design, "_upper"), "gsDesign", k, b$upper[k], x$upper$bound[k],
          "abs:1e-5")
      add(paste0(design, "_lower"), "gsDesign", k, b$lower[k], x$lower$bound[k],
          "abs:1e-5")
    }
    if (tt_type == 4 && has("gsDesign2")) {
      info <- x$n.I
      g2 <- as.data.frame(gsDesign2::gs_power_npe(
        theta = mu / sqrt(info), info = info,
        upper = gsDesign2::gs_spending_bound,
        upar = list(sf = gsDesign::sfLDOF, total_spend = 0.025, param = NULL,
                    timing = NULL),
        lower = gsDesign2::gs_spending_bound,
        lpar = list(sf = gsDesign::sfHSD, total_spend = 0.1, param = -2,
                    timing = NULL),
        binding = FALSE))
      up2 <- g2$z[g2$bound == "upper"][order(g2$analysis[g2$bound == "upper"])]
      lo2 <- g2$z[g2$bound == "lower"][order(g2$analysis[g2$bound == "lower"])]
      for (k in seq_along(tt)) {
        add(paste0(design, "_upper"), "gsDesign2", k, b$upper[k], up2[k], "abs:1e-5")
        if (k < length(tt)) {
          add(paste0(design, "_lower"), "gsDesign2", k, b$lower[k], lo2[k], "abs:1e-5")
        }
      }
    }
  }
}

res <- do.call(rbind, rows)

verdict <- function(fs, ref, criterion) {
  ifelse(is.na(ref), "INFO",
         ifelse(criterion == "identical",
                ifelse(fs == ref, "PASS", "FAIL"),
                ifelse(abs(fs - ref) <= tol, "PASS", "FAIL")))
}
res$abs_diff <- abs(res$fastsurvival - res$reference_value)
res$verdict <- verdict(res$fastsurvival, res$reference_value, res$criterion)

# Self-check: changed bounds must fail every comparison that passed
changed <- verdict(res$fastsurvival + 1e-4, res$reference_value, res$criterion)
self_check_ok <- all(changed[res$verdict == "PASS"] == "FAIL")

utils::write.csv(res, file.path(res_dir, "validate_bounds_results.csv"),
                 row.names = FALSE)
ver <- function(p) {
  if (has(p)) as.character(utils::packageVersion(p)) else "not installed"
}
tab <- table(res$reference, res$verdict)
md <- c(
  "# Validation of gsbound_fast()",
  "",
  sprintf("Generated by inst/validation/validate_bounds.R on %s with %s.",
          format(Sys.time(), "%Y-%m-%d %H:%M %Z"), R.version.string),
  "",
  sprintf("Versions: FastSurvival %s, DesignComplexSurvival %s, gsDesign %s, rpact %s, lrstat %s, gsDesign2 %s.",
          ver("FastSurvival"), ver("DesignComplexSurvival"), ver("gsDesign"),
          ver("rpact"), ver("lrstat"), ver("gsDesign2")),
  "",
  "| Reference | PASS | FAIL | INFO |",
  "|---|---|---|---|",
  vapply(rownames(tab), function(r) {
    g <- function(v) if (v %in% colnames(tab)) tab[r, v] else 0L
    sprintf("| %s | %d | %d | %d |", r, g("PASS"), g("FAIL"), g("INFO"))
  }, character(1)),
  "",
  sprintf("Largest absolute difference against gsDesign, rpact, lrstat and gsDesign2: %.2e.",
          suppressWarnings(max(res$abs_diff[res$criterion != "identical"], na.rm = TRUE))),
  "",
  sprintf("Self-check (bounds of gsbound_fast() increased by 1e-4 fail every comparison that passed): %s.",
          if (self_check_ok) "OK" else "FAILED")
)
writeLines(md, file.path(res_dir, "validate_bounds_summary.md"))
message(paste(md, collapse = "\n"))
if (!self_check_ok) stop("The self-check of validate_bounds.R failed.", call. = FALSE)
if (any(res$verdict == "FAIL")) {
  stop(sum(res$verdict == "FAIL"), " comparisons failed; see ",
       file.path(res_dir, "validate_bounds_results.csv"), call. = FALSE)
}
