# Checks in R that the change of .dunnett_p() for speed (FastSurvival 2.1.0,
# M4f, 2026-12-02) keeps the values.
#
# The function of the package is compared by identical() with the code before
# the change, tools/combtest/dunnett_p_all_rows.R (a copy of R/dot-dunnett_p.R
# of commit 15221ee, checked by its MD5 with LF line ends), on random inputs
# as in dunnett_same_values.py: one to eight hypotheses, allocation ratios all
# equal, two values, or all different, any number of selected hypotheses per
# trial (also none), and thresholds of +-5, +-9 and +-40. Self-checks: a
# change of one unit in the last place is found, and two changed copies of the
# new code (the matrices of the distinct ratios added in another order; the
# ratio of the first hypothesis used for all) give different values.
#
# Then combtest_fast() with the code before the change (copies of
# combtest_fast() and .intersection_p() whose enclosing environment holds the
# old .dunnett_p(); the package is not changed) is compared with
# combtest_fast() by identical() on the call (c) of
# tools/timings/time_adapt_combtest.R with details = TRUE (equal ratios and
# ratios 1, 2, 1), and both are timed alternately on the call with equal
# ratios (combtest_fast() is R code, so that devtools::load_all() is enough).
#
# Run from the package root after devtools::load_all():
#   source("tools/combtest/dunnett_same_values.R")
# It writes tools/combtest/dunnett_same_values_R_output.txt.

if (!"FastSurvival" %in% loadedNamespaces()) library(FastSurvival)
ns <- asNamespace("FastSurvival")
out_path <- file.path("tools", "combtest", "dunnett_same_values_R_output.txt")
lines <- c("Check that the change of .dunnett_p() for speed keeps the values (M4f)",
           sprintf("Run at: %s", format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
           sprintf("%s; FastSurvival %s; BLAS %s", R.version.string,
                   as.character(utils::packageVersion("FastSurvival")),
                   basename(extSoftVersion()[["BLAS"]])), "")
say <- function(...) {
  lines <<- c(lines, sprintf(...))
}

# The code before the change, checked by its MD5 with LF line ends
src <- file.path("tools", "combtest", "dunnett_p_all_rows.R")
tmp <- tempfile(fileext = ".R")
con <- file(tmp, "wb")
writeLines(readLines(src), con, sep = "\n")
close(con)
md5 <- unname(tools::md5sum(tmp))
say("dunnett_p_all_rows.R: MD5 %s (expected 72a67f5f42893adf45fe9747a853feb3): %s", md5,
    if (md5 == "72a67f5f42893adf45fe9747a853feb3") "OK" else "FAIL")
before_env <- new.env(parent = ns)
sys.source(src, envir = before_env)
dunnett_before <- get(".dunnett_p", envir = before_env)
dunnett_after <- get(".dunnett_p", envir = ns)
gh <- ns$.gauss_hermite(128L)

# Changed copy 1: the matrices of the distinct ratios added one ratio after
# the other (not in the order of the hypotheses)
changed_order <- function(c, lambda, sel, gh) {
  out <- stats::pnorm(c, lower.tail = FALSE)
  multi <- rowSums(sel) != 1L
  if (!any(multi)) {
    return(out)
  }
  cm <- c[multi]
  sm <- sel[multi, , drop = FALSE]
  n <- length(cm)
  q <- length(gh$x)
  acc <- matrix(0, n, q)
  for (u in unique(lambda)) {
    js <- which(lambda == u & colSums(sm) > 0L)
    if (length(js) == 0L) {
      next
    }
    s <- sqrt(1 - u^2)
    lp <- stats::pnorm((matrix(cm, n, q) - matrix(u * gh$x, n, q, byrow = TRUE)) / s,
                       log.p = TRUE)
    acc <- acc + rowSums(sm[, js, drop = FALSE]) * lp
  }
  low <- as.vector(exp(acc) %*% gh$w)
  res <- 1 - low
  small <- low >= 0.5
  res[small] <- as.vector(-expm1(acc[small, , drop = FALSE]) %*% gh$w)
  out[multi] <- res
  out
}

# Random inputs
set.seed(20261202)
n_cases <- 600L
kinds <- c("equal", "two", "different")
n_kind <- c(equal = 0L, two = 0L, different = 0L)
eq_kind <- n_kind
found_ulp <- FALSE
found_order <- 0L
found_first <- 0L
n_rows <- 0L
n_none <- 0L
for (i_case in seq_len(n_cases) - 1L) {
  m <- sample.int(8L, 1L)
  n <- sample.int(199L, 1L)
  kind <- kinds[i_case %% 3L + 1L]
  r <- switch(kind,
              equal = rep(1, m),
              two = sample(c(1, 2), m, replace = TRUE),
              different = stats::runif(m, 0.3, 3))
  lambda <- sqrt(r / (1 + r))
  sel <- matrix(stats::runif(n * m) < stats::runif(1, 0.2, 0.9), n, m)
  none <- rowSums(sel) == 0L
  keep_none <- stats::runif(n) < 0.05
  sel[none & !keep_none, sample.int(m, 1L)] <- TRUE
  if (i_case %% 5L == 0L) {
    sel[, sample.int(m, 1L)] <- TRUE
  }
  cc <- stats::rnorm(n, 0, 2.5)
  ext <- stats::runif(n) < 0.1
  cc[ext] <- sample(c(-40, -9, -5, 5, 9, 40), sum(ext), replace = TRUE)
  n_rows <- n_rows + n
  n_none <- n_none + sum(rowSums(sel) == 0L)
  a <- dunnett_before(cc, lambda, sel, gh)
  b <- dunnett_after(cc, lambda, sel, gh)
  n_kind[kind] <- n_kind[kind] + 1L
  eq_kind[kind] <- eq_kind[kind] + identical(a, b)
  if (!found_ulp) {
    k <- which(b > 0 & b < 1)
    if (length(k) > 0L) {
      b1 <- b
      b1[k[1L]] <- b1[k[1L]] * (1 + .Machine$double.eps)
      found_ulp <- !identical(a, b1)
    }
  }
  found_order <- found_order + !identical(a, changed_order(cc, lambda, sel, gh))
  found_first <- found_first + !identical(a, dunnett_after(cc, rep(lambda[1L], m), sel, gh))
}
say("Random cases: %d (%d trials, %d of them without a selected hypothesis)", n_cases,
    n_rows, n_none)
for (kind in kinds) {
  say("  ratios %s: identical in %d of %d cases", kind, eq_kind[[kind]], n_kind[[kind]])
}
say("Self-checks:")
say("  a change of one unit in the last place is found: %s", found_ulp)
say("  changed copy 1 (ratios added in another order) differs in %d cases", found_order)
say("  changed copy 2 (first ratio for all hypotheses) differs in %d cases", found_first)
ok_values <- md5 == "72a67f5f42893adf45fe9747a853feb3" && all(eq_kind == n_kind) &&
  found_ulp && found_order > 0L && found_first > 0L

# combtest_fast() before and after the change: the call (c) of
# tools/timings/time_adapt_combtest.R
ip_before <- ns$.intersection_p
environment(ip_before) <- before_env
assign(".intersection_p", ip_before, envir = before_env)
combtest_before <- ns$combtest_fast
environment(combtest_before) <- before_env
set.seed(1)
nsim_c <- 10000L
ev <- c(150, 300)
make_h <- function(delta) {
  z1 <- stats::rnorm(nsim_c, delta * sqrt(ev[1]) / 2)
  z2 <- (sqrt(ev[1]) * z1 + sqrt(ev[2] - ev[1]) *
           stats::rnorm(nsim_c, delta * sqrt(ev[2] - ev[1]) / 2)) / sqrt(ev[2])
  data.frame(sim = rep(seq_len(nsim_c), each = 2L), look = rep(1:2, nsim_c),
             logrank.z = -as.vector(rbind(z1, z2)), n.event = rep(ev, nsim_c))
}
dat_c <- list(H1 = make_h(0), H2 = make_h(0.15), H3 = make_h(0.3))
z_look1 <- vapply(dat_c, function(x) -x$logrank.z[x$look == 1L], numeric(nsim_c))
keep_c <- matrix(FALSE, nsim_c, 3L, dimnames = list(NULL, names(dat_c)))
keep_c[cbind(seq_len(nsim_c), max.col(z_look1, ties.method = "first"))] <- TRUE
b_c <- gsbound_fast(c(0.5, 1))
say("")
say("combtest_fast() before and after the change (10000 trials, 3 hypotheses, 2 looks):")
same_ct <- c()
for (al in list(1, c(1, 2, 1))) {
  r_before <- combtest_before(dat_c, bounds = b_c, selected = keep_c, intersection = "dunnett",
                              alloc = al, details = TRUE)
  r_after <- combtest_fast(dat_c, bounds = b_c, selected = keep_c, intersection = "dunnett",
                           alloc = al, details = TRUE)
  same <- identical(r_before, r_after)
  same_ct <- c(same_ct, same)
  say("  alloc = c(%s), details = TRUE: identical results %s (rejections of H1, H2, H3: %s)",
      paste(al, collapse = ", "), same,
      paste(sprintf("%.4f", r_after$summary$probability[1:3]), collapse = ", "))
}
reps <- 3L
t_before <- numeric(0)
t_after <- numeric(0)
call_before <- function() {
  combtest_before(dat_c, bounds = b_c, selected = keep_c, intersection = "dunnett")
}
call_after <- function() {
  combtest_fast(dat_c, bounds = b_c, selected = keep_c, intersection = "dunnett")
}
call_after()
for (i in seq_len(reps)) {
  t_before <- c(t_before, system.time(call_before())[["elapsed"]])
  t_after <- c(t_after, system.time(call_after())[["elapsed"]])
}
say("  elapsed seconds of %d alternate runs (alloc = 1, details = FALSE):", reps)
say("    before: median %.2f, min %.2f, max %.2f", stats::median(t_before), min(t_before),
    max(t_before))
say("    after:  median %.2f, min %.2f, max %.2f", stats::median(t_after), min(t_after),
    max(t_after))
say("    ratio of the medians: %.1f", stats::median(t_before) / stats::median(t_after))
ok <- ok_values && all(same_ct)
say("")
say("RESULT: %s", if (ok) "PASS" else "FAIL")
writeLines(lines, out_path)
message(paste(lines, collapse = "\n"))
