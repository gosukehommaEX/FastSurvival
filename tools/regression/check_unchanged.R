# Regression check (tools/regression/README.md): runs the test files of
# FastSurvival 2.0.0 stored in the reference with the development version,
# records the hashes of the values of the calls to the exported functions of
# 2.0.0, and compares them with the reference made by make_reference.R.
#
# Run from the package root (FastSurvival.Rproj) after
# devtools::load_all():
#   devtools::load_all()
#   source("tools/regression/check_unchanged.R")
# It writes tools/regression/output/check_unchanged.csv (one row per checked
# block) and check_unchanged_summary.txt, and stops with an error when a block
# differs or the self-check fails.
#
# Verdict of a block:
#   PASS       every call has the same hash of its value as in the reference;
#   EXPLAINED  the hashes of some calls differ, but the hashes with every
#              double rounded to 10 significant digits are the same for all
#              calls (reason E1 of tools/regression/explained.csv: a
#              difference in the last digits from other compiler options);
#   FAIL       otherwise (another function was called, another number of
#              calls, an error, or a value that differs in the first 10
#              significant digits).
#
# Self-checks on one block: with the value of its first call changed by 1 in
# one element, the block must be FAIL; with a change in the last digits
# (relative 1e-14), EXPLAINED; and without a change, PASS.

reg_dir <- file.path("tools", "regression")
if (!dir.exists(reg_dir)) {
  stop("Run the script from the package root of FastSurvival.", call. = FALSE)
}
if (!("FastSurvival" %in% loadedNamespaces())) {
  stop("Load the development version first with devtools::load_all().",
       call. = FALSE)
}
source(file.path(reg_dir, "regression_core.R"))
suppressPackageStartupMessages(library(testthat))

ref <- readRDS(file.path(reg_dir, "reference", "reference_2.0.0.rds"))
if (!identical(ref$meta$format, 2L)) {
  stop("The reference was made by an earlier version of make_reference.R; ",
       "make it again in an R session without devtools::load_all().",
       call. = FALSE)
}
explained <- utils::read.csv(file.path(reg_dir, "explained.csv"),
                             stringsAsFactors = FALSE)
stopifnot(identical(explained$id, "E1"))
fs_version <- getNamespaceVersion("FastSurvival")
message("Reference: FastSurvival ", ref$meta$fastsurvival, " (",
        ref$meta$created, "); now: FastSurvival ", fs_version)

checked <- ref$blocks[ref$blocks$checked, , drop = FALSE]
files <- unique(checked$file)
t0 <- proc.time()[["elapsed"]]
run <- reg_run_files(ref$file_exprs[files], ref$targets)
elapsed <- proc.time()[["elapsed"]] - t0
run_keys <- vapply(run, reg_key, character(1))
names(run) <- run_keys

compare_block <- function(key, new_block) {
  old_calls <- ref$calls[[key]]
  if (is.null(new_block)) {
    return(list(result = "FAIL", detail = "block not run"))
  }
  if (new_block$status != "ok") {
    return(list(result = "FAIL", detail = new_block$status))
  }
  new_calls <- new_block$calls
  if (length(new_calls) != length(old_calls)) {
    return(list(result = "FAIL",
                detail = sprintf("%d calls instead of %d", length(new_calls),
                                 length(old_calls))))
  }
  last_digits <- integer(0)
  for (i in seq_along(old_calls)) {
    o <- old_calls[[i]]
    n <- new_calls[[i]]
    if (!identical(o$fn, n$fn)) {
      return(list(result = "FAIL",
                  detail = sprintf("call %d: %s instead of %s", i, n$fn, o$fn)))
    }
    if (!identical(o$hash, n$hash)) {
      if (identical(o$hash10, n$hash10)) {
        last_digits <- c(last_digits, i)
        next
      }
      same_summary <- identical(o$summary, n$summary)
      return(list(result = "FAIL",
                  detail = sprintf("call %d (%s): value changed%s. Before: %s. Now: %s",
                                   i, o$fn,
                                   if (same_summary) " (same summary)" else "",
                                   o$summary, n$summary)))
    }
  }
  if (length(last_digits) > 0L) {
    return(list(result = "EXPLAINED",
                detail = sprintf(paste("E1: %d of %d calls (%s) differ only beyond",
                                       "10 significant digits"),
                                 length(last_digits), length(old_calls),
                                 paste(vapply(old_calls[last_digits],
                                              function(cl) cl$fn, character(1)),
                                       collapse = ", "))))
  }
  list(result = "PASS", detail = sprintf("%d calls", length(old_calls)))
}

res <- lapply(checked$key, function(k) compare_block(k, run[[k]]))
out <- data.frame(key = checked$key, desc = checked$desc,
                  n_calls = checked$n_calls,
                  result = vapply(res, function(r) r$result, character(1)),
                  detail = vapply(res, function(r) r$detail, character(1)),
                  stringsAsFactors = FALSE)

# Self-checks on the first checked block of the first file: a change by 1
# must be FAIL, a change in the last digits EXPLAINED, and no change PASS.
sc_key <- checked$key[1L]
sc_file <- checked$file[1L]
sc_index <- checked$index[1L]
sc_result <- function(mode) {
  r <- reg_run_files(ref$file_exprs[sc_file], ref$targets,
                     mutate_file = sc_file, mutate_block = sc_index,
                     quiet = TRUE, mutate_mode = mode)
  k <- vapply(r, reg_key, character(1))
  compare_block(sc_key, r[[match(sc_key, k)]])$result
}
sc_large <- sc_result("large")
sc_small <- sc_result("small")
sc_plain <- out$result[out$key == sc_key]
self_check_ok <- identical(sc_large, "FAIL") && identical(sc_small, "EXPLAINED") &&
  identical(sc_plain, "PASS")

out_dir <- file.path(reg_dir, "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(out, file.path(out_dir, "check_unchanged.csv"),
                 row.names = FALSE)
summary_lines <- c(
  sprintf("Regression check of FastSurvival %s against the reference of %s (%s)",
          fs_version, ref$meta$fastsurvival, ref$meta$created),
  sprintf("Run at %s with %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
          R.version.string),
  sprintf("Blocks checked: %d (calls: %d); PASS: %d; EXPLAINED: %d; FAIL: %d; %.1f s",
          nrow(out), sum(out$n_calls), sum(out$result == "PASS"),
          sum(out$result == "EXPLAINED"), sum(out$result == "FAIL"), elapsed),
  sprintf(paste("Self-check on %s: changed by 1 %s, changed in the last digits %s,",
                "unchanged %s: %s"),
          sc_key, sc_large, sc_small, sc_plain,
          if (self_check_ok) "OK" else "FAILED"),
  if (any(out$result == "EXPLAINED")) {
    c("Blocks EXPLAINED (E1 of tools/regression/explained.csv):",
      paste(" ", out$key[out$result == "EXPLAINED"],
            out$detail[out$result == "EXPLAINED"]))
  },
  if (any(out$result == "FAIL")) {
    c("Blocks that differ:", paste(" ", out$key[out$result == "FAIL"],
                                   out$detail[out$result == "FAIL"]))
  }
)
writeLines(summary_lines, file.path(out_dir, "check_unchanged_summary.txt"))
message(paste(summary_lines, collapse = "\n"))
if (!self_check_ok) {
  stop("The self-check of the regression check failed.", call. = FALSE)
}
if (any(out$result == "FAIL")) {
  stop(sum(out$result == "FAIL"), " blocks differ from the reference; see ",
       file.path(out_dir, "check_unchanged_summary.txt"), call. = FALSE)
}
