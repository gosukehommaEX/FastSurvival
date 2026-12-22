# Summary of the validation of FastSurvival for the article on FastSurvival
# for the Journal of Statistical Software (Section 6, Table 5). The
# validation scripts in inst/validation/ write their results to
# inst/validation/results/; this script reads these files and writes
#   validation_summary.csv  one row per script and group of comparisons (the
#                           reference package or source, or the part of the
#                           script): the numbers of comparisons by verdict
#                           (PASS, EXPLAINED, FAIL, INFO); the column
#                           self_test marks the groups of the self-tests of
#                           validate_generation.R and validate_switching.R,
#                           whose changed comparisons are expected to FAIL
#   validation_runs.csv     one row per script: the line of its summary
#                           (*_summary.md) that gives the date and the R
#                           version of the run, its line of versions, and
#                           the packages whose version in these lines differs
#                           from the installed version
#   validation_tests.csv    the numbers of test files and test_that() blocks
#                           in tests/testthat
#   validation_extremes.csv the largest standardized difference (measure "z":
#                           the absolute difference from the reference divided
#                           by its standard error) and the largest simulated
#                           type I error rate (measure "error rate") among
#                           the comparisons that PASS without a self-test, by
#                           script and group. The mean numbers of events of
#                           part a of validate_adapt.R, which the cyclic order
#                           of allocation of rpact affects (reason E8 of
#                           explained.csv), are a group of their own
# validate_coxph.R counts its comparisons by fit in validate_coxph_summary.csv;
# these counts are copied into validation_summary.csv with the unit "fits".
# The script stops if a results file has a verdict other than PASS,
# EXPLAINED, FAIL and INFO, or a script with no known grouping column, and
# warns if a comparison that is not a self-test is FAIL.
#
# Run from the package root (FastSurvival.Rproj) after the validation scripts,
# with FastSurvival 2.1.0 installed from CRAN (checked by machine_info.R):
#   source("tools/jss/data/validation_summary.R")

if (!dir.exists(file.path("inst", "validation", "results"))) {
  stop("Run the script from the package root, after the validation scripts.",
       call. = FALSE)
}
source(file.path("tools", "jss", "data", "machine_info.R"))
out_dir <- paper_out_dir
res_dir <- file.path("inst", "validation", "results")

# Column that groups the comparisons of each script.
group_col <- c(adapt = "part", bounds = "reference", condpower = "source",
               generation = "source", graph = "source", helpers = "source",
               size = "comparison", switching = "source")
verdicts <- c("PASS", "EXPLAINED", "FAIL", "INFO")

files <- sort(list.files(res_dir, pattern = "^validate_.*_results\\.csv$"))
scripts <- sub("^validate_(.*)_results\\.csv$", "\\1", files)
unknown <- setdiff(scripts, names(group_col))
if (length(unknown) > 0L) {
  stop("No grouping column for validate_", paste(unknown, collapse = ", validate_"),
       ".R; add it to group_col.", call. = FALSE)
}

summ <- list()
for (i in seq_along(files)) {
  x <- utils::read.csv(file.path(res_dir, files[i]), stringsAsFactors = FALSE)
  bad <- setdiff(unique(x$verdict), verdicts)
  if (length(bad) > 0L) {
    stop(files[i], " has the verdicts ", paste(bad, collapse = ", "), call. = FALSE)
  }
  g <- x[[group_col[[scripts[i]]]]]
  for (grp in sort(unique(g))) {
    v <- x$verdict[g == grp]
    counts <- vapply(verdicts, function(k) sum(v == k), integer(1))
    summ[[length(summ) + 1L]] <- data.frame(
      script = paste0("validate_", scripts[i], ".R"), group = grp, unit = "comparisons",
      t(counts), total = length(v), stringsAsFactors = FALSE)
  }
}
cox_file <- file.path(res_dir, "validate_coxph_summary.csv")
if (file.exists(cox_file)) {
  cx <- utils::read.csv(cox_file, stringsAsFactors = FALSE)
  for (j in seq_len(nrow(cx))) {
    summ[[length(summ) + 1L]] <- data.frame(
      script = "validate_coxph.R", group = cx$group[j], unit = "fits",
      PASS = cx$PASS[j], EXPLAINED = cx$EXPLAINED[j], FAIL = cx$FAIL[j], INFO = 0L,
      total = cx$fits[j], stringsAsFactors = FALSE)
  }
}
summ <- do.call(rbind, summ)
rownames(summ) <- NULL
stopifnot(all(summ$PASS + summ$EXPLAINED + summ$FAIL + summ$INFO == summ$total))
summ$self_test <- startsWith(summ$group, "self-test")
if (any(summ$FAIL[!summ$self_test] > 0)) {
  warning("Comparisons FAIL in: ",
          paste(unique(summ$script[summ$FAIL > 0 & !summ$self_test]), collapse = ", "),
          call. = FALSE)
}
utils::write.csv(summ, file.path(out_dir, "validation_summary.csv"), row.names = FALSE)

# Date, R version and package versions of each run, from its summary.
md_files <- sort(list.files(res_dir, pattern = "^validate_.*_summary\\.md$"))
runs <- do.call(rbind, lapply(md_files, function(f) {
  txt <- readLines(file.path(res_dir, f), warn = FALSE)
  gen <- grep("^Generated by", txt, value = TRUE)[1L]
  ver <- grep("^Versions:", txt, value = TRUE)[1L]
  lines <- paste(gen, if (is.na(ver)) "" else ver)
  # "name x.y.z" pairs: a package name followed by a version number
  m <- regmatches(lines, gregexpr("[A-Za-z][A-Za-z0-9.]+ [0-9]+[.-][0-9]+([.-][0-9]+)*",
                                  lines))[[1L]]
  m <- m[!startsWith(m, "version ") & !grepl(" [0-9]{4}-", m)]
  pkg <- sub(" .*$", "", m)
  used <- sub("^[^ ]+ ", "", m)
  differs <- character(0)
  for (k in seq_along(pkg)) {
    inst <- suppressWarnings(utils::packageDescription(pkg[k], fields = "Version"))
    if (is.na(inst)) next
    if (package_version(gsub("-", ".", used[k])) != package_version(gsub("-", ".", inst))) {
      differs <- c(differs, sprintf("%s %s (installed %s)", pkg[k], used[k], inst))
    }
  }
  data.frame(summary = f, generated = gen, versions = if (is.na(ver)) "" else ver,
             differs_from_installed = paste(differs, collapse = "; "),
             stringsAsFactors = FALSE)
}))
utils::write.csv(runs, file.path(out_dir, "validation_runs.csv"), row.names = FALSE)

# Test files and test_that() blocks.
test_files <- list.files(file.path("tests", "testthat"), pattern = "^test.*\\.R$",
                         full.names = TRUE)
n_blocks <- sum(vapply(test_files, function(f) {
  sum(grepl("^\\s*test_that\\(", readLines(f, warn = FALSE)))
}, integer(1)))
utils::write.csv(data.frame(quantity = c("test files", "test_that() blocks"),
                            value = c(length(test_files), n_blocks)),
                 file.path(out_dir, "validation_tests.csv"), row.names = FALSE)

# Largest standardized differences and simulated type I error rates.
num <- function(x) suppressWarnings(as.numeric(x))
extremes <- list()
for (i in seq_along(files)) {
  x <- utils::read.csv(file.path(res_dir, files[i]), stringsAsFactors = FALSE)
  g <- x[[group_col[[scripts[i]]]]]
  if (scripts[i] == "adapt") {
    g[g == "a" & startsWith(x$quantity, "events in stage")] <- "a, mean numbers of events"
  }
  # The scripts with a column z, and those that give it in other columns.
  z <- if (scripts[i] == "graph") {
    ifelse(x$criterion == "4se", (num(x$value) - num(x$reference_value)) / num(x$se), NA)
  } else if (scripts[i] == "size") {
    ifelse(x$comparison == "b", num(x$value), NA)
  } else if (!is.null(x$z) && scripts[i] != "condpower") {
    num(x$z)
  } else {
    rep(NA_real_, nrow(x))
  }
  # A type I error rate is compared with its level plus 4 standard errors.
  rate <- rep(NA_real_, nrow(x))
  is_rate <- grepl("error rate", x$quantity) & startsWith(paste0(x$criterion), "<= ")
  if (any(is_rate)) rate[is_rate] <- num(x[[if (scripts[i] == "graph") "value" else "fastsurvival"]])[is_rate]
  use <- x$verdict == "PASS" & !startsWith(g, "self-test")
  for (measure in c("z", "error rate")) {
    v <- if (measure == "z") abs(z) else rate
    for (grp in unique(g[use & !is.na(v)])) {
      k <- which(use & !is.na(v) & g == grp)
      extremes[[length(extremes) + 1L]] <- data.frame(
        script = paste0("validate_", scripts[i], ".R"), group = grp, measure = measure,
        comparisons = length(k), largest = max(v[k]),
        quantity = x$quantity[k][which.max(v[k])], stringsAsFactors = FALSE)
    }
  }
}
extremes <- do.call(rbind, extremes)
utils::write.csv(extremes, file.path(out_dir, "validation_extremes.csv"), row.names = FALSE)

print(summ, row.names = FALSE)
print(extremes, row.names = FALSE)
print(runs[, c("summary", "differs_from_installed")], row.names = FALSE)
