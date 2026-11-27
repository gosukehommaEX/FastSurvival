# Reference of the regression check (tools/regression/README.md): records the
# hashes of the values of all calls that the test files of FastSurvival 2.0.0
# make to its exported functions, with FastSurvival 2.0.0 installed from CRAN.
#
# Run once from the package root (FastSurvival.Rproj), with FastSurvival
# 2.0.0 installed from CRAN, in an R session in which the development version
# has not been loaded with devtools::load_all():
#   source("tools/regression/make_reference.R")
# With options(regression.smoke = TRUE) only the first three test files are
# run and nothing is saved, to measure the time per file first; the full run
# can follow in the same session.
#
# The test files are read from tests/testthat/ and must be those of 2.0.0
# (test_files_2.0.0.txt lists them with their MD5 sums, which are checked).
# Every file is run twice, and a
# block whose values differ between the two runs is marked nondeterministic
# and is not checked.

reg_dir <- file.path("tools", "regression")
if (!dir.exists(reg_dir)) {
  stop("Run the script from the package root of FastSurvival.", call. = FALSE)
}
source(file.path(reg_dir, "regression_core.R"))

# FastSurvival may already be loaded (for example by the smoke run); it must
# be the installed version 2.0.0, not the source folder loaded with
# devtools::load_all() (version 2.0.0.9000 or later).
loadNamespace("FastSurvival")
fs_version <- getNamespaceVersion("FastSurvival")
if (fs_version != "2.0.0") {
  stop("The reference needs FastSurvival 2.0.0 from CRAN, but version ",
       fs_version, " is loaded. Install it with ",
       "install.packages(\"FastSurvival\"), restart R and do not run ",
       "devtools::load_all() before this script.", call. = FALSE)
}
ns_path <- normalizePath(getNamespaceInfo("FastSurvival", "path"),
                         winslash = "/", mustWork = FALSE)
lib_path <- normalizePath(find.package("FastSurvival", lib.loc = .libPaths(),
                                       quiet = TRUE),
                          winslash = "/", mustWork = FALSE)
if (length(lib_path) == 0L || !(ns_path %in% lib_path)) {
  stop("FastSurvival is loaded from ", ns_path, ", not from the installed ",
       "package. Restart R and do not run devtools::load_all() before this ",
       "script.", call. = FALSE)
}
suppressPackageStartupMessages(library(testthat))

smoke <- isTRUE(getOption("regression.smoke"))
# The test files of 2.0.0 and their MD5 sums (test files added later, for the
# new functions, are not used).
listed <- utils::read.table(file.path(reg_dir, "test_files_2.0.0.txt"),
                            col.names = c("file", "md5"),
                            stringsAsFactors = FALSE)
test_files <- file.path("tests", "testthat", listed$file)
md5_now <- unname(tools::md5sum(test_files))
if (anyNA(md5_now) || any(md5_now != listed$md5)) {
  stop("These test files differ from those of FastSurvival 2.0.0: ",
       paste(listed$file[is.na(md5_now) | md5_now != listed$md5],
             collapse = ", "), call. = FALSE)
}
if (smoke) {
  test_files <- test_files[seq_len(min(3L, length(test_files)))]
}
file_exprs <- lapply(test_files, function(f) as.list(parse(f, keep.source = FALSE)))
names(file_exprs) <- basename(test_files)
targets <- sort(getNamespaceExports("FastSurvival"))

message("Run 1 of 2")
t0 <- proc.time()[["elapsed"]]
run1 <- reg_run_files(file_exprs, targets)
message("Run 2 of 2")
run2 <- reg_run_files(file_exprs, targets)
elapsed <- proc.time()[["elapsed"]] - t0

keys1 <- vapply(run1, reg_key, character(1))
keys2 <- vapply(run2, reg_key, character(1))
stopifnot(identical(keys1, keys2))
blocks <- data.frame(
  key = keys1,
  file = vapply(run1, function(b) b$file, character(1)),
  index = vapply(run1, function(b) b$index, integer(1)),
  desc = vapply(run1, function(b) as.character(b$desc)[1L], character(1)),
  status = vapply(run1, function(b) b$status, character(1)),
  n_calls = vapply(run1, function(b) length(b$calls), integer(1)),
  stringsAsFactors = FALSE
)
same <- mapply(function(a, b) {
  identical(a$status, b$status) && identical(reg_block_hash(a), reg_block_hash(b))
}, run1, run2)
blocks$deterministic <- same
blocks$checked <- blocks$status == "ok" & blocks$deterministic &
  blocks$n_calls > 0L

message(sprintf(paste("%d blocks: %d checked (%d calls), %d without calls,",
                      "%d skipped, %d with errors, %d nondeterministic;",
                      "%.1f s for the two runs"),
                nrow(blocks), sum(blocks$checked),
                sum(blocks$n_calls[blocks$checked]),
                sum(blocks$status == "ok" & blocks$n_calls == 0L),
                sum(startsWith(blocks$status, "skipped")),
                sum(startsWith(blocks$status, "error")),
                sum(blocks$status == "ok" & !blocks$deterministic), elapsed))
# Blocks that are not checked because they stopped with an error or were
# skipped under 2.0.0 (at most 20 are listed here; all are in the list of
# blocks of the reference)
not_ok <- which(blocks$status != "ok")
if (length(not_ok) > 0L) {
  message("Blocks not checked:")
  for (j in utils::head(not_ok, 20L)) {
    message(sprintf("  %s (%s): %s", blocks$key[j], blocks$desc[j],
                    blocks$status[j]))
  }
}

if (smoke) {
  message("Smoke run: nothing was saved. The time per file is shown above ",
          "for each of the two runs.")
} else {
  ref_dir <- file.path(reg_dir, "reference")
  dir.create(ref_dir, showWarnings = FALSE, recursive = TRUE)
  # Format 2: every call has the hash of its value and the hash with the
  # doubles rounded to 10 significant digits (check_unchanged.R needs both)
  ref <- list(
    meta = list(format = 2L, fastsurvival = fs_version, r = R.version.string,
                created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                test_md5 = tools::md5sum(test_files)),
    targets = targets,
    file_exprs = file_exprs,
    blocks = blocks,
    calls = stats::setNames(lapply(run1, function(b) b$calls), keys1)
  )
  names(ref$meta$test_md5) <- basename(test_files)
  saveRDS(ref, file.path(ref_dir, "reference_2.0.0.rds"))
  utils::write.csv(blocks, file.path(ref_dir, "reference_2.0.0_blocks.csv"),
                   row.names = FALSE)
  writeLines(c(paste("reference_2.0.0.rds",
                     unname(tools::md5sum(file.path(ref_dir,
                                                    "reference_2.0.0.rds")))),
               paste("created", ref$meta$created, "with FastSurvival",
                     fs_version, "and", R.version.string)),
             file.path(ref_dir, "reference_2.0.0_info.txt"))
  message("Saved the reference to ", ref_dir)
}
