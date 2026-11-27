# Speed of FastSurvival 1.2.0 and 2.0.0 on the same computer and the same
# version of R, for the plan of FastSurvival 2.1.0 (release_2.1.0_plan.md,
# Section 7.12). The time per simulated trial of 2.0.0 in
# tools/jss/output/bench_gsd.csv (0.20 ms, R 4.6.1) was about 10 per cent
# above that of 1.2.0 in tools/paper/output/bench_gsd.csv (0.18 ms, R 4.6.0,
# another day); this script measures both versions in one session.
#
# The design and the calls are those of the FastSurvival part of
# tools/jss/data/bench_gsd.R. Each version is installed into its own library
# in a temporary folder and timed in its own R process (Rscript), so that the
# two versions are never loaded together and the library of the session is
# not changed. 1.2.0 is installed from the CRAN archive and is compiled from
# source (on Windows this needs Rtools). The time of simdata_fast() and of
# analysis_fast() is recorded separately.
#
# Run from the package root (FastSurvival.Rproj):
#   source("tools/jss/data/bench_versions.R")
# With options(paper.smoke = TRUE) it runs with few trials and writes to a
# temporary folder. It writes tools/jss/output/bench_versions.csv and
# bench_versions_info.txt.

smoke <- isTRUE(getOption("paper.smoke"))
data_dir <- file.path("tools", "jss", "data")
if (!dir.exists(data_dir)) {
  stop("Run the script from the package root of FastSurvival.", call. = FALSE)
}
out_dir <- if (smoke) file.path(tempdir(), "paper_smoke") else
  file.path("tools", "jss", "output")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

versions <- c("1.2.0", "2.0.0")
# Source packages: the current release is in src/contrib and earlier ones in
# src/contrib/Archive; both places are tried.
cran <- "https://cran.r-project.org/src/contrib"
sources <- lapply(versions, function(v) {
  f <- paste0("FastSurvival_", v, ".tar.gz")
  c(file.path(cran, f), file.path(cran, "Archive", "FastSurvival", f))
})
names(sources) <- versions
install_version <- function(urls, lib, version) {
  for (u in urls) {
    tryCatch(suppressWarnings(
      utils::install.packages(u, lib = lib, repos = NULL, type = "source",
                              quiet = TRUE)),
      error = function(e) NULL)
    desc <- file.path(lib, "FastSurvival", "DESCRIPTION")
    if (file.exists(desc) &&
        identical(unname(read.dcf(desc, fields = "Version")[1L, 1L]), version)) {
      return(u)
    }
  }
  stop("Cannot install FastSurvival from ", paste(urls, collapse = " or "),
       call. = FALSE)
}
lib_root <- file.path(tempdir(), "fs_versions")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows")
  "Rscript.exe" else "Rscript")
worker <- file.path(data_dir, "bench_versions_worker.R")

rows <- list()
for (v in versions) {
  lib <- file.path(lib_root, v)
  dir.create(lib, showWarnings = FALSE, recursive = TRUE)
  message("Installing FastSurvival ", v, " into ", lib)
  used_url <- install_version(sources[[v]], lib, v)
  message("  from ", used_url)
  out_file <- file.path(lib_root, paste0("bench_", v, ".csv"))
  message("Timing FastSurvival ", v)
  status <- system2(rscript, c(shQuote(worker), shQuote(lib),
                               shQuote(out_file), if (smoke) "smoke" else "full"))
  if (!identical(status, 0L) || !file.exists(out_file)) {
    stop("The timing of FastSurvival ", v, " failed.", call. = FALSE)
  }
  rows[[v]] <- utils::read.csv(out_file, stringsAsFactors = FALSE)
}
res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "bench_versions.csv"),
                 row.names = FALSE)
writeLines(c(paste("run_at", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             paste("r_version", R.version.string),
             paste("os", utils::osVersion),
             paste("smoke", smoke)),
           file.path(out_dir, "bench_versions_info.txt"))
print(res[, c("version", "step", "nsim", "sec_per_trial_median",
              "sec_per_trial_min", "sec_per_trial_max")])
message("Results written to ", out_dir)
