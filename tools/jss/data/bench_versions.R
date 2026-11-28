# Speed of FastSurvival 1.2.0 and 2.0.0 on the same computer and the same
# version of R, for the plan of FastSurvival 2.1.0 (release_2.1.0_plan.md,
# Section 7.12). The time per simulated trial of 2.0.0 in
# tools/jss/output/bench_gsd.csv (0.20 ms, R 4.6.1) was about 10 per cent
# above that of 1.2.0 in tools/paper/output/bench_gsd.csv (0.18 ms, R 4.6.0,
# another day); this script measures both versions in one session.
#
# The design and the calls are those of the FastSurvival part of
# tools/jss/data/bench_gsd.R. The source package of each version is
# downloaded from CRAN (the current release from src/contrib, earlier ones
# from src/contrib/Archive), installed into its own library in a temporary
# folder by R CMD INSTALL in a separate R process (compiled from source; on
# Windows this needs Rtools), and timed in its own R process (Rscript). The
# session neither installs nor loads these versions, and install.packages()
# is not used (RStudio can ask before it replaces a package that is loaded,
# such as FastSurvival after devtools::load_all()). The output of R CMD
# INSTALL is kept in a log file in the temporary folder; its end, and the
# output of the timing process, are shown when a step fails. The time of
# simdata_fast() and of analysis_fast() is recorded separately.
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
# Source packages: the CRAN mirror of the session (if one is set), then two
# others; in each, the current release is in src/contrib and earlier ones in
# src/contrib/Archive. All places are tried in turn.
repo <- getOption("repos")
repo <- if ("CRAN" %in% names(repo)) unname(repo[["CRAN"]]) else character()
if (identical(repo, "@CRAN@")) repo <- character()
mirrors <- unique(sub("/+$", "", c(repo, "https://cloud.r-project.org",
                                   "https://cran.r-project.org")))
sources <- lapply(versions, function(v) {
  f <- paste0("FastSurvival_", v, ".tar.gz")
  as.vector(rbind(file.path(mirrors, "src", "contrib", f),
                  file.path(mirrors, "src", "contrib", "Archive", "FastSurvival", f)))
})
names(sources) <- versions
download_version <- function(urls, dest) {
  err <- character()
  for (u in urls) {
    ok <- tryCatch(
      suppressWarnings(utils::download.file(u, dest, mode = "wb", quiet = TRUE)) == 0L,
      error = function(e) {
        err[[length(err) + 1L]] <<- paste0(u, ": ", conditionMessage(e))
        FALSE
      })
    # A gzip file starts with the bytes 1f 8b (not an error page)
    if (isTRUE(ok) && file.exists(dest) && file.size(dest) > 0 &&
        identical(readBin(dest, "raw", 2L), as.raw(c(0x1f, 0x8b)))) {
      return(u)
    }
    if (isTRUE(ok)) {
      err[[length(err) + 1L]] <- paste0(u, ": the downloaded file is not a gzip file")
    }
  }
  stop("Cannot download FastSurvival:\n", paste(err, collapse = "\n"),
       call. = FALSE)
}
rbin <- function(name) {
  file.path(R.home("bin"),
            if (.Platform$OS.type == "windows") paste0(name, ".exe") else name)
}
install_version <- function(tarball, lib, version, log_file) {
  out <- suppressWarnings(system2(rbin("R"),
                                  c("CMD", "INSTALL", paste0("--library=", shQuote(lib)),
                                    shQuote(tarball)),
                                  stdout = TRUE, stderr = TRUE))
  writeLines(out, log_file)
  desc <- file.path(lib, "FastSurvival", "DESCRIPTION")
  if (!is.null(attr(out, "status")) || !file.exists(desc) ||
      !identical(unname(read.dcf(desc, fields = "Version")[1L, 1L]), version)) {
    message(paste(utils::tail(out, 30L), collapse = "\n"))
    stop("R CMD INSTALL of FastSurvival ", version, " failed; the whole log is ",
         log_file, call. = FALSE)
  }
}
lib_root <- file.path(tempdir(), "fs_versions")
dir.create(lib_root, showWarnings = FALSE, recursive = TRUE)
rscript <- rbin("Rscript")
worker <- file.path(data_dir, "bench_versions_worker.R")

rows <- list()
for (v in versions) {
  lib <- file.path(lib_root, v)
  dir.create(lib, showWarnings = FALSE, recursive = TRUE)
  tarball <- file.path(lib_root, paste0("FastSurvival_", v, ".tar.gz"))
  used_url <- download_version(sources[[v]], tarball)
  message("Installing FastSurvival ", v, " from ", used_url,
          " (compiled from source, about 1 to 2 minutes)")
  install_version(tarball, lib, v, file.path(lib_root, paste0("install_", v, ".log")))
  out_file <- file.path(lib_root, paste0("bench_", v, ".csv"))
  if (file.exists(out_file)) unlink(out_file)
  message("Timing FastSurvival ", v)
  out <- suppressWarnings(system2(rscript, c(shQuote(worker), shQuote(lib),
                                             shQuote(out_file),
                                             if (smoke) "smoke" else "full"),
                                  stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(out, "status")) || !file.exists(out_file)) {
    message(paste(utils::tail(out, 30L), collapse = "\n"))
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
