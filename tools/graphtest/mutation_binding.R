# Self-check of the tests of the binding futility bounds and of the futility
# bounds by beta spending of size_fast() (2026-12-08): each change below,
# made in a copy of the package, must make the named test files fail.
#
# Run with Rscript from the root of a copy of the package (its files in R/ are
# changed one at a time and restored from the original), with devtools and
# testthat installed:
#   Rscript tools/graphtest/mutation_binding.R <root of the original package>
args <- commandArgs(TRUE)
if (length(args) != 1L) stop("Give the root of the original package.", call. = FALSE)
src <- normalizePath(args[1L], winslash = "/", mustWork = TRUE)
pkg <- normalizePath(".", winslash = "/")
if (identical(src, pkg)) stop("Run this script in a copy of the package.", call. = FALSE)
rfiles <- list.files(file.path(src, "R"))
same_r <- function() {
  all(tools::md5sum(file.path(pkg, "R", rfiles)) ==
        tools::md5sum(file.path(src, "R", rfiles)))
}
if (!same_r()) stop("The files in R/ of the copy differ from the original.", call. = FALSE)

muts <- list(
  M1 = list(what = "graphtest_fast() ignores binding = TRUE",
            file = "R/graphtest_fast.R",
            from = "level > 0 && fut_binding && i == fut_hyp + 1L",
            to = "level > 0 && FALSE && fut_binding",
            tests = "test-graphtest_fast.R"),
  M2 = list(what = "no bounds -Inf when the probability of continuing is too small",
            file = "R/dot-gs_bounds_binding.R",
            from = "if (p_cont <= a_inc[k] * (1 + 1e-8)) -Inf else stop(e)",
            to = "stop(e)",
            tests = c("test-gs_bounds_binding.R", "test-graphtest_fast.R")),
  M3a = list(what = "size_fast(): half the beta with binding bounds",
             file = "R/dot-size_power.R",
             from = paste0("\n", strrep(" ", 31L), "beta = fut_beta$beta, mean = zm)"),
             to = paste0("\n", strrep(" ", 31L), "beta = fut_beta$beta / 2, mean = zm)"),
             tests = "test-size_fast.R"),
  M3b = list(what = "size_fast(): half the beta with non-binding bounds",
             file = "R/dot-size_power.R",
             from = paste0("\n", strrep(" ", 25L), "beta = fut_beta$beta, mean = zm)"),
             to = paste0("\n", strrep(" ", 25L), "beta = fut_beta$beta / 2, mean = zm)"),
             tests = "test-size_fast.R"),
  M4 = list(what = "size_fast(): mean statistic not turned to the benefit-positive scale",
            file = "R/dot-size_power.R",
            from = "      zz <- -zz\n",
            to = "\n",
            tests = "test-size_fast.R"),
  M5 = list(what = "no stop when a futility bound reaches the efficacy bound",
            file = "R/dot-gs_bounds_binding.R",
            from = "      if (lower[k] >= upper[k]) {",
            to = "      if (FALSE) {",
            tests = "test-gs_bounds_binding.R")
)
for (nm in names(muts)) {
  m <- muts[[nm]]
  txt <- paste(readLines(m$file), collapse = "\n")
  hits <- gregexpr(m$from, txt, fixed = TRUE)[[1L]]
  if (length(hits) != 1L || hits[1L] < 0L) {
    stop(sprintf("%s: the text to change must occur once in %s.", nm, m$file), call. = FALSE)
  }
  writeLines(sub(m$from, m$to, txt, fixed = TRUE), m$file)
  suppressMessages(devtools::load_all(quiet = TRUE))
  for (tf in m$tests) {
    r <- as.data.frame(testthat::test_file(file.path("tests", "testthat", tf),
                                           reporter = "silent"))
    cat(sprintf("%s (%s), %s: %d failed, %d errors -> %s\n", nm, m$what, tf, sum(r$failed),
                sum(r$error), if (sum(r$failed) + sum(r$error) > 0) "detected" else "MISSED"))
  }
  file.copy(file.path(src, m$file), m$file, overwrite = TRUE)
}
cat("files in R/ restored:", same_r(), "\n")
