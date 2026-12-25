# Runs the R code of the cheat sheet of FastSurvival and draws its figures.
#
# The cheat sheet is pkgdown/assets/cheatsheet/FastSurvival_cheatsheet.html;
# pkgdown copies it to the site. Every code block of the sheet
# (<pre><code class="language-r">) is run in order, in one environment, with
# the installed FastSurvival, except the blocks marked data-run="false". The
# installed version must be the version named in the header of the sheet. The
# printed output of each block is written to
# tools/cheatsheet/build_cheatsheet_figures_log.txt. The plot of a block
# marked data-figure="name" is saved as
# pkgdown/assets/cheatsheet/figures/name.png (6 x 3.6 inches, or the size
# given by data-width and data-height). These are failures: an error, a
# warning, a block marked data-figure that draws no plot or more than one, and
# a plot in a block without data-figure. The warning of library() that a
# package was built under a later version of R depends on the computer, not on
# the sheet: it is written to the log as a note. Finally, blocks with a planted
# error, warning and missing plot are run, which must be reported as failures
# (the check is not vacuous).
#
# Usage: install the version of FastSurvival described by the sheet, open
# FastSurvival.Rproj, so that the working directory is the package root, and
# run the script in another R process:
#   callr::rscript("tools/cheatsheet/build_cheatsheet_figures.R")
# The script loads FastSurvival; run in the R session of RStudio, it would
# keep the DLL of the package in use, and a later installation of the package
# in that session would fail on Windows. The survival package is needed for
# the data set ovarian.

local({
  if (!file.exists("DESCRIPTION") ||
      read.dcf("DESCRIPTION", fields = "Package")[1, 1] != "FastSurvival") {
    stop("Run this script from the root of the FastSurvival package.",
         call. = FALSE)
  }
  sheet_dir <- file.path("pkgdown", "assets", "cheatsheet")
  page <- file.path(sheet_dir, "FastSurvival_cheatsheet.html")
  fig_dir <- file.path(sheet_dir, "figures")
  log_file <- file.path("tools", "cheatsheet",
                        "build_cheatsheet_figures_log.txt")
  dir.create(fig_dir, showWarnings = FALSE)

  html <- paste(readLines(page, encoding = "UTF-8", warn = FALSE),
                collapse = "\n")
  version <- regmatches(
    html,
    regexec("<span class=\"version\">FastSurvival ([0-9.]+)</span>", html)
  )[[1L]][2L]
  installed <- as.character(utils::packageVersion("FastSurvival"))
  if (!identical(version, installed)) {
    stop("The sheet describes FastSurvival ", version,
         ", but the installed version is ", installed, ".", call. = FALSE)
  }

  pattern <- "(?s)<pre><code class=\"language-r\"([^>]*)>(.*?)</code></pre>"
  m <- gregexpr(pattern, html, perl = TRUE)[[1]]
  if (m[1L] == -1L) {
    stop("No code block found in ", page, call. = FALSE)
  }
  starts <- attr(m, "capture.start")
  lens <- attr(m, "capture.length")
  attrs <- substring(html, starts[, 1L], starts[, 1L] + lens[, 1L] - 1L)
  codes <- substring(html, starts[, 2L], starts[, 2L] + lens[, 2L] - 1L)

  attr_value <- function(a, name) {
    hit <- regmatches(a, regexec(paste0(name, "=\"([^\"]*)\""), a))[[1L]]
    if (length(hit) == 2L) hit[2L] else NA_character_
  }
  unescape <- function(x) {
    x <- gsub("&lt;", "<", x, fixed = TRUE)
    x <- gsub("&gt;", ">", x, fixed = TRUE)
    x <- gsub("&quot;", "\"", x, fixed = TRUE)
    x <- gsub("&#39;", "'", x, fixed = TRUE)
    gsub("&amp;", "&", x, fixed = TRUE)
  }

  # Run the expressions of one block with a PNG device open, which writes one
  # file per plot and none without a plot; printed values and warnings are
  # captured. The warnings about the version of R that built a package are
  # returned apart, as notes
  built_under <- "^package .* was built under R version [0-9.]+$"
  run_block <- function(code, env, width = 6, height = 3.6) {
    out <- character(0)
    warn <- character(0)
    err <- NA_character_
    plot_dir <- tempfile("plots")
    dir.create(plot_dir)
    exprs <- tryCatch(parse(text = code, keep.source = FALSE),
                      error = function(e) e)
    if (inherits(exprs, "error")) {
      return(list(output = out, warnings = warn,
                  error = conditionMessage(exprs), plots = character(0)))
    }
    grDevices::png(file.path(plot_dir, "plot%02d.png"), width = width,
                   height = height, units = "in", res = 150, bg = "white",
                   type = "cairo")
    graphics::par(mar = c(4.6, 4.4, 2.2, 1))
    for (e in exprs) {
      ok <- tryCatch(
        withCallingHandlers({
          v <- withVisible(eval(e, env))
          if (v$visible) {
            out <- c(out, utils::capture.output(print(v$value)))
          }
          TRUE
        }, warning = function(w) {
          warn <<- c(warn, conditionMessage(w))
          invokeRestart("muffleWarning")
        }),
        error = function(e) {
          err <<- conditionMessage(e)
          FALSE
        }
      )
      if (!ok) break
    }
    grDevices::dev.off()
    is_note <- grepl(built_under, warn)
    list(output = out, warnings = warn[!is_note], notes = warn[is_note],
         error = err,
         plots = list.files(plot_dir, full.names = TRUE))
  }

  # The problems of a block that is marked (is_figure) or not
  problems_of <- function(res, is_figure) {
    n_plots <- length(res$plots)
    c(if (!is.na(res$error)) paste("error:", res$error),
      if (length(res$warnings)) paste("warning:", res$warnings),
      if (is_figure && n_plots != 1L) {
        sprintf("the block draws %d plots instead of one", n_plots)
      },
      if (!is_figure && n_plots > 0L) {
        "the block draws a plot but has no data-figure"
      })
  }

  env <- new.env(parent = globalenv())
  n <- length(codes)
  repository <- utils::packageDescription("FastSurvival")$Repository
  log <- c("FastSurvival cheat sheet: run of the code blocks",
           paste("Run at", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
           R.version.string,
           sprintf("FastSurvival %s (repository: %s); survival %s", installed,
                   if (is.null(repository)) "none" else repository,
                   utils::packageVersion("survival")),
           sprintf("Page: %s (MD5 %s)", page, unname(tools::md5sum(page))),
           sprintf("Code blocks: %d", n), "")
  failed <- 0L
  skipped <- 0L
  figures <- character(0)
  for (i in seq_len(n)) {
    code <- unescape(codes[i])
    first <- strsplit(code, "\n", fixed = TRUE)[[1L]][1L]
    if (identical(attr_value(attrs[i], "data-run"), "false")) {
      skipped <- skipped + 1L
      log <- c(log, sprintf("Block %d: SKIPPED (data-run=\"false\")", i),
               paste("  ", first), "")
      next
    }
    message(sprintf("Block %d of %d", i, n))
    fig <- attr_value(attrs[i], "data-figure")
    w <- suppressWarnings(as.numeric(attr_value(attrs[i], "data-width")))
    h <- suppressWarnings(as.numeric(attr_value(attrs[i], "data-height")))
    t0 <- proc.time()[["elapsed"]]
    res <- run_block(code, env, width = if (is.na(w)) 6 else w,
                     height = if (is.na(h)) 3.6 else h)
    secs <- proc.time()[["elapsed"]] - t0
    problems <- problems_of(res, !is.na(fig))
    if (!is.na(fig) && !length(problems)) {
      file <- file.path(fig_dir, paste0(fig, ".png"))
      file.copy(res$plots, file, overwrite = TRUE)
      figures <- c(figures, sprintf("  %s (MD5 %s)", file,
                                    unname(tools::md5sum(file))))
    }
    if (length(problems)) failed <- failed + 1L
    log <- c(log,
             sprintf("Block %d: %s, %.2f s%s", i,
                     if (length(problems)) "FAIL" else "OK", secs,
                     if (is.na(fig)) "" else paste0(", figure ", fig)),
             paste("  ", first),
             if (length(problems)) paste("  ", problems),
             if (length(res$notes)) paste("   note:", res$notes),
             if (length(res$output)) c("  output:", paste("    ", res$output)),
             "")
  }

  # The check is not vacuous: planted failures are reported
  planted <- list(
    error = problems_of(run_block("stop(\"planted\")", new.env()), FALSE),
    warning = problems_of(run_block("warning(\"planted\")", new.env()), FALSE),
    `missing plot` = problems_of(run_block("1 + 1", new.env()), TRUE),
    `unmarked plot` = problems_of(run_block("plot(1:3)", new.env()), FALSE)
  )
  clean <- problems_of(run_block("plot(1:3)", new.env()), TRUE)
  # Of these two warnings only the second is a problem
  built <- problems_of(run_block(paste(
    "warning(\"package 'a' was built under R version 9.9.9\")",
    "warning(\"planted\")", sep = "\n"), new.env()), FALSE)
  self_ok <- all(lengths(planted) == 1L) && !length(clean) &&
    identical(built, "warning: planted")

  pass <- failed == 0L && self_ok
  log <- c(log, "Figures:", if (length(figures)) figures else "  none", "",
           sprintf(paste("Summary: %d blocks, %d run, %d skipped, %d failed;",
                         "%d figures saved"),
                   n, n - skipped, skipped, failed, length(figures)),
           sprintf("Self-check: planted %s are reported: %s",
                   paste(names(planted), collapse = ", "),
                   if (self_ok) "PASS" else "FAIL"),
           paste("Result:", if (pass) "PASS" else "FAIL"))
  con <- file(log_file, open = "wb", encoding = "UTF-8")
  writeLines(log, con)
  close(con)
  message("Result: ", if (pass) "PASS" else "FAIL", "; see ", log_file)
})
