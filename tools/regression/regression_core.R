# Functions shared by the scripts of tools/regression/ (development of
# FastSurvival 2.1.0). Sourced by make_reference.R and check_unchanged.R.
#
# The regression check runs the test files of FastSurvival 2.0.0 in a
# recording mode. The expectations and skips of testthat are replaced by
# stubs that evaluate their arguments and do not check anything, and every
# call that a test_that() block makes to an exported function of FastSurvival
# is recorded with a hash of its value. make_reference.R records the hashes
# with FastSurvival 2.0.0 installed from CRAN, and check_unchanged.R records
# them again with the development version (devtools::load_all()) and compares
# them. A change in the result of any call that the tests of 2.0.0 make is
# then detected, also when the expectations of the tests would still pass.
# A second hash is computed with every double rounded to 10 significant
# digits, so that a difference in the last digits only (from other compiler
# options of the binary of CRAN and of devtools::load_all()) can be told
# apart from a change of the result.

# Value without environments, so that the hash does not depend on the
# environment in which a formula or a function was created.
reg_strip <- function(x) {
  if (is.environment(x)) {
    return("<environment>")
  }
  if (is.function(x)) {
    return(paste(deparse(x), collapse = "\n"))
  }
  at <- attributes(x)
  if (is.list(x)) {
    x <- lapply(x, reg_strip)
  }
  if (!is.null(at)) {
    at[[".Environment"]] <- NULL
    at <- lapply(at, reg_strip)
    attributes(x) <- at
  }
  x
}

# Value with every double (also in lists, data frames and attributes)
# rounded to 'digits' significant digits.
reg_round <- function(x, digits) {
  at <- attributes(x)
  if (is.list(x)) {
    x <- lapply(x, reg_round, digits = digits)
  } else if (is.double(x)) {
    x <- signif(x, digits)
  }
  if (!is.null(at)) {
    attributes(x) <- lapply(at, reg_round, digits = digits)
  }
  x
}

# MD5 hash of a value, optionally with the doubles rounded to 'digits'
# significant digits. The first 14 bytes of the binary serialization of
# format version 2 hold the format and the versions of R that wrote it; they
# are left out so that the hash does not depend on the version of R.
reg_hash <- function(x, digits = NULL) {
  v <- reg_strip(x)
  if (!is.null(digits)) {
    v <- reg_round(v, digits)
  }
  bytes <- serialize(v, connection = NULL, ascii = FALSE,
                     xdr = TRUE, version = 2L)
  bytes <- bytes[-seq_len(14L)]
  f <- tempfile(fileext = ".bin")
  on.exit(unlink(f), add = TRUE)
  writeBin(bytes, f)
  unname(tools::md5sum(f))
}

# Short description of a value for the diagnosis of a difference: the class,
# the dimensions or the length, and the sums of the numeric columns or
# elements.
reg_summary <- function(x) {
  num_sum <- function(v) {
    if (is.numeric(v) || is.logical(v)) {
      v <- as.numeric(v)
      sprintf("%.15g(NA=%d)", sum(v[is.finite(v)]), sum(!is.finite(v)))
    } else {
      sprintf("<%s>", class(v)[1L])
    }
  }
  cls <- paste(class(x), collapse = "/")
  if (is.data.frame(x)) {
    sums <- vapply(x, num_sum, character(1))
    return(sprintf("%s [%d x %d] %s", cls, nrow(x), ncol(x),
                   paste(names(x), sums, sep = "=", collapse = "; ")))
  }
  if (is.list(x)) {
    nm <- names(x)
    if (is.null(nm)) {
      nm <- rep("", length(x))
    }
    parts <- vapply(seq_along(x), function(i) {
      v <- x[[i]]
      if (is.data.frame(v)) {
        sprintf("%s=<data.frame %dx%d>", nm[i], nrow(v), ncol(v))
      } else if (is.atomic(v)) {
        sprintf("%s=%s", nm[i], num_sum(v))
      } else {
        sprintf("%s=<%s>", nm[i], class(v)[1L])
      }
    }, character(1))
    return(sprintf("%s (length %d) %s", cls, length(x),
                   paste(parts, collapse = "; ")))
  }
  if (is.atomic(x)) {
    return(sprintf("%s (length %d) %s", cls, length(x), num_sum(x)))
  }
  cls
}

# Value with one numeric element changed (for the self-checks of
# check_unchanged.R): the first finite element of the first numeric column or
# element increased by 1, or with small = TRUE, the first finite nonzero
# element of the first double column or element multiplied by 1 + 1e-14 (a
# change in the last digits).
reg_mutate <- function(x, small = FALSE) {
  bump <- function(v) {
    k <- if (small) which(is.finite(v) & v != 0)[1L] else which(is.finite(v))[1L]
    if (is.na(k)) {
      return(NULL)
    }
    v[k] <- if (small) v[k] * (1 + 1e-14) else v[k] + 1
    v
  }
  usable <- function(v) if (small) is.double(v) else is.numeric(v)
  if (is.list(x)) {
    for (j in seq_along(x)) {
      if (usable(x[[j]])) {
        b <- bump(x[[j]])
        if (!is.null(b)) {
          x[[j]] <- b
          return(x)
        }
      }
    }
  } else if (usable(x)) {
    b <- bump(x)
    if (!is.null(b)) {
      return(b)
    }
  }
  attr(x, "reg_mutated") <- TRUE
  x
}

# Recording versions of the functions named in 'targets', taken from the
# namespace of FastSurvival. Each call records the name of the function, the
# hash of its value, the hash with the doubles rounded to 10 significant
# digits and the summary of the value in the environment 'recorder'.
reg_wrappers <- function(targets, recorder) {
  ns <- asNamespace("FastSurvival")
  out <- list()
  for (nm in targets) {
    if (!exists(nm, envir = ns, inherits = FALSE)) {
      next
    }
    f <- get(nm, envir = ns, inherits = FALSE)
    if (!is.function(f)) {
      next
    }
    out[[nm]] <- local({
      name <- nm
      fun <- f
      function(...) {
        value <- fun(...)
        if (!identical(recorder$mutate, FALSE) && length(recorder$calls) == 0L) {
          value_rec <- reg_mutate(value, small = identical(recorder$mutate, "small"))
        } else {
          value_rec <- value
        }
        recorder$calls[[length(recorder$calls) + 1L]] <- list(
          fn = name, hash = reg_hash(value_rec),
          hash10 = reg_hash(value_rec, digits = 10L),
          summary = reg_summary(value_rec))
        value
      }
    })
  }
  out
}

# Condition signalled by the stubs of the skips of testthat.
reg_skip_now <- function(msg) {
  cond <- structure(class = c("reg_skip", "error", "condition"),
                    list(message = msg, call = NULL))
  stop(cond)
}

# Evaluate one test_that() block with recording, and store the result in
# 'recorder'.
reg_run_block <- function(desc, code, parent, recorder) {
  recorder$calls <- list()
  env <- new.env(parent = parent)
  set.seed(20261127L)
  status <- tryCatch({
    withCallingHandlers(
      eval(code, env),
      warning = function(w) invokeRestart("muffleWarning"),
      message = function(m) invokeRestart("muffleMessage")
    )
    "ok"
  }, reg_skip = function(e) {
    paste("skipped:", conditionMessage(e))
  }, error = function(e) {
    paste("error:", conditionMessage(e))
  })
  recorder$index <- recorder$index + 1L
  recorder$blocks[[length(recorder$blocks) + 1L]] <- list(
    file = recorder$file, index = recorder$index, desc = desc,
    status = status, calls = recorder$calls)
  invisible(TRUE)
}

# Stubs of testthat: the expectations evaluate all their arguments and check
# nothing, the skips skip a block only when their condition holds, and
# test_that() evaluates its block with recording.
reg_stubs <- function(recorder) {
  out <- list()
  testthat_exports <- if (requireNamespace("testthat", quietly = TRUE)) {
    getNamespaceExports("testthat")
  } else {
    character(0)
  }
  expect_stub <- function(...) {
    cl <- as.list(sys.call())[-1L]
    pf <- parent.frame()
    for (i in seq_along(cl)) {
      if (identical(cl[[i]], quote(expr = ))) {
        next
      }
      tryCatch(suppressWarnings(suppressMessages(eval(cl[[i]], pf))),
               error = function(e) NULL)
    }
    invisible(NULL)
  }
  for (nm in grep("^expect_", testthat_exports, value = TRUE)) {
    out[[nm]] <- expect_stub
  }
  for (nm in grep("^skip", testthat_exports, value = TRUE)) {
    out[[nm]] <- function(...) invisible(NULL)
  }
  out$skip <- function(message = "skip") reg_skip_now(message)
  out$skip_if <- function(condition, message = "skip_if") {
    if (isTRUE(condition)) reg_skip_now(message)
    invisible(NULL)
  }
  out$skip_if_not <- function(condition, message = "skip_if_not") {
    if (!isTRUE(condition)) reg_skip_now(message)
    invisible(NULL)
  }
  out$skip_if_not_installed <- function(pkg, minimum_version = NULL) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      reg_skip_now(paste(pkg, "is not installed"))
    }
    if (!is.null(minimum_version) &&
        utils::packageVersion(pkg) < minimum_version) {
      reg_skip_now(paste(pkg, "is older than", minimum_version))
    }
    invisible(NULL)
  }
  out$skip_if_offline <- function(...) reg_skip_now("network not used")
  out$skip_on_os <- function(os, arch = NULL) {
    sys <- tolower(Sys.info()[["sysname"]])
    sys <- if (sys == "darwin") "mac" else sys
    if (sys %in% os) reg_skip_now(paste("skipped on", sys))
    invisible(NULL)
  }
  out$local_edition <- function(...) invisible(NULL)
  out$test_that <- function(desc, code) {
    reg_run_block(desc, substitute(code), parent.frame(), recorder)
  }
  out
}

# Evaluate the test files given as a named list of expressions (one element
# per file) with recording, and return the list of blocks. With
# 'mutate_file' the value of the first call of the block number
# 'mutate_block' of the file 'mutate_file' is changed before it is hashed
# (self-check): by 1 in one element with mutate_mode = "large", or in its
# last digits with mutate_mode = "small".
reg_run_files <- function(file_exprs, targets, mutate_file = NULL,
                          mutate_block = NULL, quiet = FALSE,
                          mutate_mode = "large") {
  recorder <- new.env()
  recorder$blocks <- list()
  recorder$mutate <- FALSE
  base <- new.env(parent = asNamespace("FastSurvival"))
  wr <- reg_wrappers(targets, recorder)
  for (nm in names(wr)) {
    assign(nm, wr[[nm]], envir = base)
  }
  st <- reg_stubs(recorder)
  for (nm in names(st)) {
    assign(nm, st[[nm]], envir = base)
  }
  # The mutation is switched on only for the chosen block.
  if (!is.null(mutate_file)) {
    assign("test_that", function(desc, code) {
      chosen <- identical(recorder$file, mutate_file) &&
        identical(recorder$index + 1L, as.integer(mutate_block))
      recorder$mutate <- if (chosen) mutate_mode else FALSE
      on.exit(recorder$mutate <- FALSE, add = TRUE)
      reg_run_block(desc, substitute(code), parent.frame(), recorder)
    }, envir = base)
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (f in names(file_exprs)) {
    recorder$file <- f
    recorder$index <- 0L
    file_env <- new.env(parent = base)
    t0 <- proc.time()[["elapsed"]]
    invisible(utils::capture.output({
      for (e in file_exprs[[f]]) {
        tryCatch(
          withCallingHandlers(
            eval(e, file_env),
            warning = function(w) invokeRestart("muffleWarning"),
            message = function(m) invokeRestart("muffleMessage")
          ),
          error = function(err) NULL
        )
      }
    }))
    if (!quiet) {
      message(sprintf("  %-40s %6.1f s", f, proc.time()[["elapsed"]] - t0))
    }
  }
  recorder$blocks
}

# Key of a block: the file and the position of the block in the file.
reg_key <- function(b) sprintf("%s#%03d", b$file, b$index)

# Hashes of the calls of a block, in order, as one string.
reg_block_hash <- function(b) {
  paste(vapply(b$calls, function(cl) paste(cl$fn, cl$hash), character(1)),
        collapse = " | ")
}
