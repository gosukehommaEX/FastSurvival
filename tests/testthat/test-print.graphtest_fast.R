test_that("print.graphtest_fast prints the probabilities and the settings", {
  z <- data.frame(sim = 1:4, look = 1, cutoff = 1,
                  logrank.z = c(-2.5, -1.0, -2.3, 0.5))
  g <- graph_fast(c(H1 = 0.5, H2 = 0.5), matrix(c(0, 1, 1, 0), 2))
  r <- graphtest_fast(list(H1 = z, H2 = z), g, info_frac = 1)
  out <- utils::capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_identical(v$value, r)
  expect_identical(out[1L], paste("Graphical procedure applied to 4 simulated trials",
                                  "(alpha 0.025, current looks only)"))
  expect_match(out[2L], "quantity +probability +se")
  expect_true(any(grepl("^ *any ", out)))
  expect_match(out[length(out)], "^Bounds computed at [0-9]+ levels$")
  rb <- graphtest_fast(list(H1 = z[1, ], H2 = z[1, ]), g, info_frac = 1, look_back = TRUE)
  expect_match(utils::capture.output(print(rb))[1L],
               "to 1 simulated trial \\(alpha 0.025, with look back\\)")
})
