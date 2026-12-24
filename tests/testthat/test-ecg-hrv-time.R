library(testthat)
library(PhysioECG)

test_that("ecgHRVtime computes correct metrics from known RR intervals", {
  # Known RR intervals: 800, 850, 900, 850, 800, 850, 900, 850, 800, 850 ms
  rr <- data.frame(
    channel = rep(1L, 10),
    rr_ms = c(800, 850, 900, 850, 800, 850, 900, 850, 800, 850),
    time_sec = cumsum(c(0, rep(0.85, 9)))
  )

  result <- ecgHRVtime(rr)

  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 1)
  expect_equal(result$mean_rr, mean(rr$rr_ms))
  expect_equal(result$sdnn, sd(rr$rr_ms), tolerance = 0.01)

  diffs <- diff(rr$rr_ms)
  expected_rmssd <- sqrt(mean(diffs^2))
  expect_equal(result$rmssd, expected_rmssd, tolerance = 0.01)

  expected_pnn50 <- 100 * sum(abs(diffs) > 50) / length(diffs)
  expect_equal(result$pnn50, expected_pnn50)

  expect_equal(result$mean_hr, 60000 / mean(rr$rr_ms), tolerance = 0.01)
})

test_that("pNN50 excludes exactly 50 ms after conversion from samples", {
  ticks <- c(272L, 290L, 272L, 291L, 274L, 292L, 310L, 291L, 309L, 291L)
  rr <- data.frame(channel = 1L, rr_ms = ticks / 360 * 1000, time_sec = cumsum(ticks) / 360)
  expect_equal(ecgHRVtime(rr, rhythm_check = FALSE)$pnn50, 100 * 2 / 9)
  rr$rr_ms <- rep(c(800, 850 + 1e-8), 5)
  expect_equal(ecgHRVtime(rr, rhythm_check = FALSE)$pnn50, 100)
})

test_that("ecgHRVtime handles multiple channels", {
  rr <- data.frame(
    channel = c(rep(1L, 5), rep(2L, 5)),
    rr_ms = c(800, 850, 900, 850, 800, 1000, 1050, 1000, 950, 1000),
    time_sec = c(cumsum(c(0, rep(0.85, 4))), cumsum(c(0, rep(1.0, 4))))
  )

  warnings <- character()
  result <- withCallingHandlers(ecgHRVtime(rr), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_length(warnings, 2L)
  expect_match(warnings[1], "Channel 1 has fewer than 10 RR intervals")
  expect_match(warnings[2], "Channel 2 has fewer than 10 RR intervals")
  expect_equal(nrow(result), 2)
  expect_equal(result$channel, c(1L, 2L))
})

test_that("ecgHRVtime validates input", {
  expect_error(ecgHRVtime("not_df"))
  expect_error(ecgHRVtime(data.frame(x = 1)))
})
