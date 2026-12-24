test_that("supported runs stay within a single gap and respect matching bounds", {
  ref <- seq.int(100L, 1300L, by = 300L)
  old <- ref[c(1, 5)]
  middle <- ref[2:4]
  run <- function(candidates, peaks = old, support = ref, separation = 72L) {
    .ecg_supported_peaks(peaks, candidates, support, 360, separation)
  }
  expect_identical(run(ref + 5L), middle + 5L)
  expect_identical(run(middle - 29L), middle - 29L)
  expect_length(run(middle + 30L), 0)
  expect_length(run(middle[1:2]), 0)
  expect_length(run(middle, support = sort(c(ref, 500L))), 0)
  expect_length(run(middle, peaks = c(100L, 550L, 1300L)), 0)
  expect_length(run(middle, peaks = c(329L, 1300L)), 0)
  expect_identical(run(middle, peaks = c(328L, 1072L)), middle)
  expect_length(run(middle, peaks = c(328L, 1071L)), 0)
  expect_length(run(middle + 10L, separation = 20L), 0)
  expect_identical(run(middle + 9L, separation = 20L), middle + 9L)
  far <- c(100L, 400L, 1301L)
  expect_length(run(far, integer(), far), 0)
  expect_identical(run(ref, integer()), ref)
  expect_length(run(ref, support = integer()), 0)
})

test_that("assisted beats retain the time and amplitude of the weaker lead", {
  for (sr in c(125, 250, 360, 500)) {
    t <- (seq_len(20 * sr) - 1) / sr
    i <- floor(t)
    ref <- exp(-0.5 * ((t - i - 0.5) / 0.015)^2)
    weak <- exp(-0.5 * ((t - i - 0.52) / 0.015)^2) * ifelse(i >= 5 & i < 15, 0.27, 1)
    x <- cbind(weak, ref, flat = 0)
    pe <- PhysioExperiment(assays = list(raw = x), samplingRate = sr)
    base <- ecgDetectRpeaks(pe)
    y <- ecgDetectRpeaks(pe, support_channel = "ref")
    expect_identical(y, ecgDetectRpeaks(pe, support_channel = 2L))
    expect_false("assisted" %in% names(base))
    original <- y[!y$assisted, names(base)]
    rownames(original) <- NULL
    expect_identical(original, base)
    added <- y[y$assisted, ]
    expect_identical(added$channel, rep(1L, 10))
    expect_true(all(abs(added$time_sec - (5:14 + 0.52)) <= 0.5 / sr + 1e-10))
    expect_identical(added$amplitude, weak[added$sample])
    expect_false(any(y$channel == 3))
    flags <- ecgDetectRpeaks(pe, review = TRUE, support_channel = 2L)
    expect_identical(flags[names(y)], y)
    expect_true(all(c("weak_follower", "rapid_low_frequency") %in% names(flags)))
    expect_false(any(ecgDetectRpeaks(pe, support_channel = 3L)$assisted))
    x[, 2] <- exp(-0.5 * ((t - i - 0.75) / 0.015)^2)
    shifted <- PhysioExperiment(assays = list(raw = x), samplingRate = sr)
    expect_false(any(ecgDetectRpeaks(shifted, support_channel = 2L)$assisted))
  }
})

test_that("support requires a unique synchronous lead and a compatible detector", {
  x <- matrix(0, 500, 2, dimnames = list(NULL, c("a", "b")))
  pe <- PhysioExperiment(assays = list(raw = x), samplingRate = 125,
                        colData = S4Vectors::DataFrame(label = c("b", "second")))
  empty <- ecgDetectRpeaks(pe, support_channel = "second", review = TRUE)
  expect_identical(empty$assisted, logical())
  expect_identical(empty, ecgDetectRpeaks(pe, support_channel = 2, review = TRUE))
  for (bad in list("b", "", NA, "absent", 0, 3, 1.5, Inf, TRUE, 1:2, integer())) {
    expect_error(ecgDetectRpeaks(pe, support_channel = bad), "unique lead name")
  }
  expect_error(ecgDetectRpeaks(pe, "hamilton", support_channel = 1), "pan_tompkins")
  low <- PhysioExperiment(assays = list(raw = x), samplingRate = 70)
  expect_error(ecgDetectRpeaks(low, support_channel = 1), "above 70")
  one <- PhysioExperiment(assays = list(raw = x[, 1, drop = FALSE]), samplingRate = 125)
  expect_error(ecgDetectRpeaks(one, support_channel = 1), "at least two")
  x[1, 2] <- NA_real_
  broken <- PhysioExperiment(assays = list(raw = x), samplingRate = 125)
  expect_error(ecgDetectRpeaks(broken, support_channel = 1), "finite")
})
