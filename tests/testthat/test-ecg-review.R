test_that("review marks waveform patterns without changing peaks or RR intervals", {
  sr <- 360
  t <- seq_len(sr * 12) / sr
  sig <- cos(2 * pi * 4 * t)
  qrs <- exp(-0.5 * (((t + .5) %% 1 - .5) / .013)^2)
  x <- PhysioExperiment(assays = list(raw = cbind(sig, qrs, 0)), samplingRate = sr)
  base <- ecgDetectRpeaks(x)
  marked <- ecgDetectRpeaks(x, review = TRUE)
  expect_identical(base, marked[names(base)])
  expect_identical(ecgRRintervals(x, base), ecgRRintervals(x, marked))
  expect_identical(names(marked)[5:6], c("weak_follower", "rapid_low_frequency"))
  expect_true(all(vapply(marked[5:6], is.logical, logical(1))))
  expect_true(any(marked$rapid_low_frequency[marked$channel == 1]))
  expect_false(any(marked$rapid_low_frequency[marked$channel == 2]))
  expect_false(anyNA(marked))
  empty <- ecgDetectRpeaks(x[, 3, drop = FALSE], review = TRUE)
  expect_identical(names(empty), names(marked))
  expect_equal(nrow(empty), 0L)
  expect_error(ecgDetectRpeaks(x, review = NA), "review")
  expect_error(ecgDetectRpeaks(x, review = 1), "review")
  expect_error(ecgDetectRpeaks(x, "hamilton", review = TRUE), "pan_tompkins")
})

test_that("an isolated broad weak peak is marked, a small same-shape peak is not", {
  for (sr in c(125, 250, 360, 500, 1000)) {
    pos <- round(c(.5, .8, 1.5) * sr)
    t <- seq_len(2 * sr)
    pulse <- function(i, width) exp(-0.5 * ((t - pos[i]) / (width * sr))^2)
    neighbors <- pulse(1, .013) + pulse(3, .013)
    broad <- neighbors + 0.3 * pulse(2, .05)
    narrow <- neighbors + 0.1 * pulse(2, .013)
    expect_identical(.ecg_weak_followers(broad, pos, sr), 2L)
    expect_identical(.ecg_weak_followers(12 - 3 * broad, pos, sr), 2L)
    expect_length(.ecg_weak_followers(narrow, pos, sr), 0L)
    expect_length(.ecg_weak_followers(broad, pos[1:2], sr), 0L)
    expect_length(.ecg_weak_followers(numeric(length(t)), pos, sr), 0L)
  }
})

test_that("a rapid run requires spectral concentration and full windows", {
  sr <- 500
  t <- seq(0, 12, by = 1 / sr)
  signal <- cos(2 * pi * 4 * t)
  p <- 1 + sr * seq(2, 10, .25)
  expect_identical(which(.ecg_rapid_low_frequency(signal, p[1:10], sr)), 3:8)
  expect_false(any(.ecg_rapid_low_frequency(signal, p[1:9], sr)))
  expect_false(any(.ecg_rapid_low_frequency(cos(2 * pi * 12 * t), p, sr)))
  expect_false(any(.ecg_rapid_low_frequency(signal, 1 + round(sr * seq(2, 10, .4)), sr)))
})
