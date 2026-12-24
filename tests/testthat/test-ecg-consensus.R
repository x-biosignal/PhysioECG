test_that("consensus recovers recurring gaps and exposes all discarded samples", {
  for (sr in c(125, 250, 360, 500)) {
    t <- (seq_len(30 * sr) - 1) / sr
    i <- floor(t)
    ref <- exp(-0.5 * ((t - i - 0.5) / 0.015)^2)
    weak <- ref * ifelse(i >= 5 & i < 25 & i %% 2 == 0, 0.27, 1)
    noisy <- ref + exp(-0.5 * ((t - 14.95) / 0.015)^2)
    x <- cbind(weak, ref, noisy, quiet = 0)
    pe <- PhysioExperiment(assays = list(raw = x), samplingRate = sr)
    base <- ecgDetectRpeaks(pe)
    old <- ecgDetectRpeaks(pe, support_channel = 2L)
    expect_identical(old, ecgDetectRpeaks(pe, support_channel = 2L, support_mode = "add"))
    expect_null(attr(old, "excluded"))
    expect_false(any(old$assisted))
    y <- ecgDetectRpeaks(pe, support_channel = "ref", support_mode = "consensus")
    drop <- attr(y, "excluded")
    expect_identical(drop$channel, 3L)
    expect_true(abs(drop$time_sec - 14.95) <= 0.5 / sr + 1e-10)
    expect_identical(drop$amplitude, noisy[drop$sample])
    attr(y, "excluded") <- NULL
    expect_identical(tabulate(y$channel, nbins = 4), c(30L, 30L, 30L, 0L))
    expect_identical(y$channel[y$assisted], rep(1L, 10))
    expect_true(all(abs(y$time_sec[y$assisted] - seq(6.5, 24.5, 2)) <= 0.5 / sr + 1e-10))
    reconstructed <- rbind(y[!y$assisted, names(base)], drop)
    reconstructed <- reconstructed[order(reconstructed$channel, reconstructed$sample), ]
    rownames(reconstructed) <- NULL
    expect_identical(reconstructed, base)
    flags <- ecgDetectRpeaks(pe, support_channel = 2L, support_mode = "consensus", review = TRUE)
    expect_identical(attr(flags, "excluded"), drop)
    expect_identical(flags$sample, y$sample)
    expect_equal(nrow(ecgRRintervals(pe, flags)), 87)
  }
})

test_that("consensus requires support and leaves unrelated channels alone", {
  sr <- 250
  t <- (seq_len(20 * sr) - 1) / sr
  ref <- exp(-0.5 * ((t %% 1 - 0.5) / 0.015)^2)
  target <- exp(-0.5 * ((t %% 1 - 0.75) / 0.015)^2)
  for (x in list(cbind(ref, target), cbind(ref, silent = 0), matrix(0, 500, 2))) {
    pe <- PhysioExperiment(assays = list(raw = x), samplingRate = sr)
    expect_error(ecgDetectRpeaks(pe, support_mode = "consensus"), "support_channel")
    expect_error(ecgDetectRpeaks(pe, support_channel = 1, support_mode = "both"), "arg")
    old <- ecgDetectRpeaks(pe)
    y <- ecgDetectRpeaks(pe, support_channel = 1, support_mode = "consensus")
    expect_identical(attr(y, "excluded"), old[FALSE, ])
    expect_false(any(y$assisted))
    expect_identical(y$sample, old$sample)
  }
})

test_that("short disagreements do not override a regular target or an irregular reference", {
  ref <- seq.int(100L, 1500L, 100L)
  expect_identical(.ecg_unconfirmed(sort(c(ref, 751L)), ref, 100, 8), 751L)
  expect_length(.ecg_unconfirmed(sort(c(ref, 720L)), ref, 100, 8), 0)
  expect_length(.ecg_unconfirmed(sort(c(ref, 151L, 1451L)), ref, 100, 8), 0)
  expect_length(.ecg_unconfirmed(sort(c(ref + 5L, 751L)), ref, 100, 8), 0)
  expect_length(.ecg_unconfirmed(sort(c(ref, 751L)), ref[-9], 100, 8), 0)
  expect_true(.ecg_local_agreement(800L, ref, ref + 8L, 100, 8))
  expect_false(.ecg_local_agreement(800L, ref, ref + 9L, 100, 8))
  expect_false(.ecg_local_agreement(800L, ref, ref[-(6:9)], 100, 8))
  expect_false(.ecg_local_agreement(800L, ref, integer(), 100, 8))
  expect_length(.ecg_recurring_misses(ref[-(5:7)], ref, ref, 100, 20, 8), 0)
  expect_identical(.ecg_recurring_misses(ref[-(5:8)], ref, ref, 100, 20, 8), ref[5:8])
})

test_that("windowed beat matching agrees with a full nearest-unused search", {
  oracle <- function(a, b, width) {
    b <- sort(b)
    n <- 0L
    for (x in sort(a)) {
      if (!length(b)) break
      j <- which.min(abs(b - x))
      if (abs(b[j] - x) <= width) {
        n <- n + 1L
        b <- b[-j]
      }
    }
    n
  }
  expect_identical(.ecg_match_beats(c(5, 7), c(6, 4), 1), 2L)
  expect_identical(.ecg_match_beats(c(5, 5), c(5, 5), 0), 2L)
  set.seed(505)
  for (k in 1:60) {
    a <- sample.int(120, k, replace = TRUE)
    b <- sample.int(120, 60 - k, replace = TRUE)
    width <- k %% 13
    expect_identical(.ecg_match_beats(a, b, width), oracle(a, b, width))
  }
})
