# The same three beats have a secondary deflection 100 ms after the target
# fiducial. A reliable support lead precedes the target by about 10 ms.
rr_support_fixture <- function(sr, polarity = 1, marked = c(5L, 10L, 15L)) {
  ref <- as.integer(seq_len(20) * sr)
  target <- as.integer(ref + round(.01 * sr))
  raw <- target
  raw[marked] <- raw[marked] + as.integer(round(.10 * sr))
  x <- matrix(0, 21 * sr, 2, dimnames = list(NULL, c("target", "support")))
  x[ref, 2] <- 2
  x[target, 1] <- 1
  x[raw[marked], 1] <- .15
  x[raw + round(.10 * sr), 1] <- .05
  x[, 1] <- polarity * x[, 1]
  peaks <- data.frame(channel = rep(1:2, each = 20), sample = c(raw, ref))
  peaks$time_sec <- (peaks$sample - 1) / sr
  list(x = x, peaks = peaks, ref = ref, target = target, raw = raw)
}

test_that("timing uses target extrema without changing detections or their provenance", {
  for (sr in c(128, 250, 257, 360, 500)) {
    z <- rr_support_fixture(sr, if (sr < 300) -1 else 1)
    pe <- PhysioExperiment(assays = list(raw = z$x), samplingRate = sr)
    peaks <- z$peaks
    attr(peaks, "excluded") <- peaks[FALSE, ]
    original <- serialize(peaks, NULL)
    base <- ecgRRintervals(pe, peaks)
    expect_identical(names(base), c("channel", "rr_ms", "time_sec"))
    rr <- ecgRRintervals(pe, peaks, support_channel = "support")
    expect_identical(rr, ecgRRintervals(pe, peaks, support_channel = 2L))
    expect_identical(serialize(peaks, NULL), original)
    expect_identical(rr$raw_rr_ms, base$rr_ms)
    expect_identical(rr$channel, base$channel)
    expect_equal(rr$rr_ms, rep(1000, 38))
    expect_equal(rr$start_sample, c(z$target[-20L], z$ref[-20L]))
    expect_equal(rr$end_sample, c(z$target[-1L], z$ref[-1L]))
    expect_equal(rr$time_sec, (rr$start_sample - 1) / sr)
    expect_identical(which(rr$adjusted), c(4L, 5L, 9L, 10L, 14L, 15L))
    expect_equal(ecgRRintervals(pe, peaks[40:1, ], 2)$rr_ms, rep(1000, 38))
  }
})

test_that("sparse disagreements, flat windows and constant lag do not create timing evidence", {
  sr <- 360
  for (marked in list(1:20, c(5L, 10L), c(1L, 5L, 20L))) {
    z <- rr_support_fixture(sr, marked = marked)
    pe <- PhysioExperiment(assays = list(raw = z$x), samplingRate = sr)
    rr <- ecgRRintervals(pe, z$peaks, 2L)
    if (identical(marked, c(1L, 5L, 20L))) {
      expect_identical(which(rr$adjusted), c(4L, 5L))
    } else {
      expect_false(any(rr$adjusted))
      expect_identical(rr$rr_ms, rr$raw_rr_ms)
    }
  }
  z <- rr_support_fixture(sr)
  flat <- z$x
  flat[, 1] <- 0
  blank <- z$x
  blank[, 2] <- 0
  pe <- PhysioExperiment(assays = list(raw = z$x, flat = flat, blank = blank), samplingRate = sr)
  expect_false(any(ecgRRintervals(pe, z$peaks, 2L, "flat")$adjusted))
  expect_false(any(ecgRRintervals(pe, z$peaks, 2L, "blank")$adjusted))
  expect_false(any(ecgRRintervals(pe, z$peaks[1:20, ], 2L)$adjusted))
  expect_false(any(ecgRRintervals(pe, z$peaks, 2L, refractory_ms = 1100)$adjusted))
  expect_true(any(ecgRRintervals(pe, z$peaks, 2L, "raw")$adjusted))
})

test_that("RR timing validates channel, clock and peak positions only when requested", {
  z <- rr_support_fixture(250)
  pe <- PhysioExperiment(assays = list(raw = z$x), samplingRate = 250)
  for (bad in list("none", 3L, 1.1, NA_real_)) {
    expect_error(ecgRRintervals(pe, z$peaks, bad), "unique lead name")
  }
  for (bad in list(-1, Inf, NA_real_, TRUE, c(2, 4))) {
    expect_error(ecgRRintervals(pe, z$peaks, 2L, refractory_ms = bad), "refractory")
  }
  expect_error(ecgRRintervals(pe, z$peaks[c(1, 1), ], 2L), "unique in-range")
  for (field in c("channel", "sample", "time_sec")) {
    p <- z$peaks
    p[1, field] <- NA
    expect_error(ecgRRintervals(pe, p, 2L), "unique in-range")
  }
  p <- z$peaks
  p$time_sec[1] <- p$time_sec[1] + 1/250
  expect_error(ecgRRintervals(pe, p, 2L), "unique in-range")
  expect_identical(ecgRRintervals(pe, p)$time_sec[1], p$time_sec[1])
  empty <- ecgRRintervals(pe, z$peaks[0, ], 2L)
  expect_identical(names(empty), c("channel", "rr_ms", "time_sec", "start_sample",
                                   "end_sample", "raw_rr_ms", "adjusted"))
  expect_identical(empty$adjusted, logical())
  expect_identical(empty, ecgRRintervals(pe, z$peaks[c(1, 21), ], 2L))
  one <- PhysioExperiment(assays = list(raw = z$x[, 1, drop = FALSE]), samplingRate = 250)
  expect_error(ecgRRintervals(one, z$peaks, 1L), "at least two leads")
  low <- PhysioExperiment(assays = list(raw = z$x), samplingRate = 70)
  expect_error(ecgRRintervals(low, z$peaks, 2L), "above 70")
  expect_equal(.ecg_rr_nearest(c(1, 4, 5, 10), c(2, 6)), c(1, 1, 2, 2))
})
