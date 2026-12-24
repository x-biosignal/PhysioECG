test_that("an isolated timing miss needs matching neighbours and a stable lag", {
  sr <- 250L
  ref <- seq_len(25L) * sr
  # Three ordinary outliers qualify the lead without the boundary beat.
  run <- function(lag = 40L, neighbour = 0L, jitter = 0L, flat = FALSE) {
    raw <- ref + rep_len(c(-jitter, 0L, jitter), length(ref))
    raw[c(4, 9, 21)] <- ref[c(4, 9, 21)] + 25L
    raw[14] <- ref[14] + lag
    raw[15] <- ref[15] + neighbour
    data <- matrix(0, 26L * sr, 2L, dimnames = list(NULL, c("target", "ref")))
    data[ref, 2L] <- 2
    data[ref, 1L] <- 1
    data[raw[raw != ref], 1L] <- .1
    data[raw + 25L, 1L] <- .05
    if (flat) data[ref[14], 1L] <- 0
    pe <- PhysioExperiment(assays = list(raw = data), samplingRate = sr)
    peaks <- data.frame(channel = rep(1:2, each = length(ref)), sample = c(raw, ref))
    peaks$time_sec <- (peaks$sample - 1) / sr
    rr <- ecgRRintervals(pe, peaks, support_channel = 2L)
    expect_identical(rr, ecgRRintervals(pe, peaks, support_channel = "ref"))
    expect_equal(rr$raw_rr_ms[13:14], diff(raw[13:15]) * 1000 / sr)
    rr$end_sample[13L] - ref[14L]
  }
  expect_equal(run(), 0)
  expect_equal(run(-40L), 0)
  expect_equal(run(44L), 44)
  expect_equal(run(neighbour = 40L), 40)
  expect_equal(run(jitter = 3L), 40)
  expect_equal(run(flat = TRUE), 40)
})

test_that("a near miss must improve both sides and preserve the minimum spacing", {
  anchor <- (1:5) * 250
  at <- anchor + c(0, 0, -40, 0, 0)
  sig <- numeric(1500)
  sig[anchor] <- 1
  run <- function(pos = at, similarity = rep(1, 5), separation = 50, typical = 0) {
    .ecg_rr_boundary(at, pos, anchor, 3L, anchor[3L], similarity, 250, length(sig),
                     function(k) sig[k], typical, separation, FALSE)[3L]
  }
  expect_equal(run(), anchor[3L])
  expect_equal(run(similarity = c(1, 1, 1, .89, 1)), at[3L])
  expect_equal(run(typical = 2), at[3L])
  expect_equal(run(pos = at + c(0, 0, 0, -22, 0)), at[3L])
  expect_equal(run(pos = at + c(0, 0, 0, -5, 0), separation = 246), at[3L])
})

test_that("sub-five-millisecond gains cannot justify crossing the reference", {
  anchor <- c(500, 800)
  check <- function(old, new, typical = 0, hz = 257) {
    .ecg_rr_review(anchor + old, anchor + new, anchor, c(TRUE, TRUE), 1:2,
                   hz, 1000L, NULL, NULL, c(FALSE, FALSE), FALSE, typical) - anchor
  }
  # Only one sample of gain, rounding 5 ms down to one sample at 257 Hz.
  expect_equal(check(c(-9, -5), c(-2, -5)), c(-9, -5))
  expect_equal(check(c(10, 11), c(-1, -1), -2), c(10, 11))
  expect_equal(check(c(10, 11), c(-2, -2), -2), c(-2, -2))
  expect_equal(check(c(0, 4), c(0, 3)), c(0, 3))
  expect_equal(check(c(0, 4), c(0, -2)), c(0, -2))
  expect_equal(check(c(0, 2), c(0, -1), hz = 200), c(0, -1))
})
