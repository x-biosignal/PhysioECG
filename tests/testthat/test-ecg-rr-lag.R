test_that("stable inter-lead delay guides the choice of extremum in either direction", {
  hz <- 500L
  ref <- seq_len(23) * hz
  outliers <- c(5, 12, 19)
  estimate <- function(delay, scatter = 0L, include = TRUE, direction = sign(delay)) {
    target <- ref + delay + rep_len(c(-scatter, 0L, scatter), length(ref))
    raw <- target
    raw[outliers] <- ref[outliers] + direction * 40L
    x <- matrix(0, 24L * hz, 2L)
    x[ref, 2] <- 1
    x[target, 1] <- 1
    x[raw + 50L, 1] <- .1
    x[raw[outliers], 1] <- .2
    # A stronger peak occurs at zero lag. Its timing is inconsistent
    # with the delay of the rest of the record.
    x[ref[outliers], 1] <- 2
    if (!include) x[target[outliers], 1] <- 0
    peaks <- data.frame(channel = rep(1:2, each = length(ref)), sample = c(raw, ref))
    peaks$time_sec <- (peaks$sample - 1) / hz
    pe <- PhysioExperiment(assays = list(raw = x), samplingRate = hz)
    rr <- ecgRRintervals(pe, peaks, support_channel = 2)
    expect_equal(rr$raw_rr_ms[rr$channel == 1], diff(raw) * 2)
    expect_false(any(rr$adjusted[rr$channel == 2]))
    rr$start_sample[outliers] - ref[outliers]
  }
  expect_equal(estimate(10L), rep(10, 3))
  expect_equal(estimate(-10L), rep(-10, 3))
  expect_equal(estimate(8L), rep(0, 3))
  expect_equal(estimate(10L, direction = -1L), rep(0, 3))
  expect_equal(estimate(10L, 4L), rep(0, 3))
  # A fallback on a clear, large error still has to match the template.
  expect_equal(estimate(10L, include = FALSE), rep(0, 3))
})

test_that("lag review asks for evidence on the uncertain side of a change", {
  check <- function(shift = 20, lag = -14, next_lag = 6, sim = .95, gap = 1L) {
    at <- c(200, 400, 600)
    .ecg_rr_lag_checks(at, at + c(0, shift, 0), c(6, lag, next_lag),
                       c(TRUE, TRUE, abs(next_lag) <= 38), c(1L, 2L, 2L + gap),
                       c(1, sim, 1), 6, 250)
  }
  expect_length(check(), 0L)
  expect_equal(check(7, 13), 2L)
  expect_equal(check(-7, 13), 2L)
  expect_equal(check(sim = .8), 2L)
  expect_equal(check(shift = 15), 2L)
  expect_equal(check(next_lag = -48), 2L)
  expect_length(check(next_lag = -48, gap = 2L), 0L)
  expect_length(check(next_lag = -51), 0L)
  expect_length(check(next_lag = 48), 0L)
})
