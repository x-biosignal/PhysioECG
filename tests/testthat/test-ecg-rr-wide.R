test_that("a stronger but ineligible deflection does not hide an eligible extremum", {
  hz <- 250L
  beat <- seq_len(22L) * hz
  raw <- beat
  raw[c(4, 8, 18)] <- beat[c(4, 8, 18)] + 25L
  raw[12] <- beat[12] - 41L
  x <- matrix(0, 23L * hz, 2L)
  x[beat, 2L] <- 2
  x[beat, 1L] <- 1
  x[raw[raw != beat], 1L] <- .1
  x[raw + 25L, 1L] <- .05
  # The larger excursion lies inside the search window but away from the
  # stable inter-lead lag. It must not win the ranking and then be rejected.
  x[beat[12] + 4L, 1L] <- 4
  peaks <- data.frame(channel = rep(1:2, each = length(beat)), sample = c(raw, beat))
  peaks$time_sec <- (peaks$sample - 1) / hz
  estimate <- function(x) {
    pe <- PhysioExperiment(assays = list(raw = x), samplingRate = hz)
    ecgRRintervals(pe, peaks, support_channel = 2L)
  }
  rr <- estimate(x)
  expect_equal(rr$end_sample[11], beat[12])
  expect_equal(rr$rr_ms[11:12], c(1000, 1000))
  expect_equal(rr$raw_rr_ms[11:12], diff(raw[11:13]) * 4)
  x[beat[12], 1L] <- 0
  expect_equal(estimate(x)$end_sample[11], raw[12])
})

test_that("a missed support beat requires evidence at an uncertain target location", {
  anchor <- c(200, 400, 800, 1000, 1200)
  at <- anchor + c(0, 25, 0, 0, 0)
  target <- support <- numeric(1400)
  target[at] <- 1
  support[anchor] <- 1
  check <- function(j, uncertain = at != anchor) {
    .ecg_rr_review(at, anchor, anchor, rep(TRUE, 5L), j, 200, length(target),
                   function(k) target[k], function(k) support[k], uncertain, FALSE)
  }
  expect_equal(check(c(1, 2, 4, 5, 6)), at)
  expect_equal(check(1:5), anchor)
  expect_equal(check(c(1, 2, 4, 5, 6), rep(FALSE, 5L)), anchor)
  target[anchor[2]] <- 1
  expect_equal(check(c(1, 2, 4, 5, 6)), anchor)
})

test_that("a strong outside neighbour can veto a one-sided timing change", {
  ref <- c(200, 400, 600)
  lag <- c(-45, -20, 0)
  at <- ref + lag
  pos <- ref + c(-45, 3, 0)
  check <- function(score = c(13, 10, 8), j = 1:3, mutual = rep(TRUE, 3),
                    sr = 250, proposal = pos) {
    .ecg_rr_one_sided(at, proposal, lag, c(FALSE, TRUE, TRUE), mutual, j, score, 9, sr)
  }
  expect_equal(check(), at)
  expect_equal(check(c(9, 10, 8)), pos)
  expect_equal(check(c(8, 6, 8)), pos)
  expect_equal(check(j = c(1, 3, 4)), pos)
  expect_equal(check(mutual = c(FALSE, TRUE, TRUE)), pos)
  expect_equal(check(sr = 200), pos)
  closer <- ref + c(-45, -25, 0)
  expect_equal(check(proposal = closer), closer)
  expect_equal(.ecg_rr_one_sided(rev(-at), rev(-pos), rev(-lag), c(TRUE, TRUE, FALSE),
                                rep(TRUE, 3), 1:3, c(8, 10, 13), 9, 250), rev(-at))
})
