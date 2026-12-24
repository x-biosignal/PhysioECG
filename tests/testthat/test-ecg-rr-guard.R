test_that("support shape accepts inverted complexes and rejects flat or displaced peaks", {
  sr <- 400
  ref <- seq(100L, 1000L, 100L)
  sig <- numeric(1100L)
  sig[ref] <- 2
  sig[ref[2]] <- -3
  sig[ref[3:4]] <- 0
  sig[ref[4] + 5] <- 2
  reliable <- .ecg_rr_shape(function(k) sig[k], ref, sr, length(sig))
  expect_identical(which(!reliable), 3:4)
  expect_false(any(.ecg_rr_shape(function(k) rep(0, length(k)), ref, sr, length(sig))))
})

test_that("both adjacent intervals must justify a move, including after rollbacks", {
  ref <- (1:5) * 400
  check <- function(lag, proposal, reliable = rep(TRUE, 5L), options = vector("list", 5L)) {
    .ecg_rr_guard(ref + lag, ref + proposal, ref, rep(TRUE, 5L), 1:5,
                  reliable, 400, 80, options) - ref
  }
  expect_equal(check(c(0, 0, 20, 0, 0), rep(0, 5L)), rep(0, 5L))
  # One interval would improve greatly but the next would get worse.
  expect_equal(check(c(0, 0, 20, 20, 0), c(0, 0, 0, 20, 0)), c(0, 0, 20, 20, 0))
  # Exactly two samples at 400 Hz meet the 5 ms margin. One does not.
  expect_equal(check(c(0, 0, 20, 0, 0), c(0, 0, 18, 0, 0)), c(0, 0, 18, 0, 0))
  expect_equal(check(c(0, 0, 20, 0, 0), c(0, 0, 19, 0, 0)), c(0, 0, 20, 0, 0))
  # A weak neighbour vetoes the first move. The others must then revert in turn.
  lag <- c(0, 20, 20, 20, 0)
  expect_equal(check(lag, rep(0, 5L), c(FALSE, rep(TRUE, 4L))), lag)
  # Independent maxima distort the middle interval. A pair of alternative
  # extrema restores agreement without undoing the two outer improvements.
  options <- list(NULL, ref[2] + c(-6, 2), ref[3] + c(2, 7), NULL, NULL)
  expect_equal(check(c(0, 24, 28, 0, 0), c(0, -6, 7, 0, 0), options = options),
               c(0, 2, 2, 0, 0))
})

test_that("dense and column-wise RR calculations agree and validate only used leads", {
  ref <- (1:20) * 400L
  target <- ref + 4L
  at <- target
  at[c(5, 10, 15)] <- at[c(5, 10, 15)] + 40L
  data <- matrix(0, 8400L, 2L, dimnames = list(NULL, c("main", "ref")))
  data[ref, 2] <- 2
  data[target, 1] <- 1
  data[at + 40L, 1] <- 0.05
  data[at[c(5, 10, 15)], 1] <- 0.15
  peaks <- data.frame(channel = rep(1:2, each = 20L), sample = c(at, ref))
  peaks$time_sec <- (peaks$sample - 1) / 400
  run <- function(x, p = peaks) {
    pe <- PhysioExperiment(assays = list(raw = x), samplingRate = 400)
    ecgRRintervals(pe, p, support_channel = "ref")
  }
  expected <- run(data)
  expect_identical(which(expected$adjusted), c(4L, 5L, 9L, 10L, 14L, 15L))
  expect_identical(run(cbind(data, unused = NA_real_)), expected)
  third <- transform(peaks[1:20, ], channel = 3L)
  multi <- run(cbind(data, other = -data[, 1]), rbind(peaks, third))
  expect_equal(multi$rr_ms, rep(1000, 57))
  expect_identical(multi$adjusted[39:57], expected$adjusted[1:19])
  bad <- data
  bad[1, 1] <- Inf
  expect_error(run(bad), "finite")
  bad[1, 2] <- NA_real_
  expect_error(run(bad), "finite")
  duplicate <- rbind(peaks, peaks[1, ])
  expect_error(run(data, duplicate), "unique in-range")
})

test_that("equidistant right extrema are both considered when pairing moves", {
  expect_equal(.ecg_rr_joint(c(100, 104), c(199, 201, 209), c(104, 209), 100),
               c(100, 201))
  expect_equal(.ecg_rr_joint(100, c(199, 201), c(100, 200), 100), c(100, 199))
})
