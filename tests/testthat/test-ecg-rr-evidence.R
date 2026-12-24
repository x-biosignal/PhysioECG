test_that("joint shifts may approach a support interval by one sample", {
  ref <- 100 * 1:4
  run <- function(old, new) {
    .ecg_rr_coarse(ref + old, ref + new, old, rep(TRUE, 4), 1:4, rep(1, 4),
                   128, 500, function(k) stop("no waveform needed"), 0, FALSE) - ref
  }
  lag <- c(0, 7, 10, 0)
  expect_equal(run(lag, c(0, 3, 5, 0)), c(0, 3, 5, 0))
  expect_equal(run(-lag, c(0, -3, -5, 0)), c(0, -3, -5, 0))
  # The shared interval must neither cross the anchor nor land on it.
  expect_equal(run(lag, c(0, 3, 1, 0)), lag)
  close <- c(0, 7, 8, 0)
  expect_equal(run(close, c(0, 3, 3, 0)), close)
  expect_equal(run(lag, c(0, 7, 9, 0)), lag)
})

test_that("an opposite pair can support a move beside an ambiguous assignment", {
  run <- function(outside = -30, shared = TRUE, clear = TRUE, confidence = .9) {
    anchor <- c(if (shared) 200 else 130, 200, 300)
    j <- c(if (shared) 2L else 1L, 2L, 3L)
    lag <- c(outside, 8, 0)
    at <- anchor + lag
    pos <- at + c(0, -8, 0)
    got <- .ecg_rr_coarse(at, pos, lag, c(FALSE, TRUE, TRUE), j, c(1, 1, confidence),
                          128, 400, function(k) stop("no waveform needed"), 0, FALSE,
                          clear = c(FALSE, clear, FALSE))
    got[2] - anchor[2]
  }
  expect_equal(run(), 0)
  expect_equal(run(clear = FALSE), 8)
  expect_equal(run(confidence = .89), 8)
  expect_equal(run(25, FALSE), 0)
  expect_equal(run(25, FALSE, FALSE), 8)
  # A distinct anchor within the outer pairing bin still contradicts the move.
  expect_equal(run(22, FALSE), 8)
})

test_that("dispersed timing requires a better target shape for isolated small changes", {
  run <- function(side = 0, clear = FALSE, original = FALSE, confidence = .9) {
    anchor <- c(100, 200, 300)
    lag <- c(0, 8, 0)
    at <- anchor + lag
    pos <- anchor + c(0, 4, 0)
    x <- numeric(400)
    x[pos] <- 1
    x[pos[2] - 6] <- side
    if (original) x[at[2]] <- 1
    template <- as.numeric(-4:4 == 0) - 1/9
    got <- .ecg_rr_coarse(at, pos, lag, rep(TRUE, 3), 1:3, c(1, confidence, 1),
                          128, 400, function(k) x[k], 0, TRUE, template,
                          c(FALSE, clear, FALSE))
    got[2] - anchor[2]
  }
  expect_equal(run(), 4)
  expect_equal(run(original = TRUE), 8)
  expect_equal(run(confidence = .89), 8)
  expect_equal(run(side = .6), 8)
  expect_equal(run(side = .6, clear = TRUE), 4)
  expect_equal(run(side = 2, clear = TRUE), 8)
})
