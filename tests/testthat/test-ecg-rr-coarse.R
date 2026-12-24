test_that("coarse timing checks both intervals and repeats after a reversal", {
  run <- function(lag, move, sim = rep(1, length(lag)), dispersed = FALSE,
                  anchors = seq_along(lag) * 100L, j = seq_along(lag),
                  typical = 0, original = TRUE) {
    at <- anchors[j] + lag
    x <- numeric(max(at) + 100)
    if (original) x[at] <- 1
    .ecg_rr_coarse(at, at + move, lag, abs(lag) <= 19, j, sim, 128,
                   length(x), function(i) x[i], typical, dispersed) - anchors[j]
  }
  lag <- c(0, 8, 0)
  expect_equal(run(lag, c(0, -1, 0)), lag)
  expect_equal(run(lag, c(0, -2, 0)), c(0, 6, 0))
  expect_equal(run(lag, c(0, -4, 0), dispersed = TRUE), lag)
  expect_equal(run(lag, c(0, -5, 0), dispersed = TRUE), c(0, 3, 0))
  expect_equal(run(lag, c(0, -5, 0), c(.85, 1, 1), TRUE), lag)
  expect_equal(run(lag, c(0, -8, 0), c(.85, 1, 1), TRUE), c(0, 0, 0))
  expect_equal(run(lag, c(0, -8, 0), c(1, .7, 1)), lag)
  expect_equal(run(lag, c(0, -8, 0), c(1, .7, 1), original = FALSE), c(0, 0, 0))
  # Moving a run together first contradicts only the far edge.
  expect_equal(run(c(0, 8, 8, 22), c(0, -8, -8, 0)), c(0, 8, 8, 22))
  expect_equal(run(c(0, 8, -22), c(0, -8, 0)), c(0, 0, -22))
  expect_equal(run(c(0, 8, 23), c(0, -8, 0)), c(0, 8, 23))
  expect_equal(run(c(0, 8, 23), c(0, -8, 0), typical = 3), c(0, 0, 23))
  # A long interval next to a skipped beat and a shared anchor are ambiguous.
  expect_equal(run(lag, c(0, -8, 0), anchors = c(100, 300, 400, 500),
                   j = c(1, 2, 4)), lag)
  expect_equal(run(c(-30, 8, 0), c(0, -8, 0), j = c(1, 1, 2)), c(-30, 8, 0))
})

test_that("irregular intervals need a convincing support shape on the coarse grid", {
  estimate <- function(hz, similarity, ratio, level = 5) {
    spacing <- round(.5 * hz)
    ref <- seq_len(25) * spacing
    k <- c(5, 12, 19)
    for (i in k) ref[i:25] <- ref[i:25] + round(spacing * (ratio - 1))
    at <- ref
    at[k] <- at[k] + round(.10 * hz)
    x <- numeric(max(at) + hz)
    x[ref] <- 1
    x[at[k]] <- .1
    x[at + round(.10 * hz)] <- 2 / level
    .ecg_rr_positions(function(i) x[i], at, ref, rep(40, 25), hz,
                      ceiling(.2 * hz), length(x), rep(similarity, 25),
                      function(i) as.numeric(i %in% ref))[k] - ref[k]
  }
  expect_equal(estimate(128, .95, 2), rep(0, 3))
  expect_equal(estimate(128, .94, 2), rep(13, 3))
  expect_equal(estimate(128, 1, 2.1), rep(13, 3))
  expect_equal(estimate(128, 1, 1.5, 10), rep(13, 3))
  expect_equal(estimate(200, 1, 1.5), rep(20, 3))
})

test_that("sparse interval selection retains original indices and edge clipping", {
  for (mask in 0:255) {
    moved <- as.logical(intToBits(mask)[1:8])
    expect_identical(.ecg_rr_affected(moved), which(moved[-1] | moved[-8]))
  }
  sr <- 216.66666666666669
  x <- sin(seq_len(201L))
  at <- c(33L, 80L, 169L)
  clipped <- function(ms) x[pmax(1, pmin(length(x), at + round(ms * sr / 1000)))]
  center <- abs(x[at] - (clipped(-50) + clipped(50)) / 2)
  scale <- median((abs(clipped(-150) - clipped(-100)) +
                     abs(clipped(150) - clipped(100))) / 2)
  expect_equal(.ecg_rr_contrast(function(i) x[i], at, sr, length(x)), center / scale)
})
