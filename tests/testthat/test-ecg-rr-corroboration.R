test_that("adjacent support waveforms are compared with the target at a proposed time", {
  sr <- 400
  anchor <- (1:7) * sr
  n <- 3200L
  at <- anchor + c(0, 0, 0, 16, 0, 0, 0)
  target <- support <- numeric(n)
  target[at] <- 1
  support[anchor] <- 1
  # A different surrounding waveform changes the wider correlation, while
  # the centre remains a detected peak in both signals.
  support[anchor[4L] + 30] <- 8
  uncertain <- at != anchor
  check <- function(uncertain, paired = rep(TRUE, 7L)) {
    .ecg_rr_review(at, anchor, anchor, paired, 1:7, sr, n,
                   function(k) target[k], function(k) support[k], uncertain, FALSE)
  }
  expect_identical(check(uncertain), at)
  expect_identical(check(!rep(TRUE, 7L)), anchor)
  expect_identical(check(uncertain, !uncertain), anchor)
  target[anchor[4L]] <- 1
  expect_identical(check(uncertain), anchor)
  target[anchor[4L]] <- 0
  support[anchor[4L] + 30] <- 0
  expect_identical(check(uncertain), anchor)
})

test_that("strong target beats require a clear interval improvement", {
  anchor <- seq(400, 2000, by = 400)
  x <- numeric(2400)
  x[anchor] <- 1
  read <- function(k) x[k]
  check <- function(lag, new = 0, strong = TRUE) {
    at <- pos <- anchor
    at[3] <- at[3] + lag
    pos[3] <- pos[3] + new
    .ecg_rr_review(at, pos, anchor, rep(TRUE, 5), 1:5, 400, length(x),
                   read, read, rep(FALSE, 5), strong)[3] - anchor[3]
  }
  expect_equal(check(10), 10)
  expect_equal(check(10, strong = FALSE), 0)
  expect_equal(check(11), 0)
  expect_equal(check(16, 11), 16)
  # Similarity is low. A gain of 16 samples meets 40 ms, 15 does not.
  x[anchor[3] + 30] <- 8
  expect_equal(check(16), 0)
  expect_equal(check(15), 15)
  expect_equal(check(-16), 0)
})

test_that("the wide window keeps singleton dimensions and handles flat signals", {
  x <- seq_len(100)
  read <- function(k) x[k]
  expect_equal(dim(.ecg_rr_windows(read, 1, 400, length(x), 100)), c(1L, 9L))
  expect_true(all(is.finite(.ecg_rr_windows(read, c(1L, 100L), 400, length(x), 100))))
  expect_equal(.ecg_rr_correlation(c(-3, 0, 2, NA), c(4, 0, Inf, 3)), c(.75, 0, 0, 0))
  expect_identical(.ecg_rr_shape(function(k) rep(0, length(k)), 1:10, 400, 100, 10L), FALSE)
})
