add_noise <- function(pe, sd, seed) {
  set.seed(seed)
  a <- SummarizedExperiment::assay(pe, "raw")
  SummarizedExperiment::assay(pe, "raw") <- a + matrix(rnorm(length(a), sd = sd),
                                                       nrow = nrow(a))
  pe
}

test_that("all detectors agree on beat count and handle inverted leads", {
  pe <- make_ecg(n_time = 5000, sr = 500, heart_rate = 72)  # ~11-12 beats
  ref <- nrow(ecgDetectRpeaks(pe, method = "pan_tompkins"))
  for (m in c("hamilton", "elgendi", "christov")) {
    n <- nrow(ecgDetectRpeaks(pe, method = m))
    expect_lte(abs(n - ref), 1L)          # within +/-1 beat of Pan-Tompkins
  }

  peA <- pe
  SummarizedExperiment::assay(peA, "raw") <- -SummarizedExperiment::assay(pe, "raw")
  for (m in c("hamilton", "elgendi", "christov")) {
    p <- ecgDetectRpeaks(peA, method = m)
    expect_true(nrow(p) >= 8 && nrow(p) <= 15)
    expect_true(all(p$amplitude < 0))     # amplitude reported from inverted lead
  }
})

test_that("bSQI is ~1 on clean ECG and drops on noisy ECG", {
  set.seed(1)
  pe <- make_ecg(n_time = 5000, sr = 500, heart_rate = 72)
  expect_gt(ecgBeatSQI(pe)$bSQI, 0.95)                       # clean -> agreement
  expect_lt(ecgBeatSQI(add_noise(pe, 1.0, 11))$bSQI, 0.7)    # noisy -> disagreement
})

test_that("ecgBeatSQIgate accepts clean and rejects noisy channels", {
  pe <- make_ecg(n_time = 5000, sr = 500, heart_rate = 72)
  g <- ecgBeatSQIgate(pe, threshold = 0.8)
  expect_true("accept" %in% names(g))
  expect_true(g$accept[1])
  expect_false(ecgBeatSQIgate(add_noise(pe, 1.0, 2), threshold = 0.8)$accept[1])
})

test_that("bandpass keeps its passband: gain peaks at the band centre, not 2x it", {
  fb <- PhysioECG:::.fir_bandpass
  sr <- 500; n <- 5000; t <- (0:(n - 1)) / sr
  gain <- function(f) {
    y <- fb(sin(2 * pi * f * t), sr, 5, 15, order = 65)
    sqrt(2 * mean(y[500:(n - 500)]^2))            # ~peak amplitude of a sinusoid
  }
  expect_gt(gain(10), 0.9)                          # centre of 5-15 Hz -> unit gain
  expect_gt(gain(10), gain(20))                     # not doubled to a 10-30 band
  expect_lt(gain(30), 0.2)                          # well outside the true band
})

test_that("R-peak fiducial stays on R for a deep-S (biphasic) lead", {
  sr <- 500; n <- 5000
  sig <- numeric(n)
  locs <- seq(400, n - 200, by = 400)
  for (L in locs) { sig[L] <- 1.0; sig[L + 30] <- -1.6 }   # positive R, deeper S
  sig <- as.numeric(stats::filter(sig, rep(1 / 5, 5), sides = 2))
  sig[is.na(sig)] <- 0
  pe <- PhysioCore::PhysioExperiment(assays = list(raw = matrix(sig, ncol = 1)),
                                     samplingRate = sr)
  for (m in c("pan_tompkins", "hamilton", "elgendi", "christov")) {
    pk <- ecgDetectRpeaks(pe, method = m)
    expect_true(all(pk$amplitude > 0),
                info = paste(m, "should report the positive R amplitude"))
    nearest <- vapply(pk$sample, function(s) min(abs(s - locs)), numeric(1))
    expect_true(all(nearest <= 5),
                info = paste(m, "fiducial should land within 5 samples of R"))
  }
})

test_that(".find_local_maxima handles a signal with a single local maximum", {
  flm <- PhysioECG:::.find_local_maxima
  expect_equal(flm(c(0, 0, 1, 0, 0), min_distance = 2L), 3L)   # was a crash
  expect_equal(flm(c(0, 0, 0, 0), min_distance = 2L), integer(0))
})

test_that(".ecg_match_beats matches one-to-one within the window", {
  match <- PhysioECG:::.ecg_match_beats
  expect_equal(match(c(100, 200, 300), c(105, 205, 295), 10), 3L)
  expect_equal(match(c(100, 200), 150, 10), 0L)              # both too far
  expect_equal(match(integer(0), c(1, 2), 10), 0L)           # empty a
})

test_that("local peak suppression matches a direct descending-height search", {
  reference <- function(x, distance) {
    candidates <- which(vapply(seq_along(x), function(i)
      i > 1L && i < length(x) && x[i] > 0 && x[i] > x[i-1] && x[i] >= x[i+1],
      logical(1)))
    chosen <- integer()
    for (j in candidates[order(-x[candidates], candidates)]) {
      if (all(abs(j - chosen) >= distance)) chosen <- c(chosen, j)
    }
    sort(chosen)
  }
  set.seed(104L)
  for (x in list(c(3,0,2,2,0,2,0,3), rep(0, 70), sample(-2:4, 300, TRUE))) {
    for (distance in c(1, 3, 10, 64, 500)) {
      expect_identical(PhysioECG:::.find_local_maxima(x, distance), reference(x, distance))
    }
  }
})

test_that("refinement allows opposite-polarity beats in a single lead", {
  sig <- numeric(1500)
  loc <- c(201L, 501L, 801L, 1101L)
  sig[loc] <- c(1, 1, -2, 1)
  sig[loc+10L] <- c(-1.6, -1, .2, -.5)
  expect_identical(PhysioECG:::.ecg_refine_peaks(sig, loc + 50L, 360), loc)
})

test_that("Pan-Tompkins aligns low and inverted beats despite delay and drift", {
  # Include early and late beats, a large offset and a large complex followed
  # by smaller ones. At low rates the 65-tap FIR delay alone exceeds 220 ms.
  seconds <- c(.12, .85, 1.48, 2.11, 2.9, 3.7, 4.55, 5.18, 5.96, 6.8,
               7.5, 8.2, 9.05, 9.90)
  height <- c(1, -1, .45, 1.1, 1.6, -.65, .5, 1, -1, 1, 1.8, .65, -1, .8)
  for (sr in c(125, 250, 360, 500, 1000)) {
    t <- seq_len(10 * sr) / sr
    ref <- round(seconds * sr)
    x <- 12 + .4 * sin(2 * pi * .33 * t)
    for (j in seq_along(ref)) {
      x <- x + height[j] * exp(-.5 * ((t - ref[j] / sr) / .013)^2)
    }
    pe <- PhysioExperiment(assays = list(raw = cbind(x, -x)), samplingRate = sr)
    peaks <- ecgDetectRpeaks(pe)
    expect_equal(peaks$sample, rep(ref, 2L))
    expect_equal(peaks$channel, rep(1:2, each = length(ref)))
    expect_equal(peaks$amplitude, c(x[ref], -x[ref]))
  }
})

test_that("Pan-Tompkins suppresses only isolated weak precursors", {
  # The smaller wave 220 ms before the second large complex is a precursor.
  # In a sustained short run, the same amplitude ratio must preserve beats.
  sr <- 500
  t <- seq_len(6 * sr) / sr
  detect <- function(seconds, height) {
    x <- numeric(length(t))
    for (i in seq_along(seconds)) {
      x <- x + height[i] * exp(-.5 * ((t - seconds[i]) / .013)^2)
    }
    .ecg_run_detector(x, sr, "pan_tompkins")
  }
  centers <- c(.5, 1.28, 1.5, 2.5, 3.5, 4.5, 5.5)
  expect_equal(detect(centers, c(1, .6, 1, 1, 1, 1, 1)), centers[-2] * sr)
  expect_equal(detect(centers, rep(1, 7)), centers * sr)
  run <- c(.5, 1.28, 1.5, 1.72, 1.94, 3, 4, 5)
  expect_equal(detect(run, c(1, .6, 1, .6, 1, 1, 1, 1)), run * sr)
  expect_equal(detect(centers[-1], c(.6, 1, 1, 1, 1, 1)), centers[-1] * sr)
})

test_that("constant leads and short records do not generate an onset transient", {
  for (n in c(1L, 2L, 32L, 5000L)) {
    expect_identical(.ecg_run_detector(rep(10, n), 360, "pan_tompkins"), integer(0))
  }
})

test_that("post-refinement spacing is enforced for all detectors", {
  set.seed(122)
  v <- matrix(rnorm(12000), ncol = 1)
  pe <- PhysioExperiment(assays = list(raw = v), samplingRate = 256)
  for (m in c("pan_tompkins", "hamilton", "elgendi", "christov")) {
    peaks <- ecgDetectRpeaks(pe, method = m, refractory_ms = 200)
    expect_gt(nrow(peaks), 2L)
    expect_gte(min(diff(peaks$sample)), 52)
    expect_equal(peaks$amplitude, as.vector(v[peaks$sample, 1]))
  }
  expect_error(ecgDetectRpeaks(pe, refractory_ms = -1), "refractory_ms")
})
