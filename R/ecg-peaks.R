#' Detect R-Peaks in ECG Signal
#'
#' Identifies R-peaks in ECG data using one of four QRS detectors. All share a
#' bandpass front end and automatic polarity handling but differ in their
#' feature transform and threshold rule: \code{"pan_tompkins"} (5-15 Hz,
#' derivative-square-integrate, adaptive threshold on the RMS scale), \code{"hamilton"}
#' (8-16 Hz, rectified derivative, 80 ms integration, running mean of the last
#' eight QRS/noise peaks), \code{"elgendi"} (8-20 Hz, squared, two moving
#' averages with an event-block threshold), and \code{"christov"} (9-30 Hz,
#' rectified derivative smoothed over 30 ms, adaptive steep-slope M-threshold
#' with decay).
#'
#' A candidate is aligned to the negative deflection when the positive
#' excursion from baseline is less than half the negative excursion.
#' The polarity decision is made separately for each candidate. The
#' Pan-Tompkins variant compensates filter and integration delay before
#' searching the original ECG within 100 ms on each side. Its baseline is
#' the mean of the two window endpoints. To reduce P-wave detections, it
#' discards the first of two candidates less than 250 ms apart if its
#' integrated energy is less than half the second's and both surrounding
#' intervals are at least three times the pair's separation. This heuristic
#' can also suppress a weak beat in an isolated close pair. Other detectors
#' use the lead median and omit this step.
#'
#' Optional multi-lead support searches each other lead again at 5-35 Hz
#' with a threshold fraction of one fifth. After a gap longer than 2.5 s,
#' each rejected candidate moves the running signal level one eighth of
#' the way toward the noise level. A new run must match at least three
#' consecutive support peaks in the same gap between existing detections,
#' with at most 2.5 s between candidates. Matching uses 80 ms rounded to
#' samples, capped below half the refractory interval. Times and amplitudes
#' come from the target lead. Add-only mode keeps all detections. Shared
#' artifacts or misaligned leads can introduce false detections. Inspect
#' added peaks before using them for interval analysis.
#'
#' Consensus mode first requires at least three matches within 80 ms and
#' agreement on more than half of the smaller initial peak count. Otherwise
#' it returns independent detections. After the usual run search, further
#' changes require a support-lead \code{\link{ecgBeatSQI}} of at least 0.8
#' (Pan-Tompkins and Elgendi, 150 ms tolerance). Two rules then apply
#' independently, using detections before any exclusions.
#'
#' Additional candidates must match a support beat within 50 ms and be at
#' least one second inside the first and last support beats. Within 10 s
#' on either side there must be at least four such candidates and five
#' target detections. At least 80 percent of those detections must match
#' support beats within 80 ms, with at least 80 percent of the support
#' beats covered after including candidates. Agreement between support
#' detectors must also reach 0.8 in this window (80 ms tolerance).
#'
#' Exclusion requires more than half the initial support detections to
#' match initial target detections within 40 ms. A target detection over
#' 200 ms from all support beats is excluded only if the three support
#' beats on each side give five intervals within 15 percent of their
#' median. Tolerances are rounded to samples. Cross-lead matching and
#' local detector matching are capped below half the refractory interval.
#' These checks cannot establish that two leads are synchronized.
#'
#' @param x A PhysioExperiment object with finite ECG data.
#' @param method Detection method: one of \code{"pan_tompkins"} (default),
#'   \code{"hamilton"}, \code{"elgendi"} or \code{"christov"}.
#' @param threshold_factor Retained for backward compatibility; the
#'   initial Pan-Tompkins pass uses one third of the difference
#'   between running signal and noise amplitudes above the noise level.
#' @param refractory_ms Refractory period in milliseconds. No two peaks can
#'   be closer than this (default: 200). Applied again after refinement,
#'   keeping the earlier peak when two refined locations are too close.
#' @param assay_name Name of the assay to use. If \code{NULL}, the default
#'   assay is used.
#' @param beta Offset factor for the Elgendi event threshold
#'   \code{MA_beat + beta * mean(squared signal)} (default 0.08).
#'   Also used for the Elgendi quality check in consensus mode.
#' @param review If TRUE, append two experimental flags for waveform review
#'   with the Pan-Tompkins detector (at least 50 Hz). Review flags do not
#'   remove peaks. Both can mark real beats. Inspect the waveform before
#'   interpreting a flag. Neither flag classifies a rhythm.
#' @param support_channel Optional one-based index or unique channel name
#'   (column name or label) of a reliable, synchronized ECG lead in the
#'   same assay. Requires at least two leads, Pan-Tompkins and a sampling
#'   rate above 70 Hz. The support lead is unchanged. The default
#'   \code{NULL} detects each lead independently.
#' @param support_mode With a support lead, \code{"add"} (default) only
#'   adds confirmed runs. Select \code{"consensus"} explicitly to also
#'   recover recurring short gaps and exclude isolated detections between
#'   regular support beats. This offline option can omit real beats or add
#'   false ones, especially if the leads drift out of sync. Inspect the
#'   additions and exclusions before interpreting intervals.
#' @return A data.frame with one row per detected R-peak and the following
#'   columns:
#'   \describe{
#'     \item{channel}{Integer channel index (1-based).}
#'     \item{sample}{Integer sample index of the R-peak within the assay
#'       matrix.}
#'     \item{time_sec}{Time of the R-peak in seconds from signal onset.}
#'     \item{amplitude}{Amplitude of the raw signal at the R-peak location
#'       (in original units, not inverted).}
#'   }
#'   Returns a zero-row data.frame with the same column structure if no peaks
#'   are detected. With \code{review = TRUE}, two logical columns are added.
#'   \code{weak_follower} marks a broad, weak deflection within 360 ms of
#'   a preceding peak, with a following gap at least 1.5 times as long.
#'   In windows of 75 ms on each side, its maximum absolute first difference
#'   must be below a quarter of both neighbors' and, after dividing by
#'   peak-to-peak range, below two thirds of the preceding peak's.
#'   \code{rapid_low_frequency} marks runs of at least six peaks with mean
#'   spacing under 400 ms over four surrounding intervals and over 80 percent
#'   of the power from approximately 2.5 to 24.5 Hz concentrated in the
#'   2.5 to 5.5 Hz band (two-second centered Hann window). Incomplete windows
#'   are left unmarked. Flags use future samples and are for offline review.
#'   When \code{support_channel} is set, the logical column \code{assisted}
#'   marks added peaks. In consensus mode, \code{attr(peaks, "excluded")}
#'   contains the four original columns for excluded peaks, including
#'   zero rows when none were excluded. Review flags are computed after
#'   all changes. The support lead itself is always retained unchanged.
#'
#' @references Pan, J. & Tompkins, W.J. (1985). "A real-time QRS detection
#'   algorithm." \emph{IEEE Transactions on Biomedical Engineering}, 32(3),
#'   230--236. \doi{10.1109/TBME.1985.325532}
#'
#'   Hamilton, P. (2002). "Open source ECG analysis." \emph{Computers in
#'   Cardiology}, 29, 101--104.
#'
#'   Elgendi, M. (2013). "Fast QRS detection with an optimized knowledge-based
#'   method." \emph{PLoS ONE}, 8(9), e73557. \doi{10.1371/journal.pone.0073557}
#'
#'   Christov, I. (2004). "Real time electrocardiogram QRS detection using
#'   combined adaptive threshold." \emph{BioMedical Engineering OnLine}, 3, 28.
#'   \doi{10.1186/1475-925X-3-28}
#'
#' @seealso \code{\link{ecgRRintervals}} for computing RR intervals from
#'   detected peaks, \code{\link{ecgBeatSQI}} for detector-agreement quality,
#'   \code{\link{ecgDelineate}} for full waveform morphology
#'   analysis, \code{\link{ecgSignalQuality}} for signal quality assessment.
#'
#' @export
#' @examples
#' set.seed(1)
#' pe <- make_ecg(n_time = 5000, sr = 500, heart_rate = 72)
#' peaks <- ecgDetectRpeaks(pe)
#' head(peaks)
#' two <- make_ecg(n_time = 5000, n_channels = 2, sr = 500)
#' supported <- ecgDetectRpeaks(two, support_channel = 1L, support_mode = "consensus")
#' head(supported[supported$assisted, ])
#' head(attr(supported, "excluded"))
ecgDetectRpeaks <- function(x, method = c("pan_tompkins", "hamilton",
                                          "elgendi", "christov"),
                            threshold_factor = 0.6,
                            refractory_ms = 200,
                            assay_name = NULL,
                            beta = 0.08, review = FALSE,
                            support_channel = NULL,
                            support_mode = c("add", "consensus")) {
  stopifnot(inherits(x, "PhysioExperiment"))
  if (!is.logical(review) || length(review) != 1L || is.na(review)) {
    stop("review must be TRUE or FALSE", call. = FALSE)
  }
  method <- match.arg(method)

  if (is.null(assay_name)) assay_name <- defaultAssay(x)
  data <- SummarizedExperiment::assay(x, assay_name)
  sr <- samplingRate(x)
  if (review && (method != "pan_tompkins" || !is.finite(sr) || sr < 50)) {
    stop("review requires pan_tompkins and a sampling rate of at least 50 Hz", call. = FALSE)
  }

  use_support <- !is.null(support_channel)
  consensus <- match.arg(support_mode) == "consensus"
  if (consensus && !use_support) {
    stop("Consensus requires a synchronized support_channel", call. = FALSE)
  }
  if (use_support) {
    if (method != "pan_tompkins" || !is.finite(sr) || sr <= 70) {
      stop("support_channel requires pan_tompkins and a sampling rate above 70 Hz",
           call. = FALSE)
    }
    if (ncol(data) < 2L) stop("support_channel requires at least two leads", call. = FALSE)
    ref <- .ecg_support_index(x, data, support_channel)
    reference <- .ecg_run_detector(data[, ref], sr, method, threshold_factor, refractory_ms, beta)
    separation <- max(1, ceiling(refractory_ms * sr / 1000))
    if (consensus) {
      excluded <- list()
      trusted <- NULL
      radius <- min(round(.08 * sr), floor((separation - 1) / 2))
    }
  }

  results <- list()
  for (ch in seq_len(ncol(data))) {
    sig <- data[, ch]
    refined <- if (use_support && ch == ref) reference else
      .ecg_run_detector(sig, sr, method, threshold_factor, refractory_ms, beta)
    if (use_support) {
      extra <- integer()
      eligible <- ch != ref && length(reference) >= 3L
      if (consensus && eligible) {
        matched <- sum(.ecg_near(refined, reference, radius))
        eligible <- matched >= 3L && 2 * matched > min(length(reference), length(refined))
      }
      if (eligible) {
        possible <- .ecg_detect_pan_tompkins(sig, sr, refractory_ms = refractory_ms,
                                             search = TRUE)
        possible <- .ecg_apply_refractory(possible, separation)
        extra <- .ecg_supported_peaks(refined, possible, reference, sr, separation)
        if (consensus) {
          current <- sort(c(refined, extra))
          more <- .ecg_recurring_misses(current, possible, reference, sr, separation, radius)
          drop <- .ecg_unconfirmed(refined, reference, sr, radius)
          if (length(more) || length(drop)) {
            # Reuse the reference detections across all targets in this assay.
            if (is.null(trusted)) {
              other <- .ecg_run_detector(data[, ref], sr, "elgendi", threshold_factor,
                                         refractory_ms, beta)
              n <- .ecg_match_beats(reference, other, round(.15 * sr))
              trusted <- n >= .8 * (length(reference) + length(other) - n)
            }
            if (trusted) {
              if (length(more)) {
                ok <- .ecg_local_agreement(more, reference, other, sr, radius)
                extra <- c(extra, more[ok])
              }
              if (length(drop)) {
                excluded[[length(excluded) + 1L]] <- data.frame(
                  channel = ch, sample = drop, time_sec = (drop - 1) / sr,
                  amplitude = sig[drop])
                refined <- refined[!refined %in% drop]
              }
            }
          }
        }
        if (length(extra)) refined <- sort(c(refined, extra))
      }
    }
    if (length(refined) > 0) {
      found <- data.frame(
        channel = rep(as.integer(ch), length(refined)),
        sample = refined,
        time_sec = (refined - 1) / sr,
        amplitude = sig[refined],
        stringsAsFactors = FALSE
      )
      if (review) {
        found$weak_follower <- seq_along(refined) %in% .ecg_weak_followers(sig, refined, sr)
        found$rapid_low_frequency <- .ecg_rapid_low_frequency(sig, refined, sr)
      }
      if (use_support) found$assisted <- refined %in% extra
      results[[length(results) + 1L]] <- found
    }
  }

  out <- if (length(results) > 0) {
    do.call(rbind, results)
  } else {
    empty <- data.frame(channel = integer(), sample = integer(),
                        time_sec = numeric(), amplitude = numeric())
    if (review) {
      empty$weak_follower <- logical()
      empty$rapid_low_frequency <- logical()
    }
    if (use_support) empty$assisted <- logical()
    empty
  }
  if (consensus) {
    attr(out, "excluded") <- if (length(excluded)) do.call(rbind, excluded) else
      out[FALSE, c("channel", "sample", "time_sec", "amplitude")]
  }
  out
}

# A name must identify a single column, even when labels and dimnames differ.
.ecg_support_index <- function(x, data, id) {
  if (length(id) == 1L && is.null(dim(id)) && !is.na(id)) {
    if (is.numeric(id) && is.finite(id) && id == floor(id) && id >= 1 && id <= ncol(data))
      return(as.integer(id))
    if (is.character(id) && nzchar(trimws(id))) {
      label <- SummarizedExperiment::colData(x)[["label"]]
      idx <- union(which(colnames(data) == id), which(as.character(label) == id))
      if (length(idx) == 1L) return(idx)
    }
  }
  stop("support_channel must be a valid index or a unique lead name", call. = FALSE)
}

# Keep target-lead peaks unchanged. A one-to-one match to consecutive
# reference beats is required within the same gap in the target detections.
.ecg_supported_peaks <- function(existing, possible, reference, sr, separation) {
  if (length(possible) < 3L || length(reference) < 3L) return(integer())
  radius <- min(round(.08 * sr), floor((separation - 1) / 2))
  gap <- findInterval(possible - separation, existing)
  free <- gap == findInterval(possible + separation - 1, existing)
  hit <- findInterval(possible + radius, reference)
  ok <- free & hit > 0L & reference[pmax(1L, hit)] >= possible - radius
  if (sum(ok) < 3L) return(integer())
  pos <- possible[ok]
  split <- diff(hit[ok]) != 1L | diff(gap[ok]) != 0L | diff(pos) > 2.5 * sr
  group <- cumsum(c(TRUE, split))
  pos[tabulate(group)[group] >= 3L]
}

# The interval is closed on both sides. All positions are integer samples.
.ecg_near <- function(x, peaks, radius) {
  findInterval(x + radius, peaks) > findInterval(x - radius - 1, peaks)
}

# Number of events in a closed ten-second window on either side.
.ecg_window_count <- function(x, peaks, sr) {
  findInterval(x + round(10 * sr), peaks) - findInterval(x - round(10 * sr) - 1, peaks)
}

# Require local agreement as well as a high whole-lead quality index.
# Count a pair only if both endpoints lie inside the same window.
.ecg_local_agreement <- function(x, reference, other, sr, radius) {
  a <- reference[.ecg_near(reference, other, radius)]
  b <- other[.ecg_near(other, reference, radius)]
  # Matching windows are narrower than half a refractory period, so
  # the two ordered subsets describe the same one-to-one matches.
  n <- findInterval(x + round(10 * sr), pmax(a, b)) -
    findInterval(x - round(10 * sr) - 1, pmin(a, b))
  total <- .ecg_window_count(x, reference, sr) + .ecg_window_count(x, other, sr)
  n > 0L & n >= .8 * (total - n)
}

# Repeated deficits can be separated by correctly detected larger complexes.
# Only consider target peaks from the second pass, before any exclusions.
.ecg_recurring_misses <- function(current, possible, reference, sr, separation, radius) {
  y <- possible[!.ecg_near(possible, current, separation - 1) &
                  .ecg_near(possible, reference, min(radius, round(.05 * sr)))]
  y <- y[y - reference[1L] >= sr & reference[length(reference)] - y >= sr]
  if (length(y) < 4L) return(integer())
  count <- function(peaks) .ecg_window_count(y, peaks, sr)
  a <- count(current)
  b <- count(reference)
  k <- count(y)
  z <- count(current[.ecg_near(current, reference, radius)])
  y[a >= 5L & k >= 4L & z >= .8 * a & z + k >= .8 * b]
}

# A target-only detection in an otherwise regular reference sequence.
.ecg_unconfirmed <- function(current, reference, sr, radius) {
  if (length(reference) < 6L ||
      2 * sum(.ecg_near(current, reference, min(radius, round(.04 * sr)))) <= length(reference))
    return(integer())
  x <- current[!.ecg_near(current, reference, round(.2 * sr))]
  left <- findInterval(x, reference)
  keep <- left >= 3L & left <= length(reference) - 3L
  if (!any(keep)) return(integer())
  rr <- diff(reference)
  regular <- vapply(left[keep], function(i) {
    local <- rr[(i - 2L):(i + 2L)]
    center <- stats::median(local)
    all(abs(local - center) <= .15 * center)
  }, logical(1))
  x[keep][regular]
}

# One-based sample positions on a single lead after refractory enforcement.
# Test only isolated followers. Require both weak slopes and a broader shape
# relative to the preceding peak, so a scaled copy alone cannot be rejected.
.ecg_weak_followers <- function(sig, peaks, sr) {
  n <- length(peaks)
  if (n < 3L) return(integer())
  width <- max(1L, round(0.075 * sr))
  gap <- diff(peaks)
  j <- seq.int(2L, n - 1L)
  j <- j[gap[j - 1L] <= 0.36 * sr & gap[j] >= 1.5 * gap[j - 1L] &
           peaks[j - 1L] > width & peaks[j + 1L] <= length(sig) - width]
  if (!length(j)) return(integer())
  needed <- unique(c(j - 1L, j, j + 1L))
  slopes <- ranges <- numeric(n)
  for (k in needed) {
    y <- sig[(peaks[k] - width):(peaks[k] + width)]
    slopes[k] <- max(abs(y[-1L] - y[-length(y)]))
    ranges[k] <- max(y) - min(y)
  }
  j <- j[slopes[j] > 0 & slopes[j] < pmin(slopes[j - 1L], slopes[j + 1L]) / 4]
  # Only use finite, non-flat windows to compare normalized slopes.
  j <- j[is.finite(ranges[j]) & is.finite(ranges[j - 1L]) & is.finite(slopes[j - 1L])]
  j[slopes[j] / ranges[j] < (2 / 3) * (slopes[j - 1L] / ranges[j - 1L])]
}

.ecg_rapid_low_frequency <- function(sig, peaks, sr) {
  n <- length(peaks)
  flag <- rep(FALSE, n)
  # Require two observed RR intervals on each side and a run of six candidates.
  if (n < 10L) return(flag)
  half <- round(sr)
  if (length(sig) < 2 * half + 1) return(flag)
  i <- seq.int(3L, n - 2L)
  i <- i[(peaks[i + 2L] - peaks[i - 2L]) < 4 * 0.4 * sr &
           peaks[i] > half & peaks[i] <= length(sig) - half]
  if (length(i) < 6L) return(flag)

  # With both endpoints included the spacing is sr / (2 * half + 1).
  # For a 360 Hz lead bins 5:11 and 5:49 span about 2.5–5.5 and 2.5–24.5 Hz.
  offset <- seq.int(-half, half)
  taper <- 0.5 + 0.5 * cos(pi * offset / half)
  for (j in i) {
    x <- sig[peaks[j] + offset]
    scale <- max(abs(x))
    if (scale == 0) next
    x <- x / scale
    spectrum <- stats::fft((x - mean(x)) * taper)
    power <- Mod(spectrum[6:50])^2
    total <- sum(power)
    flag[j] <- total > 0 && sum(power[1:7]) > 0.8 * total
  }
  runs <- rle(flag)
  rep(runs$values & runs$lengths >= 6L, runs$lengths)
}

# Dispatch a single-channel signal to the requested detector; returns refined
# R-peak sample indices (integer vector).
.ecg_run_detector <- function(sig, sr, method, threshold_factor = 0.6,
                              refractory_ms = 200, beta = 0.08) {
  if (!is.finite(sr) || sr <= 0) stop("A positive sampling rate is required", call. = FALSE)
  if (!is.numeric(refractory_ms) || length(refractory_ms) != 1L ||
      !is.finite(refractory_ms) || refractory_ms < 0) {
    stop("refractory_ms must be a finite nonnegative number", call. = FALSE)
  }
  if (any(!is.finite(sig))) stop("ECG samples must be finite", call. = FALSE)
  refined <- switch(method,
    pan_tompkins = .ecg_detect_pan_tompkins(sig, sr, threshold_factor, refractory_ms),
    hamilton     = .ecg_detect_hamilton(sig, sr, refractory_ms),
    elgendi      = .ecg_detect_elgendi(sig, sr, beta, refractory_ms),
    christov     = .ecg_detect_christov(sig, sr, refractory_ms),
    stop("unknown detector method: ", method)
  )
  # Snapping can move adjacent feature peaks closer together. Apply the
  # requested minimum to the actual returned samples, rounding up as needed.
  .ecg_apply_refractory(refined, max(1, ceiling(refractory_ms * sr / 1000)))
}

# Locate the QRS on the original lead. Use a backward-biased search for
# detectors that have not already compensated for the feature stream's lag.
#
# Decide polarity per candidate on the original lead. This also handles a
# negative complex among positive beats. A moderately deep S following a
# positive R does not by itself switch the fiducial to that S trough.
.ecg_refine_peaks <- function(sig, peak_indices, sr, centered = FALSE,
                              energy = NULL) {
  if (length(peak_indices) == 0) return(integer(0))
  n_time <- length(sig)
  if (centered) {
    back <- fwd <- max(1L, as.integer(round(0.1 * sr)))
  } else {
    back <- max(1L, as.integer(round(0.22 * sr)))
    fwd  <- max(1L, as.integer(round(0.06 * sr)))
  }
  lo <- pmax(1L, peak_indices - back)
  hi <- pmin(n_time, peak_indices + fwd)
  # A local baseline tracks drift without using the extrema of the QRS itself.
  base <- if (centered) sig[lo] / 2 + sig[hi] / 2 else
    rep.int(stats::median(sig), length(peak_indices))
  refined <- integer(length(peak_indices))
  for (j in seq_along(peak_indices)) {
    seg <- sig[lo[j]:hi[j]]
    pos <- which.max(seg)
    neg <- which.min(seg)
    inverted <- seg[pos] - base[j] < 0.5 * abs(seg[neg] - base[j])
    refined[j] <- lo[j] + (if (inverted) neg else pos) - 1L
  }
  # A prominent P wave can otherwise displace a stronger QRS when the
  # final refractory rule keeps the earlier peak. Require a short, isolated
  # pair with two observed long flanking gaps, preserving sustained fast runs.
  if (!is.null(energy) && length(refined) >= 4L) {
    rr <- diff(refined)
    i <- seq.int(2L, length(rr) - 1L)
    short <- rr[i] > 0 & rr[i] < .25 * sr
    isolated <- pmin(rr[i - 1L], rr[i + 1L]) >= 3 * rr[i]
    weak <- energy[i] < .5 * energy[i + 1L]
    drop <- i[short & isolated & weak]
    if (length(drop)) refined <- refined[-drop]
  }
  sort(unique(refined))
}

# Keep peaks in ascending order with a minimum separation (drop the later of
# any pair closer than refractory_samples).
.ecg_apply_refractory <- function(peaks, refractory_samples) {
  peaks <- sort(unique(peaks))
  if (length(peaks) <= 1) return(peaks)
  if (all(diff(peaks) >= refractory_samples)) return(peaks)
  keep <- logical(length(peaks))
  last <- -Inf
  for (i in seq_along(peaks)) {
    if (peaks[i] - last >= refractory_samples) {
      keep[i] <- TRUE
      last <- peaks[i]
    }
  }
  peaks[keep]
}

# --- Pan-Tompkins variant: derivative-square-integrate + RMS threshold ---
.ecg_detect_pan_tompkins <- function(sig, sr, threshold_factor = 0.6,
                                     refractory_ms = 200, search = FALSE) {
  refractory_samples <- max(1L, as.integer(round(refractory_ms / 1000 * sr)))
  int_window <- max(1L, as.integer(round(0.150 * sr)))
  if (length(sig) < 3L) return(integer(0))
  # Difference and FIR commute. Padding the derivative with zeros extends
  # the lead at its endpoint values and avoids a step from an arbitrary DC
  # offset when the FIR starts up. Include the tail of the last complex.
  order <- 65L
  pad <- order + int_window
  # FIR delay + moving average delay - half a sample for the forward difference.
  delay <- (order - 1L) %/% 2L + (int_window - 2L) %/% 2L
  dsig <- .fir_bandpass(c(numeric(pad), diff(as.numeric(sig)), numeric(delay + 1L)),
                        sr, low = 5, high = if (search) 35 else 15, order = order)
  int_sig <- as.numeric(stats::filter(dsig^2, rep(1 / int_window, int_window),
                                      sides = 1))[pad + delay + seq_along(sig)]

  local_max_idx <- .find_local_maxima(int_sig, refractory_samples)
  if (length(local_max_idx) == 0) return(integer(0))

  # Track signal and noise in amplitude units. Squared energies otherwise
  # allow an isolated large beat to mask several smaller complexes.
  init_max <- sqrt(max(int_sig[seq_len(min(length(int_sig),
                                           2L * as.integer(round(sr))))]))
  signal_peak <- 0.5 * init_max
  noise_peak <- 0.1 * init_max
  alpha <- 0.125
  peak_indices <- integer(length(local_max_idx))
  count <- 0L
  last_peak_sample <- -refractory_samples
  divisor <- if (search) 5 else 3
  for (idx in local_max_idx) {
    if ((idx - last_peak_sample) < refractory_samples) next
    threshold1 <- noise_peak + (signal_peak - noise_peak) / divisor
    val <- sqrt(int_sig[idx])
    if (val > threshold1) {
      count <- count + 1L
      peak_indices[count] <- idx
      last_peak_sample <- idx
      signal_peak <- alpha * val + (1 - alpha) * signal_peak
    } else {
      # Only the supported search can relax after a large transient.
      if (search && idx - last_peak_sample > 2.5 * sr) {
        signal_peak <- alpha * noise_peak + (1 - alpha) * signal_peak
      }
      noise_peak <- alpha * val + (1 - alpha) * noise_peak
    }
  }
  k <- peak_indices[seq_len(count)]
  .ecg_refine_peaks(sig, k, sr, centered = TRUE, energy = int_sig[k])
}

# --- Hamilton (2002): rectified derivative, 80 ms integration, running mean-8 ---
.ecg_detect_hamilton <- function(sig, sr, refractory_ms = 200) {
  refractory_samples <- max(1L, as.integer(round(refractory_ms / 1000 * sr)))
  int_window <- max(1L, as.integer(round(0.080 * sr)))
  orig_sig <- sig
  if (abs(min(sig)) > abs(max(sig))) sig <- -sig

  bp_sig <- .fir_bandpass(sig, sr, low = 8, high = 16, order = 65)
  rect <- abs(c(diff(bp_sig), 0))                 # rectify (not square)
  int_sig <- as.numeric(stats::filter(rect, rep(1 / int_window, int_window),
                                      sides = 1))
  int_sig[is.na(int_sig)] <- 0

  local_max_idx <- .find_local_maxima(int_sig, refractory_samples)
  if (length(local_max_idx) == 0) return(integer(0))

  init_max <- max(int_sig[seq_len(min(length(int_sig),
                                      2L * as.integer(round(sr))))])
  qrs_buf <- rep(0.5 * init_max, 8L)
  noise_buf <- rep(0.1 * init_max, 8L)
  qrs_mean <- mean(qrs_buf); noise_mean <- mean(noise_buf)
  tf <- 0.3125                                     # Hamilton detection fraction
  peaks <- integer(0); last <- -refractory_samples
  for (idx in local_max_idx) {
    val <- int_sig[idx]
    dt <- noise_mean + tf * (qrs_mean - noise_mean)
    if (val > dt && (idx - last) >= refractory_samples) {
      peaks <- c(peaks, idx); last <- idx
      qrs_buf <- c(qrs_buf[-1L], val); qrs_mean <- mean(qrs_buf)
    } else {
      noise_buf <- c(noise_buf[-1L], val); noise_mean <- mean(noise_buf)
    }
  }
  .ecg_refine_peaks(orig_sig, peaks, sr)
}

# --- Elgendi (2013): two moving averages with an event-block threshold ---
.ecg_detect_elgendi <- function(sig, sr, beta = 0.08, refractory_ms = 200) {
  refractory_samples <- max(1L, as.integer(round(refractory_ms / 1000 * sr)))
  orig_sig <- sig
  if (abs(min(sig)) > abs(max(sig))) sig <- -sig

  bp_sig <- .fir_bandpass(sig, sr, low = 8, high = 20, order = 65)
  y <- bp_sig^2
  w1 <- max(1L, as.integer(round(0.097 * sr)))    # QRS window
  w2 <- max(1L, as.integer(round(0.611 * sr)))    # beat window
  ma_qrs <- as.numeric(stats::filter(y, rep(1 / w1, w1), sides = 2))
  ma_beat <- as.numeric(stats::filter(y, rep(1 / w2, w2), sides = 2))
  ma_qrs[is.na(ma_qrs)] <- 0
  ma_beat[is.na(ma_beat)] <- 0

  thr1 <- ma_beat + beta * mean(y)
  blocks <- ma_qrs > thr1
  r <- rle(blocks)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1L

  peaks <- integer(0)
  for (k in seq_along(r$values)) {
    if (isTRUE(r$values[k]) && r$lengths[k] >= w1) {  # accept wide blocks only
      lo <- starts[k]; hi <- ends[k]
      peaks <- c(peaks, lo + which.max(ma_qrs[lo:hi]) - 1L)   # feature peak
    }
  }
  peaks <- .ecg_apply_refractory(peaks, refractory_samples)
  .ecg_refine_peaks(orig_sig, peaks, sr)   # align to raw R-peak like the others
}

# --- Christov (2004): steep-slope adaptive M-threshold with decay ---
# Implements the dominant M (steep-slope) term of Christov's combined adaptive
# threshold with its 200 ms -> 1200 ms decay; the slower baseline (F) and rate
# (R) terms are omitted, which is sufficient for clean-signal detection.
.ecg_detect_christov <- function(sig, sr, refractory_ms = 200) {
  refractory_samples <- max(1L, as.integer(round(refractory_ms / 1000 * sr)))
  orig_sig <- sig
  if (abs(min(sig)) > abs(max(sig))) sig <- -sig

  bp_sig <- .fir_bandpass(sig, sr, low = 9, high = 30, order = 65)
  dY <- abs(c(diff(bp_sig), 0))
  g <- max(1L, as.integer(round(0.030 * sr)))     # 30 ms smoother
  y <- as.numeric(stats::filter(dY, rep(1 / g, g), sides = 1))
  y[is.na(y)] <- 0

  init_win <- min(length(y), as.integer(round(5 * sr)))
  m <- 0.6 * max(y[seq_len(init_win)])
  cand <- .find_local_maxima(y, refractory_samples)
  if (length(cand) == 0) return(integer(0))

  peaks <- integer(0); last <- -refractory_samples
  for (idx in cand) {
    dt <- (idx - last) / sr
    if (dt <= 0.200) next                          # absolute refractory
    m_th <- if (dt <= 1.200) m * (1 - 0.4 * (dt - 0.200) / 1.000) else 0.6 * m
    if (y[idx] > m_th) {
      peaks <- c(peaks, idx); last <- idx
      m <- 0.6 * m + 0.4 * (0.6 * y[idx])          # EMA update of M
    }
  }
  .ecg_refine_peaks(orig_sig, peaks, sr)
}


#' Find local maxima in a signal with minimum separation
#' @keywords internal
.find_local_maxima <- function(sig, min_distance) {
  n <- length(sig)
  if (n < 3) return(integer(0))

  # Keep the first point of a flat top. Endpoints are not candidates.
  rising <- c(FALSE, diff(sig) > 0)
  maxima <- which(rising & sig > 0 & c(!rising[-1L], FALSE))
  if (length(maxima) <= 1L || min_distance <= 1) return(maxima)

  # Visit taller peaks first (earlier sample wins ties). Mark the excluded
  # samples once per accepted peak instead of scanning every preceding peak.
  radius <- ceiling(min_distance) - 1L
  blocked <- logical(n)
  keep <- logical(length(maxima))
  for (i in order(sig[maxima], decreasing = TRUE)) {
    k <- maxima[i]
    if (blocked[k]) next
    keep[i] <- TRUE
    blocked[seq.int(max(1, k - radius), min(n, k + radius))] <- TRUE
  }
  maxima[keep]
}


#' Compute RR Intervals from Detected R-Peaks
#'
#' Calculates the time intervals between consecutive R-peaks for each channel.
#' The resulting RR interval series is the standard input for all HRV analysis
#' functions in this package.
#'
#' Optional timing support estimates interval endpoints on the target
#' waveform, without adding, deleting or editing detected peaks. It is
#' intended for offline review of intermittent timing errors. The support
#' lead must share the same sample clock and be reliable. Lead differences
#' can be genuine. An adjusted endpoint may be less accurate, particularly
#' with artifacts, clock drift or changes in morphology. Inspect adjusted
#' intervals and compare with the original measurements.
#'
#' Peaks on two leads are paired when mutually nearest within 150 ms. At
#' least three pairs and more than half of each lead must agree within
#' 25 ms. At least three pairs and at least two percent of pairs must
#' deviate by more than 50 ms from the median signed lag. This avoids
#' adjusting a consistent inter-lead offset.
#'
#' Deflection is measured relative to the mean of samples 50 ms on either
#' side, scaled by the median flank variation across all beats. Flank
#' variation averages the two absolute changes between 100 and 150 ms on
#' either side. Median contrast on the support lead must reach four and
#' at least twice that of the target lead. The individual support peak must
#' reach two and exceed the target contrast. Its neighbouring RR intervals
#' normally differ by at most 20 percent of the shorter interval.
#'
#' Below 200 Hz a sample spans more than 5 ms. If the median lag is zero
#' and fewer than two thirds of pairs agree within one sample, timing is
#' treated as dispersed. Otherwise, for target contrast below eight, the
#' longer neighbouring interval may be up to twice the shorter and at most
#' 1.2 seconds when the support correlation is at least 0.95 and both the
#' absolute lag and its deviation from the median exceed 50 ms.
#'
#' At these rates a changed interval between consecutive pairs must gain
#' at least two samples, with one exception. Outside dispersed timing,
#' two adjacent moves may change their shared interval by a single
#' sample toward the support interval without reaching or crossing it.
#' Dispersed timing normally requires a gain of 40 ms, or 60 ms if
#' either support correlation is below 0.9. For an isolated move with
#' support correlation at least 0.9, two samples suffice if target
#' correlation rises by at least 0.3 to at least 0.95 (0.6 when support
#' contrast is at least 1.5 times the original target contrast).
#' The same contrast advantage and a consecutive pair with both support
#' correlations at least 0.9 can outweigh a duplicate or distant match
#' on the opposite side of a short interval. An unpaired or
#' weakly supported beat (correlation below 0.8) retains its original
#' location when its target correlation reaches 0.75. The review also
#' checks short intervals, neighbours near the 175 ms boundary and
#' ambiguous matches around gaps. It repeats after each set of reversals.
#'
#' When both the absolute lag and deviation from median lag exceed 25 ms,
#' the target is searched within 25 ms of the support peak. Of the local
#' extrema respecting minimum spacing, the one farthest from the mean of
#' the two samples immediately outside this window is used. Earlier samples
#' win ties. Both endpoints of conflicting simultaneous moves revert to the
#' original samples. Time windows are rounded to the nearest sample.
#'
#' A stable lag near the edge of that window can bias the search toward
#' the wrong deflection. When the absolute median lag is at least 20 ms
#' and its median absolute deviation is at most 5 ms, check whether the
#' delay repeatedly increases in the same direction. If at least three
#' pairs and at least two percent of pairs extend the median delay by
#' more than 50 ms, prefer the extremum nearest that lag within 10 ms.
#' The search window does not expand.
#' If no such extremum exists, the strongest one can be considered only
#' for an original lag more than 40 ms from the median.
#'
#' In this case the proposed location must also match the target template
#' (absolute correlation at least 0.6) for a move of at most 30 ms, a
#' residual lag more than 10 ms from the median, or support correlation
#' below 0.9. The same check applies if the change increases disagreement
#' with consecutive support beats beside an unpaired neighbour within
#' 200 ms. Intervals sharing a reverted endpoint are checked again.
#'
#' Support beats are compared with a median template using nine evenly
#' spaced samples from 50 ms before to 50 ms after each peak. The template
#' is the pointwise median after centering each window. A move requires an
#' absolute correlation of at least 0.6 with this template.
#'
#' For consecutive pairs matched on both leads, changing an interval
#' requires reliable support at both ends and a reduction in absolute
#' disagreement with the support interval of at least 5 ms (rounded to
#' samples, minimum one). When two adjacent moves fail this check in
#' isolation, alternative target extrema are compared for the closest
#' interval. Conflicting moves are discarded until all checks hold.
#' Intervals lacking consecutive matches cannot be checked this way.
#'
#' A final review compares the two adjacent support complexes at nine
#' evenly spaced points within 100 ms either side of each beat. If the
#' absolute correlation is below 0.65, a moved beat with support template
#' correlation below 0.9 must match the original target template at its
#' proposed location (absolute correlation at least 0.6).
#'
#' When target contrast has a median of at least eight and the median
#' support contrast is less than three times as large, interval changes
#' must reduce disagreement by 40 ms or more, or bring a discrepancy
#' greater than 25 ms within 25 ms with adjacent support correlation of
#' at least 0.9. These are empirical safeguards for offline review.
#'
#' If rounding permits an improvement below 5 ms, it cannot reverse
#' the sign of the interval discrepancy. An exact tie with the support
#' interval then requires both endpoints at the median inter-lead lag.
#'
#' In leads with median absolute lag deviation no greater than 5 ms, a
#' mutually nearest beat just outside 150 ms (up to one extra 25 ms
#' search window) can be reconsidered between two consecutive matched
#' neighbours. All three support beats must correlate with their template
#' at 0.9 or above in absolute value. The target extremum must fit its
#' own template (at least 0.6), agree with the median lag within 5 ms,
#' move by at most 175 ms, and improve agreement on both sides by at
#' least 5 ms compared with both the original and already reviewed times.
#' For comparably strong leads the required improvement is 40 ms.
#' Lag and movement limits are applied before ranking these extrema.
#'
#' When the nearest support sequence skips a beat, a proposed change
#' beside that gap with support correlation below 0.9 also needs target
#' correlation of at least 0.6. With comparably strong leads, a mutually
#' nearest neighbour outside the usual window but within 200 ms may
#' veto a one-sided change. Its target contrast must reach both the
#' median and the other endpoint's contrast. If the support beats are
#' consecutive and the interval disagreement would increase, the
#' change is discarded. This check never extends the movement limit.
#'
#' @param x A PhysioExperiment object.
#' @param peaks A data.frame of detected peaks as returned by
#'   \code{\link{ecgDetectRpeaks}}, with columns \code{channel},
#'   \code{sample}, and \code{time_sec}.
#' @param support_channel Optional one-based index or unique name of a
#'   synchronized lead in the same assay. Supply peaks from both leads.
#'   Requires a sampling rate above 70 Hz. The support lead is unchanged.
#'   By default, use the original peak positions on every lead.
#' @param assay_name Name of the waveform assay for timing support. Use
#'   the same assay as for peak detection. Defaults to the default assay.
#' @param refractory_ms Minimum spacing for proposed endpoint changes, in
#'   milliseconds, rounded up to whole samples. Use the detection setting.
#'   Existing shorter intervals are never removed.
#' @return A data.frame with one row per consecutive beat pair and the
#'   following columns:
#'   \describe{
#'     \item{channel}{Integer channel index (1-based).}
#'     \item{rr_ms}{RR interval in milliseconds (time between successive
#'       R-peaks).}
#'     \item{time_sec}{Time of the first beat in each pair (seconds from
#'       signal onset).}
#'   }
#'   Returns a zero-row data.frame with the same column structure if fewer
#'   than two peaks are available. With timing support, the extra columns
#'   \code{start_sample} and \code{end_sample} are the estimated one-based
#'   endpoints used for \code{time_sec} and \code{rr_ms}. The column
#'   \code{raw_rr_ms} retains the original interval. The logical column
#'   \code{adjusted} marks a change to either endpoint. Without sufficient
#'   evidence for a move, the original endpoints are retained.
#'
#' @references Pan, J. & Tompkins, W.J. (1985). "A real-time QRS detection
#'   algorithm." \emph{IEEE Transactions on Biomedical Engineering}, 32(3),
#'   230--236. \doi{10.1109/TBME.1985.325532}
#'
#' @seealso \code{\link{ecgDetectRpeaks}} for R-peak detection,
#'   \code{\link{ecgHRVtime}} for time-domain HRV metrics,
#'   \code{\link{ecgHRVfreq}} for frequency-domain HRV analysis,
#'   \code{\link{ecgQualityCheck}} for ectopic beat detection.
#'
#' @export
#' @examples
#' set.seed(1)
#' pe <- make_ecg(n_time = 5000, sr = 500, heart_rate = 60)
#' peaks <- ecgDetectRpeaks(pe)
#' rr <- ecgRRintervals(pe, peaks)
#' head(rr)
#' two <- make_ecg(n_time = 5000, n_channels = 2, sr = 500)
#' detected <- ecgDetectRpeaks(two, support_channel = 1L, support_mode = "consensus")
#' timed <- ecgRRintervals(two, detected, support_channel = 1L)
#' head(timed[timed$adjusted, ])
ecgRRintervals <- function(x, peaks, support_channel = NULL, assay_name = NULL,
                           refractory_ms = 200) {
  stopifnot(inherits(x, "PhysioExperiment"))
  stopifnot(is.data.frame(peaks))
  stopifnot(all(c("channel", "sample", "time_sec") %in% names(peaks)))

  sr <- samplingRate(x)
  channels <- unique(peaks$channel)
  align <- !is.null(support_channel)
  if (align) {
    if (!is.finite(sr) || sr <= 70)
      stop("RR timing support requires a sampling rate above 70 Hz", call. = FALSE)
    if (!is.numeric(refractory_ms) || length(refractory_ms) != 1L ||
        !is.finite(refractory_ms) || refractory_ms < 0)
      stop("refractory_ms must be a finite nonnegative number", call. = FALSE)
    if (is.null(assay_name)) assay_name <- defaultAssay(x)
    data <- SummarizedExperiment::assay(x, assay_name, withDimnames = FALSE)
    if (ncol(data) < 2L) stop("support_channel requires at least two leads", call. = FALSE)
    # Numeric IDs only need the assay dimensions. Lead names can be
    # assigned on the containing experiment rather than on its assay.
    ref <- .ecg_support_index(x, if (is.numeric(support_channel)) data else x, support_channel)
    valid <- function(idx, limit) {
      is.numeric(idx) && all(is.finite(idx) & idx == floor(idx) & idx >= 1 & idx <= limit)
    }
    if (!valid(peaks$channel, ncol(data)) || !valid(peaks$sample, nrow(data)) ||
        !is.numeric(peaks$time_sec) || any(!is.finite(peaks$time_sec)) ||
        any(abs(peaks$time_sec * sr - (peaks$sample - 1)) > 1e-6)) {
      stop("Expected unique in-range peaks with times matching the assay", call. = FALSE)
    }
    # Sort each lead once. After sorting, an adjacent duplicate is the
    # only possible violation of strict ordering on that lead.
    ordered <- lapply(channels, function(ch) {
      samples <- sort(peaks$sample[peaks$channel == ch])
      if (is.unsorted(samples, strictly = TRUE))
        stop("Expected unique in-range peaks with times matching the assay", call. = FALSE)
      samples
    })
    ref_index <- match(ref, channels)
    anchor <- if (is.na(ref_index)) integer() else as.integer(ordered[[ref_index]])
    if (length(anchor) >= 3L) {
      n <- nrow(data)
      # A finite sum certifies all samples without lead-sized copies.
      # If it overflows or a sample is missing, check only the leads in use.
      direct <- is.matrix(data) && !is.object(data) && is.numeric(data) &&
        ncol(data) == length(channels) && is.finite(sum(data))
      support <- .ecg_rr_lead(data, ref, direct)
      quality <- .ecg_rr_contrast(support, anchor, sr, n)
      # Compute the template once, and only if a timing change is proposed.
      delayedAssign("shape", .ecg_rr_similarity(support, anchor, sr, n))
    }
    separation <- max(1, ceiling(refractory_ms * sr / 1000))
  }
  results <- list()

  for (ch in channels) {
    if (align) {
      raw <- ordered[[match(ch, channels)]]
      if (length(raw) < 2L) next
      at <- raw
      if (ch != ref && length(anchor) >= 3L) {
        at <- .ecg_rr_positions(.ecg_rr_lead(data, ch, direct), as.integer(raw),
                                anchor, quality, sr, separation, n, shape, support)
      }
      start <- (at[-length(at)] - 1) / sr
    } else {
      ch_peaks <- peaks[peaks$channel == ch, ]
      ch_peaks <- ch_peaks[order(ch_peaks$sample), ]
      if (nrow(ch_peaks) < 2) next
      at <- ch_peaks$sample
      start <- ch_peaks$time_sec[-length(at)]
    }
    rr <- data.frame(
      channel = rep(as.integer(ch), length(at) - 1L),
      rr_ms = diff(at) / sr * 1000,
      time_sec = start,
      stringsAsFactors = FALSE
    )
    if (align) {
      rr$start_sample <- at[-length(at)]
      rr$end_sample <- at[-1L]
      rr$raw_rr_ms <- diff(raw) / sr * 1000
      moved <- at != raw
      rr$adjusted <- moved[-length(at)] | moved[-1L]
    }
    results[[length(results) + 1L]] <- rr
  }

  if (length(results)) return(do.call(rbind, results))
  empty <- data.frame(channel = integer(), rr_ms = numeric(), time_sec = numeric())
  if (align) {
    empty$start_sample <- integer()
    empty$end_sample <- integer()
    empty$raw_rr_ms <- numeric()
    empty$adjusted <- logical()
  }
  empty
}

# Gather only requested samples from a dense assay. Other backends
# keep their native column extraction and per-lead validation.
.ecg_rr_lead <- function(data, ch, direct) {
  if (direct) {
    if (ch == 1L) return(function(k) data[k])
    base <- (ch - 1) * nrow(data)
    if (length(data) <= .Machine$integer.max) base <- as.integer(base)
    return(function(k) data[base + k])
  }
  sig <- data[, ch]
  if (any(!is.finite(sig))) stop("ECG samples must be finite", call. = FALSE)
  function(k) sig[k]
}

# Normalize the central deflection by typical changes on the two flanks.
# The score is independent of baseline, polarity and amplitude units.
.ecg_rr_contrast <- function(sig, at, sr, n) {
  span <- round(150 * sr / 1000)
  inside <- at[1L] > span && at[length(at)] <= n - span && n <= .Machine$integer.max
  offset <- function(ms) {
    k <- round(ms * sr / 1000)
    if (inside) sig(at + as.integer(k)) else sig(pmax.int(1, pmin.int(n, at + k)))
  }
  central <- abs(sig(at) - (offset(-50) / 2 + offset(50) / 2))
  flank <- (abs(offset(-150) - offset(-100)) + abs(offset(150) - offset(100))) / 2
  scale <- max(stats::median(flank), sqrt(.Machine$double.eps) * max(central))
  if (scale == 0) return(numeric(length(at)))
  central / scale
}

# Inputs are ordered and nonempty. Ties go to the earlier sample.
.ecg_rr_nearest <- function(x, y) {
  i <- findInterval(x, y)
  left <- pmax.int(1L, i)
  right <- pmin.int(length(y), i + 1L)
  use_right <- abs(x - y[left]) > abs(y[right] - x)
  left[use_right] <- right[use_right]
  left
}

# Estimate interval endpoints only. Never add, discard or reorder detections.
.ecg_rr_positions <- function(sig, at, ref, quality, sr, separation, n, shape, support) {
  width <- round(.025 * sr)
  j <- .ecg_rr_nearest(at, ref)
  anchor <- ref[j]
  lag <- at - anchor
  abs_lag <- abs(lag)
  mutual <- .ecg_rr_nearest(ref, at)[j] == seq_along(at)
  paired <- mutual & abs_lag <= round(.15 * sr)
  close <- sum(paired & abs_lag <= width)
  if (close < 3L || 2 * close <= max(length(at), length(ref))) return(at)
  typical <- stats::median(lag[paired])
  offset <- abs(lag - typical)
  outlier <- paired & offset > round(.05 * sr)
  count <- sum(paired)
  minimum <- max(3, .02 * count)
  if (sum(outlier) < minimum) return(at)
  score <- .ecg_rr_contrast(sig, at, sr, n)
  support_level <- stats::median(quality)
  target_level <- stats::median(score)
  if (support_level < max(4, 2 * target_level)) return(at)
  # Near the search limit, the strongest extremum can be on the wrong
  # side of an otherwise consistent delay between the two leads.
  stable <- abs(typical) >= .020 * sr && sum(sign(lag[outlier]) == sign(typical)) >= minimum &&
    stats::median(offset[paired]) <= .005 * sr
  rr <- diff(ref)
  before <- c(0, rr)[j]
  after <- c(rr, 0)[j]
  # An isolated near miss is never used to qualify the lead or change
  # the original matching. Its two neighbours must already be paired.
  boundary <- mutual & !paired & abs_lag <= round(.15 * sr) + width
  if (any(boundary)) {
    adjacent <- diff(j) == 1L
    boundary <- boundary & c(FALSE, adjacent & paired[-length(at)]) &
      c(adjacent & paired[-1L], FALSE)
    if (any(boundary) && !stable && stats::median(offset[paired]) > .005 * sr) boundary[] <- FALSE
  }
  # Below 200 Hz a whole sample exceeds the usual 5 ms margin.
  # A zero median alone is poor evidence of synchrony when fewer than
  # two thirds of the pairs are within one sample of each other.
  coarse <- .005 * sr < 1
  dispersed <- coarse && typical == 0 && 3 * sum(paired & offset <= 1) < 2 * count
  longest <- pmax.int(before, after)
  shortest <- pmin.int(before, after)
  eligible <- longest <= 1.2 * shortest
  if (coarse && !dispersed && target_level < 8) {
    # Admit irregular timing only for a clear outlier on a weak lead.
    # Require an excellent support waveform and two bounded intervals.
    eligible <- eligible | (outlier & shape[j] >= .95 & abs_lag > round(.05 * sr) &
                              longest <= 1.2 * sr & longest <= 2 * shortest)
  }
  contrast <- quality[j]
  use <- (paired | boundary) & abs_lag > width & offset > width &
    contrast >= 2 & contrast > score & eligible
  ids <- which(use & anchor - width > 1 & anchor + width < n)
  if (!length(ids)) return(at)
  pos <- at
  # Only neighbouring moves can need alternative extrema.
  adjacent <- diff(ids) == 1L
  alternatives <- c(adjacent, FALSE) | c(FALSE, adjacent)
  options <- if (any(adjacent)) vector("list", length(at)) else NULL
  # Evaluate the short target windows in bounded batches. Each column is
  # one offset from the paired support beat, in chronological order.
  span <- seq.int(-width, width)
  batch <- max(1L, floor(65536 / length(span)))
  for (start in seq.int(1L, length(ids), by = batch)) {
    rows <- start:min(length(ids), start + batch - 1L)
    i <- ids[rows]
    center <- anchor[i]
    k <- outer(center, span, "+")
    window <- matrix(sig(c(center - width - 1, k, center + width + 1)), nrow = length(i))
    last <- ncol(window)
    base <- window[, 1L] / 2 + window[, last] / 2
    v <- window[, 2L:(last - 1L), drop = FALSE]
    left <- window[, 1L:(last - 2L), drop = FALSE]
    right <- window[, 3L:last, drop = FALSE]
    lower <- at[pmax.int(1L, i - 1L)] + separation
    lower[i == 1L] <- -Inf
    upper <- at[pmin.int(length(at), i + 1L)] - separation
    upper[i == length(at)] <- Inf
    # Rank only eligible extrema for a near miss. A stronger deflection
    # outside the admissible lag must not mask a usable candidate.
    near <- which(boundary[i])
    if (length(near)) {
      expected <- center[near] + typical
      lower[near] <- pmax.int(lower[near], expected - .005 * sr, at[i[near]] - .175 * sr)
      upper[near] <- pmin.int(upper[near], expected + .005 * sr, at[i[near]] + .175 * sr)
    }
    extreme <- ((v >= left & v >= right) | (v <= left & v <= right)) &
      (v != left | v != right) & k >= lower & k <= upper
    if (!any(extreme)) next
    strength <- abs(v - base)
    if (stable) {
      distance <- abs(k - center - typical)
      near_lag <- extreme & distance <= .010 * sr & abs(k - at[i]) <= .175 * sr
      fallback <- !boundary[i] & offset[i] > .040 * sr & rowSums(near_lag) == 0L
      extreme <- near_lag | (fallback & extreme)
      strength[near_lag] <- -distance[near_lag]
      if (!any(extreme)) next
    }
    strength[!extreme] <- -Inf
    best <- max.col(strength, ties.method = "first")
    keep <- which(rowSums(extreme) > 0)
    pos[i[keep]] <- center[keep] + span[best[keep]]
    if (!is.null(options)) {
      take <- alternatives[rows] & !boundary[i]
      if (any(take[keep])) {
        extra_choices <- extreme & take
        # Preserve row order and support pairs spanning two batches.
        row_id <- which(extra_choices, arr.ind = TRUE)[, 1L]
        destinations <- keep[take[keep]]
        options[i[destinations]] <- split(k[extra_choices], row_id)
      }
    }
  }
  extra <- which(boundary & pos != at)
  if (length(extra)) {
    candidate <- pos[extra]
    pos[extra] <- at[extra]
  }
  # Each proposed move already respects both original neighbours.
  # Revert both ends of a conflict between simultaneous moves.
  conflict <- diff(pos) < separation
  revert <- c(FALSE, conflict) | c(conflict, FALSE)
  pos[revert] <- at[revert]
  if (!length(extra) && all(pos == at)) return(at)
  similarity <- shape[j]
  pos <- .ecg_rr_guard(at, pos, anchor, paired, j, similarity >= .6, sr, separation, options)
  strong <- target_level >= 8 && support_level < 3 * target_level
  if (strong) {
    pos <- .ecg_rr_one_sided(at, pos, lag, paired, mutual, j, score, target_level, sr)
  }
  # Both reviews use the same target template. Compute it only if a
  # proposed location reaches the waveform check, and at most once.
  delayedAssign("target_template", .ecg_rr_template(.ecg_rr_windows(sig, at, sr, n, 50)))
  if (stable && any(pos != at)) {
    check <- .ecg_rr_lag_checks(at, pos, lag, paired, j, similarity, typical, sr)
    if (length(check)) {
      reject <- check[!.ecg_rr_shape(sig, at, sr, n, pos[check], target_template)]
      if (length(reject)) {
        pos[reject] <- at[reject]
        pos <- .ecg_rr_guard(at, pos, anchor, paired, j, similarity >= .6, sr, separation, options)
      }
    }
  }
  uncertain <- pos != at & similarity < .9
  if (strong || any(uncertain) || round(.005 * sr) < .005 * sr) {
    pos <- .ecg_rr_review(at, pos, anchor, paired, j, sr, n, sig, support,
                          uncertain, strong, typical, target_template)
  }
  if (length(extra)) {
    pos <- .ecg_rr_boundary(at, pos, anchor, extra, candidate, similarity, sr, n, sig,
                             typical, separation, strong, target_template)
  }
  if (!coarse || !any(pos != at)) return(pos)
  .ecg_rr_coarse(at, pos, lag, paired, j, similarity, sr, n, sig, typical,
                 dispersed, target_template, contrast >= 1.5 * score)
}

# At coarse resolution protect a convincing original complex when its
# anchor is uncertain. An unpaired neighbour can veto, never enable, a
# move. Keep both the detection set and all support assignments fixed.
.ecg_rr_coarse <- function(at, pos, lag, paired, j, similarity, sr, n, sig,
                           typical, dispersed, template = NULL,
                           clear = rep(FALSE, length(at))) {
  check <- which(pos != at & (similarity < .8 | !paired))
  if (length(check)) {
    original <- .ecg_rr_similarity(sig, at, sr, n, at[check], template)
    reject <- check[original >= .75]
    pos[reject] <- at[reject]
  }
  moved <- pos != at
  left <- .ecg_rr_affected(moved)
  if (!length(left)) return(pos)
  right <- left + 1L
  steps <- j[right] - j[left]
  raw <- at[right] - at[left]
  before <- lag[right] - lag[left]
  rr <- raw - before
  edge <- paired[left] & paired[right] & steps == 1L
  # Include the outer rounding bin only if the typical delay does not
  # explain the extra sample. Short intervals may share a support beat.
  limit <- .175 * sr
  near <- function(x) abs(x) <= round(limit) |
    (abs(x) <= ceiling(limit) & abs(x - typical) > round(limit))
  short <- raw < .5 * sr
  # A duplicate or distant assignment is poor evidence against a move
  # supported on the other side by a consecutive, high-quality pair.
  # Nearby anchors on distinct beats still have veto power.
  unclear <- similarity[left] < .9 | similarity[right] < .9
  if (any(short & !edge)) {
    reliable <- which(edge & !unclear)
    supported <- c(left[reliable], right[reliable])
    supported <- supported[moved[supported] & clear[supported]]
    if (length(supported)) {
      short <- short & !(left %in% supported | right %in% supported)
    }
  }
  compare <- steps > 0 & (short | (near(lag[left]) & near(lag[right])))
  ambiguous <- steps == 0L & short & abs(typical) < .020 * sr
  long <- which(edge & rr > 1.2 * sr)
  if (length(long)) {
    a <- left[long]
    b <- right[long]
    ambiguous[long] <- (a > 1L & j[a] - j[pmax.int(1L, a - 1L)] != 1L) |
      (b < length(j) & j[b + 1L] - j[b] != 1L)
  }
  margin <- 2L
  if (dispersed) {
    margin <- pmax.int(2L, round(ifelse(unclear, .060, .040) * sr))
    # A clear change in target morphology can support an isolated move
    # even when inter-lead timing is dispersed. Never relax a joint move.
    joint <- which(moved[left] & moved[right])
    isolated <- which(moved & paired & similarity >= .9)
    if (length(joint)) {
      isolated <- isolated[!isolated %in% c(left[joint], right[joint])]
    }
    if (length(isolated)) {
      old <- .ecg_rr_similarity(sig, at, sr, n, at[isolated], template)
      new <- .ecg_rr_similarity(sig, at, sr, n, pos[isolated], template)
      confirmed <- isolated[new - old >= .3 & new >= ifelse(clear[isolated], .6, .95)]
      margin[left %in% confirmed | right %in% confirmed] <- 2L
    }
  }
  # Reverting an endpoint can expose a new conflict on its other side.
  repeat {
    change <- (pos[right] - pos[left]) - raw
    gain <- abs(before) - abs(before + change)
    small <- gain < margin
    if (!dispersed) {
      # Two nearly equal shifts can change the intervening RR by one
      # sample. Accept only a strict approach without reaching or
      # crossing the support interval. Recheck after either end reverts.
      k <- which(gain == 1 & abs(change) == 1 & abs(before) > 1)
      if (length(k)) {
        small[k] <- pos[left[k]] == at[left[k]] | pos[right[k]] == at[right[k]]
      }
    }
    bad <- change != 0 & (ambiguous | (edge & small) | (compare & gain < 0))
    if (!any(bad)) break
    revert <- c(left[bad], right[bad])
    pos[revert] <- at[revert]
  }
  pos
}

# A nearby unpaired detection can contradict a move but cannot justify
# one. Compare the change in lag only across consecutive support beats.
.ecg_rr_lag_checks <- function(at, pos, lag, paired, j, similarity, typical, sr) {
  moved <- pos != at
  left <- .ecg_rr_affected(moved)
  right <- left + 1L
  use <- j[right] - j[left] == 1L & (!paired[left] | !paired[right]) &
    abs(lag[left]) <= .2 * sr & abs(lag[right]) <= .2 * sr
  a <- left[use]
  b <- right[use]
  delta <- lag[b] - lag[a]
  worse <- abs(delta + (pos[b] - at[b]) - (pos[a] - at[a])) > abs(delta)
  check <- which(moved)
  shift <- pos[check] - at[check]
  keep <- abs(shift) <= .030 * sr | similarity[check] < .9 |
    abs(lag[check] + shift - typical) > .010 * sr
  if (any(worse)) keep <- keep | check %in% c(a[worse], b[worse])
  check[keep]
}

# A prominent, mutually nearest neighbour just outside the pairing
# window can contradict a move, but cannot qualify a new move itself.
.ecg_rr_one_sided <- function(at, pos, lag, paired, mutual, j, score, level, sr) {
  outside <- which(mutual & !paired & abs(lag) <= round(.2 * sr) & score >= level)
  if (!length(outside)) return(pos)
  for (step in c(-1L, 1L)) {
    k <- outside[outside + step >= 1L & outside + step <= length(at)]
    other <- k + step
    check <- paired[other] & pos[other] != at[other] & j[other] == j[k] + step &
      score[k] >= score[other]
    other <- other[check]
    delta <- lag[other] - lag[k[check]]
    reject <- other[abs(delta + (pos[other] - at[other])) > abs(delta)]
    pos[reject] <- at[reject]
  }
  pos
}

# Only the unpaired centre can move. Boundary candidates cannot be
# neighbours, so one decision never changes either input of another.
.ecg_rr_boundary <- function(at, pos, anchor, i, candidate, similarity, sr, n, sig,
                             typical, separation, strong, template = NULL) {
  left <- i - 1L
  right <- i + 1L
  ok <- similarity[left] >= .9 & similarity[i] >= .9 & similarity[right] >= .9 &
    abs(candidate - anchor[i] - typical) <= .005 * sr &
    abs(candidate - at[i]) <= .175 * sr &
    candidate - pos[left] >= separation & pos[right] - candidate >= separation
  margin <- if (strong) .04 * sr else .005 * sr
  for (k in list(left, right)) {
    rr <- anchor[i] - anchor[k]
    residual <- abs(candidate - pos[k] - rr)
    ok <- ok & abs(at[i] - at[k] - rr) - residual >= margin &
      abs(pos[i] - pos[k] - rr) - residual >= margin
  }
  if (any(ok)) {
    keep <- which(ok)
    keep <- keep[.ecg_rr_shape(sig, at, sr, n, candidate[keep], template)]
    pos[i[keep]] <- candidate[keep]
  }
  pos
}

# A single window still needs a matrix with one row.
.ecg_rr_windows <- function(sig, at, sr, n, half_ms) {
  offsets <- round((-4:4) * half_ms * sr / 4000)
  # The usual case is strictly inside the assay. Avoid allocating
  # two clipped copies of every column when no sample needs clipping.
  span <- offsets[9L]
  inside <- min(at) > span && max(at) <= n - span
  if (inside && n <= .Machine$integer.max) offsets <- as.integer(offsets)
  windows <- vapply(offsets, function(k) {
    if (inside) sig(at + k) else sig(pmax.int(1, pmin.int(n, at + k)))
  }, numeric(length(at)))
  if (length(at) == 1L) dim(windows) <- c(1L, 9L)
  windows - .rowMeans(windows, length(at), 9L)
}

.ecg_rr_correlation <- function(dot, norm) {
  value <- numeric(length(dot))
  valid <- is.finite(dot) & is.finite(norm) & norm > 0
  value[valid] <- abs(dot[valid]) / norm[valid]
  value
}

# Read one column at a time without transposing the entire window matrix.
.ecg_rr_template <- function(centered) {
  template <- vapply(seq_len(ncol(centered)), function(k) {
    stats::median.default(centered[, k])
  }, numeric(1))
  template - mean(template)
}

# Use original detections for the template, even when scoring only a few
# proposed extrema on the target lead.
.ecg_rr_similarity <- function(sig, ref, sr, n, at = NULL, template = NULL) {
  if (is.null(template) || is.null(at)) {
    centered <- .ecg_rr_windows(sig, ref, sr, n, 50)
    if (is.null(template)) template <- .ecg_rr_template(centered)
  }
  if (!is.null(at)) centered <- .ecg_rr_windows(sig, at, sr, n, 50)
  norm <- sqrt(rowSums(centered^2) * sum(template^2))
  .ecg_rr_correlation(drop(centered %*% template), norm)
}

.ecg_rr_shape <- function(sig, ref, sr, n, at = NULL, template = NULL) {
  .ecg_rr_similarity(sig, ref, sr, n, at, template) >= .6
}

# Only intervals touching a proposed move can change. Keep the indices
# in signal order for overlap checks and subsequent rollbacks.
.ecg_rr_affected <- function(moved) {
  i <- which(moved)
  if (!length(i)) return(integer())
  adjacent <- diff(i) == 1L
  sort.int(c(i[i > 1L & !c(FALSE, adjacent)] - 1L, i[i < length(moved)]), method = "radix")
}

# Recheck only consecutive pairs affected by a proposed move. A nearby
# change in support morphology can make its timing an unreliable anchor.
.ecg_rr_review <- function(at, pos, anchor, paired, j, sr, n, sig, support,
                           uncertain, strong, typical = 0, template = NULL) {
  moved <- pos != at
  left <- .ecg_rr_affected(moved)
  right <- left + 1L
  steps <- j[right] - j[left]
  idx <- left[paired[left] & paired[right] & steps == 1L]
  i <- if (strong) idx else idx[uncertain[idx] | uncertain[idx + 1L]]
  marginal <- round(.005 * sr) < .005 * sr
  # An intervening support beat leaves no adjacent RR comparison on
  # that side. Require independent evidence at the new target location.
  skip <- left[steps > 1L]
  ends <- c(skip, skip + 1L)
  gap <- unique(ends[uncertain[ends]])
  if (!length(i) && !marginal && !length(gap)) return(pos)
  local <- numeric()
  if (length(i)) {
    left <- .ecg_rr_windows(support, anchor[i], sr, n, 100)
    right <- .ecg_rr_windows(support, anchor[i + 1L], sr, n, 100)
    local <- .ecg_rr_correlation(rowSums(left * right),
                                 sqrt(rowSums(left^2) * rowSums(right^2)))
  }
  discordant <- i[local < .65]
  weak <- rep(FALSE, length(at))
  if (length(discordant) || length(gap)) {
    ends <- unique(c(discordant, discordant + 1L, gap))
    check <- ends[uncertain[ends]]
    if (length(check)) weak[check] <- !.ecg_rr_shape(sig, at, sr, n, pos[check], template)
  }
  if (!strong && !any(weak) && !marginal) return(pos)
  if (length(gap)) {
    revert <- gap[weak[gap]]
    pos[revert] <- at[revert]
  }
  # Rollbacks can change the other interval that shares the same endpoint.
  # Recheck the original 5 ms margin on every such interval.
  rr <- anchor[idx + 1L] - anchor[idx]
  original <- abs(at[idx + 1L] - at[idx] - rr)
  width <- round(.025 * sr)
  repeat {
    changed <- (pos[idx] - at[idx]) != (pos[idx + 1L] - at[idx + 1L])
    remaining <- abs(pos[idx + 1L] - pos[idx] - rr)
    gain <- original - remaining
    bad <- changed & gain < max(1, round(.005 * sr))
    if (marginal) {
      # A rounded gain below 5 ms cannot justify overshooting the
      # reference, or forcing a tie away from the typical inter-lead lag.
      k <- which(changed & gain < .005 * sr)
      x <- idx[k]
      before <- at[x + 1L] - at[x] - rr[k]
      after <- pos[x + 1L] - pos[x] - rr[k]
      bad[k] <- bad[k] | sign(before) != sign(after) &
        (after != 0 | pos[x] - anchor[x] != typical)
    }
    if (strong) {
      # For two comparably clear leads, require a substantial gain or
      # agreement within the search window on two very similar complexes.
      close <- original > width & remaining <= width & local >= .9
      bad <- bad | (changed & !close & gain < round(.04 * sr))
    }
    reject <- idx[bad]
    if (length(discordant)) {
      uncertain_move <- weak & pos != at
      suspect <- discordant[uncertain_move[discordant] | uncertain_move[discordant + 1L]]
      suspect <- suspect[pos[suspect] - at[suspect] != pos[suspect + 1L] - at[suspect + 1L]]
      reject <- c(reject, suspect)
    }
    if (!length(reject)) break
    revert <- c(reject, reject + 1L)
    pos[revert] <- at[revert]
  }
  pos
}

# Two independent extrema can distort the RR between adjacent moves.
# Find the closest interval, breaking ties by distance from those extrema.
.ecg_rr_joint <- function(left, right, preferred, interval) {
  j <- findInterval(left + interval, right)
  # Both neighbours can be equally close. Keep both through the tie-break.
  x <- rep.int(left, 2L)
  y <- right[c(pmax.int(1L, j), pmin.int(length(right), j + 1L))]
  error <- abs((y - x) - interval)
  cost <- (x - preferred[1L])^2 + (y - preferred[2L])^2
  best <- order(error, cost, x, y)[1L]
  c(x[best], y[best])
}

.ecg_rr_guard <- function(at, pos, anchor, paired, j, reliable, sr, separation, options) {
  reject <- which(!reliable & pos != at)
  if (length(reject)) pos[reject] <- at[reject]
  moved <- pos != at
  left <- .ecg_rr_affected(moved)
  if (!length(left)) return(pos)
  right <- left + 1L
  edge <- paired[left] & paired[right] & j[right] - j[left] == 1L
  trusted <- reliable[left] & reliable[right]
  rr <- anchor[right] - anchor[left]
  raw <- at[right] - at[left]
  limit <- abs(raw - rr) - max(1, round(.005 * sr))
  proposed <- pos[right] - pos[left]
  shared <- which(edge & trusted & moved[left] & moved[right] &
                    proposed != raw & abs(proposed - rr) > limit)
  if (length(shared)) {
    # Isolation refers to original RR indices, even after subsetting.
    adjacent <- diff(left[shared]) == 1L
    isolated <- shared[!c(FALSE, adjacent) & !c(adjacent, FALSE)]
    for (k in isolated) {
      i <- left[k]
      pair <- i:(i + 1L)
      pos[pair] <- .ecg_rr_joint(options[[i]], options[[i + 1L]], pos[pair], rr[k])
    }
    if (length(isolated)) proposed <- pos[right] - pos[left]
  }
  # Restoring an endpoint cannot move a previously stationary beat.
  repeat {
    bad <- proposed != raw & (proposed < separation |
      (edge & (!trusted | abs(proposed - rr) > limit)))
    if (!any(bad)) break
    revert <- c(left[bad], right[bad])
    pos[revert] <- at[revert]
    proposed <- pos[right] - pos[left]
  }
  pos
}

# --- Internal helper: windowed-sinc FIR bandpass filter ---

#' @keywords internal
.fir_bandpass <- function(sig, sr, low, high, order = 65) {
  n <- length(sig)
  # Ensure odd order for symmetric filter
  if (order %% 2 == 0) order <- order + 1L
  half <- (order - 1L) %/% 2L

  # Normalised cutoffs in cycles/sample (fraction of the sampling rate) -- the
  # convention required by the sin(2*pi*fc*m)/(pi*m) windowed-sinc kernel below.
  # (Using fraction-of-Nyquist here would double every cutoff.)
  fc_low <- low / sr
  fc_high <- high / sr

  # Sinc-based bandpass filter coefficients
  m <- seq(-half, half)
  # Avoid division by zero at centre tap
  hp <- ifelse(m == 0, 2 * fc_high, sin(2 * pi * fc_high * m) / (pi * m))
  lp <- ifelse(m == 0, 2 * fc_low, sin(2 * pi * fc_low * m) / (pi * m))
  bp <- hp - lp

  # Apply Hamming window
  w <- 0.54 - 0.46 * cos(2 * pi * seq(0, order - 1) / (order - 1))
  bp <- bp * w

  # Normalise to unit gain at centre frequency
  centre_freq <- (low + high) / 2
  centre_response <- sum(bp * cos(2 * pi * centre_freq / sr * m))
  if (abs(centre_response) > 1e-10) bp <- bp / centre_response

  # Causal filter. Delay compensation depends on the detector's later stages.
  filtered <- as.numeric(stats::filter(sig, bp, sides = 1))
  # Replace leading NAs from filter delay with zeros
  filtered[is.na(filtered)] <- 0
  filtered
}

# Greedy one-to-one nearest matching of two sorted index vectors within a
# window; returns the number of matched beats.
.ecg_match_beats <- function(a, b, win_samples) {
  if (length(a) == 0 || length(b) == 0) return(0L)
  a <- sort(a); b <- sort(b)
  used_b <- logical(length(b))
  matched <- 0L
  # Only inspect in-window candidates. Preserve input order after sorting,
  # nearest unused assignment and the earlier beat on ties.
  lo <- findInterval(a - win_samples, b, left.open = TRUE) + 1L
  hi <- findInterval(a + win_samples, b)
  for (i in which(lo <= hi)) {
    best <- 0L
    distance <- Inf
    for (j in lo[i]:hi[i]) {
      if (!used_b[j] && abs(b[j] - a[i]) < distance) {
        best <- j
        distance <- abs(b[j] - a[i])
      }
    }
    if (best > 0L) {
      used_b[best] <- TRUE
      matched <- matched + 1L
    }
  }
  matched
}

#' Beat-level Signal Quality Index (bSQI)
#'
#' Quantifies ECG quality per channel by the agreement between two independent
#' QRS detectors. A clean signal makes both detectors agree on nearly every
#' beat (bSQI near 1); noise makes them disagree (bSQI drops).
#'
#' @param x A PhysioExperiment object with ECG data.
#' @param detector_a,detector_b Detector methods to compare (see
#'   \code{\link{ecgDetectRpeaks}}); defaults \code{"pan_tompkins"} and
#'   \code{"elgendi"}.
#' @param match_window_ms Two beats match when within this window (default 150).
#' @param threshold_factor,refractory_ms,beta Passed to the detectors.
#' @param assay_name Assay to use (default: the default assay).
#' @return A data.frame with one row per channel: \code{n_a}, \code{n_b}
#'   (beat counts), \code{n_matched}, and \code{bSQI = matched / (n_a + n_b -
#'   matched)} (Jaccard agreement in \code{[0, 1]}; \code{NA} for a silent
#'   channel).
#' @references Li, Q., Mark, R.G. & Clifford, G.D. (2008). Robust heart rate
#'   estimation from multiple asynchronous noisy sources. \emph{Physiological
#'   Measurement}, 29(1), 15-32.
#' @seealso \code{\link{ecgDetectRpeaks}}, \code{\link{ecgBeatSQIgate}}
#' @export
#' @examples
#' pe <- make_ecg(n_time = 5000, sr = 500, heart_rate = 72)
#' ecgBeatSQI(pe)
ecgBeatSQI <- function(x, detector_a = "pan_tompkins", detector_b = "elgendi",
                       match_window_ms = 150, threshold_factor = 0.6,
                       refractory_ms = 200, beta = 0.08, assay_name = NULL) {
  stopifnot(inherits(x, "PhysioExperiment"))
  if (is.null(assay_name)) assay_name <- defaultAssay(x)
  data <- SummarizedExperiment::assay(x, assay_name)
  sr <- samplingRate(x)
  win_samples <- max(1L, as.integer(round(match_window_ms / 1000 * sr)))

  results <- list()
  for (ch in seq_len(ncol(data))) {
    sig <- data[, ch]
    a <- .ecg_run_detector(sig, sr, detector_a, threshold_factor, refractory_ms, beta)
    b <- .ecg_run_detector(sig, sr, detector_b, threshold_factor, refractory_ms, beta)
    n_a <- length(a); n_b <- length(b)
    nm <- .ecg_match_beats(a, b, win_samples)
    bsqi <- if (n_a + n_b == 0) NA_real_ else nm / (n_a + n_b - nm)
    results[[length(results) + 1]] <- data.frame(
      channel = as.integer(ch), n_a = n_a, n_b = n_b,
      n_matched = nm, bSQI = bsqi, stringsAsFactors = FALSE
    )
  }
  do.call(rbind, results)
}

#' Accept/reject ECG channels by bSQI
#'
#' Thin wrapper over \code{\link{ecgBeatSQI}} adding a logical \code{accept}
#' column for channels whose bSQI meets a threshold.
#'
#' @param x A PhysioExperiment object with ECG data.
#' @param threshold Minimum bSQI to accept a channel (default 0.8).
#' @param ... Passed to \code{\link{ecgBeatSQI}}.
#' @return The \code{\link{ecgBeatSQI}} data.frame with an added logical
#'   \code{accept} column.
#' @seealso \code{\link{ecgBeatSQI}}
#' @export
#' @examples
#' pe <- make_ecg(n_time = 5000, sr = 500, heart_rate = 72)
#' ecgBeatSQIgate(pe, threshold = 0.8)
ecgBeatSQIgate <- function(x, threshold = 0.8, ...) {
  sqi <- ecgBeatSQI(x, ...)
  sqi$accept <- !is.na(sqi$bSQI) & sqi$bSQI >= threshold
  sqi
}
