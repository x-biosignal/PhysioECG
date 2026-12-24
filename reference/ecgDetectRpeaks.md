# Detect R-Peaks in ECG Signal

Identifies R-peaks in ECG data using one of four QRS detectors. All
share a bandpass front end and automatic polarity handling but differ in
their feature transform and threshold rule: `"pan_tompkins"` (5-15 Hz,
derivative-square-integrate, adaptive threshold on the RMS scale),
`"hamilton"` (8-16 Hz, rectified derivative, 80 ms integration, running
mean of the last eight QRS/noise peaks), `"elgendi"` (8-20 Hz, squared,
two moving averages with an event-block threshold), and `"christov"`
(9-30 Hz, rectified derivative smoothed over 30 ms, adaptive steep-slope
M-threshold with decay).

## Usage

``` r
ecgDetectRpeaks(
  x,
  method = c("pan_tompkins", "hamilton", "elgendi", "christov"),
  threshold_factor = 0.6,
  refractory_ms = 200,
  assay_name = NULL,
  beta = 0.08,
  review = FALSE,
  support_channel = NULL,
  support_mode = c("add", "consensus")
)
```

## Arguments

- x:

  A PhysioExperiment object with finite ECG data.

- method:

  Detection method: one of `"pan_tompkins"` (default), `"hamilton"`,
  `"elgendi"` or `"christov"`.

- threshold_factor:

  Retained for backward compatibility; the initial Pan-Tompkins pass
  uses one third of the difference between running signal and noise
  amplitudes above the noise level.

- refractory_ms:

  Refractory period in milliseconds. No two peaks can be closer than
  this (default: 200). Applied again after refinement, keeping the
  earlier peak when two refined locations are too close.

- assay_name:

  Name of the assay to use. If `NULL`, the default assay is used.

- beta:

  Offset factor for the Elgendi event threshold
  `MA_beat + beta * mean(squared signal)` (default 0.08). Also used for
  the Elgendi quality check in consensus mode.

- review:

  If TRUE, append two experimental flags for waveform review with the
  Pan-Tompkins detector (at least 50 Hz). Review flags do not remove
  peaks. Both can mark real beats. Inspect the waveform before
  interpreting a flag. Neither flag classifies a rhythm.

- support_channel:

  Optional one-based index or unique channel name (column name or label)
  of a reliable, synchronized ECG lead in the same assay. Requires at
  least two leads, Pan-Tompkins and a sampling rate above 70 Hz. The
  support lead is unchanged. The default `NULL` detects each lead
  independently.

- support_mode:

  With a support lead, `"add"` (default) only adds confirmed runs.
  Select `"consensus"` explicitly to also recover recurring short gaps
  and exclude isolated detections between regular support beats. This
  offline option can omit real beats or add false ones, especially if
  the leads drift out of sync. Inspect the additions and exclusions
  before interpreting intervals.

## Value

A data.frame with one row per detected R-peak and the following columns:

- channel:

  Integer channel index (1-based).

- sample:

  Integer sample index of the R-peak within the assay matrix.

- time_sec:

  Time of the R-peak in seconds from signal onset.

- amplitude:

  Amplitude of the raw signal at the R-peak location (in original units,
  not inverted).

Returns a zero-row data.frame with the same column structure if no peaks
are detected. With `review = TRUE`, two logical columns are added.
`weak_follower` marks a broad, weak deflection within 360 ms of a
preceding peak, with a following gap at least 1.5 times as long. In
windows of 75 ms on each side, its maximum absolute first difference
must be below a quarter of both neighbors' and, after dividing by
peak-to-peak range, below two thirds of the preceding peak's.
`rapid_low_frequency` marks runs of at least six peaks with mean spacing
under 400 ms over four surrounding intervals and over 80 percent of the
power from approximately 2.5 to 24.5 Hz concentrated in the 2.5 to 5.5
Hz band (two-second centered Hann window). Incomplete windows are left
unmarked. Flags use future samples and are for offline review. When
`support_channel` is set, the logical column `assisted` marks added
peaks. In consensus mode, `attr(peaks, "excluded")` contains the four
original columns for excluded peaks, including zero rows when none were
excluded. Review flags are computed after all changes. The support lead
itself is always retained unchanged.

## Details

A candidate is aligned to the negative deflection when the positive
excursion from baseline is less than half the negative excursion. The
polarity decision is made separately for each candidate. The
Pan-Tompkins variant compensates filter and integration delay before
searching the original ECG within 100 ms on each side. Its baseline is
the mean of the two window endpoints. To reduce P-wave detections, it
discards the first of two candidates less than 250 ms apart if its
integrated energy is less than half the second's and both surrounding
intervals are at least three times the pair's separation. This heuristic
can also suppress a weak beat in an isolated close pair. Other detectors
use the lead median and omit this step.

Optional multi-lead support searches each other lead again at 5-35 Hz
with a threshold fraction of one fifth. After a gap longer than 2.5 s,
each rejected candidate moves the running signal level one eighth of the
way toward the noise level. A new run must match at least three
consecutive support peaks in the same gap between existing detections,
with at most 2.5 s between candidates. Matching uses 80 ms rounded to
samples, capped below half the refractory interval. Times and amplitudes
come from the target lead. Add-only mode keeps all detections. Shared
artifacts or misaligned leads can introduce false detections. Inspect
added peaks before using them for interval analysis.

Consensus mode first requires at least three matches within 80 ms and
agreement on more than half of the smaller initial peak count. Otherwise
it returns independent detections. After the usual run search, further
changes require a support-lead
[`ecgBeatSQI`](https://x-biosignal.github.io/PhysioECG/reference/ecgBeatSQI.md)
of at least 0.8 (Pan-Tompkins and Elgendi, 150 ms tolerance). Two rules
then apply independently, using detections before any exclusions.

Additional candidates must match a support beat within 50 ms and be at
least one second inside the first and last support beats. Within 10 s on
either side there must be at least four such candidates and five target
detections. At least 80 percent of those detections must match support
beats within 80 ms, with at least 80 percent of the support beats
covered after including candidates. Agreement between support detectors
must also reach 0.8 in this window (80 ms tolerance).

Exclusion requires more than half the initial support detections to
match initial target detections within 40 ms. A target detection over
200 ms from all support beats is excluded only if the three support
beats on each side give five intervals within 15 percent of their
median. Tolerances are rounded to samples. Cross-lead matching and local
detector matching are capped below half the refractory interval. These
checks cannot establish that two leads are synchronized.

## References

Pan, J. & Tompkins, W.J. (1985). "A real-time QRS detection algorithm."
*IEEE Transactions on Biomedical Engineering*, 32(3), 230–236.
[doi:10.1109/TBME.1985.325532](https://doi.org/10.1109/TBME.1985.325532)

Hamilton, P. (2002). "Open source ECG analysis." *Computers in
Cardiology*, 29, 101–104.

Elgendi, M. (2013). "Fast QRS detection with an optimized
knowledge-based method." *PLoS ONE*, 8(9), e73557.
[doi:10.1371/journal.pone.0073557](https://doi.org/10.1371/journal.pone.0073557)

Christov, I. (2004). "Real time electrocardiogram QRS detection using
combined adaptive threshold." *BioMedical Engineering OnLine*, 3, 28.
[doi:10.1186/1475-925X-3-28](https://doi.org/10.1186/1475-925X-3-28)

## See also

[`ecgRRintervals`](https://x-biosignal.github.io/PhysioECG/reference/ecgRRintervals.md)
for computing RR intervals from detected peaks,
[`ecgBeatSQI`](https://x-biosignal.github.io/PhysioECG/reference/ecgBeatSQI.md)
for detector-agreement quality,
[`ecgDelineate`](https://x-biosignal.github.io/PhysioECG/reference/ecgDelineate.md)
for full waveform morphology analysis,
[`ecgSignalQuality`](https://x-biosignal.github.io/PhysioECG/reference/ecgSignalQuality.md)
for signal quality assessment.

## Examples

``` r
set.seed(1)
pe <- make_ecg(n_time = 5000, sr = 500, heart_rate = 72)
peaks <- ecgDetectRpeaks(pe)
head(peaks)
#>   channel sample time_sec amplitude
#> 1       1    417    0.832  1.550888
#> 2       1    833    1.664  1.533792
#> 3       1   1253    2.504  1.547007
#> 4       1   1669    3.336  1.522755
#> 5       1   2085    4.168  1.524870
#> 6       1   2504    5.006  1.485367
two <- make_ecg(n_time = 5000, n_channels = 2, sr = 500)
supported <- ecgDetectRpeaks(two, support_channel = 1L, support_mode = "consensus")
head(supported[supported$assisted, ])
#> [1] channel   sample    time_sec  amplitude assisted 
#> <0 rows> (or 0-length row.names)
head(attr(supported, "excluded"))
#> [1] channel   sample    time_sec  amplitude
#> <0 rows> (or 0-length row.names)
```
