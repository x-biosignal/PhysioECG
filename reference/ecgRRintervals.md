# Compute RR Intervals from Detected R-Peaks

Calculates the time intervals between consecutive R-peaks for each
channel. The resulting RR interval series is the standard input for all
HRV analysis functions in this package.

## Usage

``` r
ecgRRintervals(
  x,
  peaks,
  support_channel = NULL,
  assay_name = NULL,
  refractory_ms = 200
)
```

## Arguments

- x:

  A PhysioExperiment object.

- peaks:

  A data.frame of detected peaks as returned by
  [`ecgDetectRpeaks`](https://x-biosignal.github.io/PhysioECG/reference/ecgDetectRpeaks.md),
  with columns `channel`, `sample`, and `time_sec`.

- support_channel:

  Optional one-based index or unique name of a synchronized lead in the
  same assay. Supply peaks from both leads. Requires a sampling rate
  above 70 Hz. The support lead is unchanged. By default, use the
  original peak positions on every lead.

- assay_name:

  Name of the waveform assay for timing support. Use the same assay as
  for peak detection. Defaults to the default assay.

- refractory_ms:

  Minimum spacing for proposed endpoint changes, in milliseconds,
  rounded up to whole samples. Use the detection setting. Existing
  shorter intervals are never removed.

## Value

A data.frame with one row per consecutive beat pair and the following
columns:

- channel:

  Integer channel index (1-based).

- rr_ms:

  RR interval in milliseconds (time between successive R-peaks).

- time_sec:

  Time of the first beat in each pair (seconds from signal onset).

Returns a zero-row data.frame with the same column structure if fewer
than two peaks are available. With timing support, the extra columns
`start_sample` and `end_sample` are the estimated one-based endpoints
used for `time_sec` and `rr_ms`. The column `raw_rr_ms` retains the
original interval. The logical column `adjusted` marks a change to
either endpoint. Without sufficient evidence for a move, the original
endpoints are retained.

## Details

Optional timing support estimates interval endpoints on the target
waveform, without adding, deleting or editing detected peaks. It is
intended for offline review of intermittent timing errors. The support
lead must share the same sample clock and be reliable. Lead differences
can be genuine. An adjusted endpoint may be less accurate, particularly
with artifacts, clock drift or changes in morphology. Inspect adjusted
intervals and compare with the original measurements.

Peaks on two leads are paired when mutually nearest within 150 ms. At
least three pairs and more than half of each lead must agree within 25
ms. At least three pairs and at least two percent of pairs must deviate
by more than 50 ms from the median signed lag. This avoids adjusting a
consistent inter-lead offset.

Deflection is measured relative to the mean of samples 50 ms on either
side, scaled by the median flank variation across all beats. Flank
variation averages the two absolute changes between 100 and 150 ms on
either side. Median contrast on the support lead must reach four and at
least twice that of the target lead. The individual support peak must
reach two and exceed the target contrast. Its neighbouring RR intervals
normally differ by at most 20 percent of the shorter interval.

Below 200 Hz a sample spans more than 5 ms. If the median lag is zero
and fewer than two thirds of pairs agree within one sample, timing is
treated as dispersed. Otherwise, for target contrast below eight, the
longer neighbouring interval may be up to twice the shorter and at most
1.2 seconds when the support correlation is at least 0.95 and both the
absolute lag and its deviation from the median exceed 50 ms.

At these rates a changed interval between consecutive pairs must gain at
least two samples, with one exception. Outside dispersed timing, two
adjacent moves may change their shared interval by a single sample
toward the support interval without reaching or crossing it. Dispersed
timing normally requires a gain of 40 ms, or 60 ms if either support
correlation is below 0.9. For an isolated move with support correlation
at least 0.9, two samples suffice if target correlation rises by at
least 0.3 to at least 0.95 (0.6 when support contrast is at least 1.5
times the original target contrast). The same contrast advantage and a
consecutive pair with both support correlations at least 0.9 can
outweigh a duplicate or distant match on the opposite side of a short
interval. An unpaired or weakly supported beat (correlation below 0.8)
retains its original location when its target correlation reaches 0.75.
The review also checks short intervals, neighbours near the 175 ms
boundary and ambiguous matches around gaps. It repeats after each set of
reversals.

When both the absolute lag and deviation from median lag exceed 25 ms,
the target is searched within 25 ms of the support peak. Of the local
extrema respecting minimum spacing, the one farthest from the mean of
the two samples immediately outside this window is used. Earlier samples
win ties. Both endpoints of conflicting simultaneous moves revert to the
original samples. Time windows are rounded to the nearest sample.

A stable lag near the edge of that window can bias the search toward the
wrong deflection. When the absolute median lag is at least 20 ms and its
median absolute deviation is at most 5 ms, check whether the delay
repeatedly increases in the same direction. If at least three pairs and
at least two percent of pairs extend the median delay by more than 50
ms, prefer the extremum nearest that lag within 10 ms. The search window
does not expand. If no such extremum exists, the strongest one can be
considered only for an original lag more than 40 ms from the median.

In this case the proposed location must also match the target template
(absolute correlation at least 0.6) for a move of at most 30 ms, a
residual lag more than 10 ms from the median, or support correlation
below 0.9. The same check applies if the change increases disagreement
with consecutive support beats beside an unpaired neighbour within 200
ms. Intervals sharing a reverted endpoint are checked again.

Support beats are compared with a median template using nine evenly
spaced samples from 50 ms before to 50 ms after each peak. The template
is the pointwise median after centering each window. A move requires an
absolute correlation of at least 0.6 with this template.

For consecutive pairs matched on both leads, changing an interval
requires reliable support at both ends and a reduction in absolute
disagreement with the support interval of at least 5 ms (rounded to
samples, minimum one). When two adjacent moves fail this check in
isolation, alternative target extrema are compared for the closest
interval. Conflicting moves are discarded until all checks hold.
Intervals lacking consecutive matches cannot be checked this way.

A final review compares the two adjacent support complexes at nine
evenly spaced points within 100 ms either side of each beat. If the
absolute correlation is below 0.65, a moved beat with support template
correlation below 0.9 must match the original target template at its
proposed location (absolute correlation at least 0.6).

When target contrast has a median of at least eight and the median
support contrast is less than three times as large, interval changes
must reduce disagreement by 40 ms or more, or bring a discrepancy
greater than 25 ms within 25 ms with adjacent support correlation of at
least 0.9. These are empirical safeguards for offline review.

If rounding permits an improvement below 5 ms, it cannot reverse the
sign of the interval discrepancy. An exact tie with the support interval
then requires both endpoints at the median inter-lead lag.

In leads with median absolute lag deviation no greater than 5 ms, a
mutually nearest beat just outside 150 ms (up to one extra 25 ms search
window) can be reconsidered between two consecutive matched neighbours.
All three support beats must correlate with their template at 0.9 or
above in absolute value. The target extremum must fit its own template
(at least 0.6), agree with the median lag within 5 ms, move by at most
175 ms, and improve agreement on both sides by at least 5 ms compared
with both the original and already reviewed times. For comparably strong
leads the required improvement is 40 ms. Lag and movement limits are
applied before ranking these extrema.

When the nearest support sequence skips a beat, a proposed change beside
that gap with support correlation below 0.9 also needs target
correlation of at least 0.6. With comparably strong leads, a mutually
nearest neighbour outside the usual window but within 200 ms may veto a
one-sided change. Its target contrast must reach both the median and the
other endpoint's contrast. If the support beats are consecutive and the
interval disagreement would increase, the change is discarded. This
check never extends the movement limit.

## References

Pan, J. & Tompkins, W.J. (1985). "A real-time QRS detection algorithm."
*IEEE Transactions on Biomedical Engineering*, 32(3), 230–236.
[doi:10.1109/TBME.1985.325532](https://doi.org/10.1109/TBME.1985.325532)

## See also

[`ecgDetectRpeaks`](https://x-biosignal.github.io/PhysioECG/reference/ecgDetectRpeaks.md)
for R-peak detection,
[`ecgHRVtime`](https://x-biosignal.github.io/PhysioECG/reference/ecgHRVtime.md)
for time-domain HRV metrics,
[`ecgHRVfreq`](https://x-biosignal.github.io/PhysioECG/reference/ecgHRVfreq.md)
for frequency-domain HRV analysis,
[`ecgQualityCheck`](https://x-biosignal.github.io/PhysioECG/reference/ecgQualityCheck.md)
for ectopic beat detection.

## Examples

``` r
set.seed(1)
pe <- make_ecg(n_time = 5000, sr = 500, heart_rate = 60)
peaks <- ecgDetectRpeaks(pe)
rr <- ecgRRintervals(pe, peaks)
head(rr)
#>   channel rr_ms time_sec
#> 1       1  1004    0.996
#> 2       1  1000    2.000
#> 3       1   996    3.000
#> 4       1   998    3.996
#> 5       1  1006    4.994
#> 6       1   998    6.000
two <- make_ecg(n_time = 5000, n_channels = 2, sr = 500)
detected <- ecgDetectRpeaks(two, support_channel = 1L, support_mode = "consensus")
timed <- ecgRRintervals(two, detected, support_channel = 1L)
head(timed[timed$adjusted, ])
#> [1] channel      rr_ms        time_sec     start_sample end_sample  
#> [6] raw_rr_ms    adjusted    
#> <0 rows> (or 0-length row.names)
```
