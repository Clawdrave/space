# Methods

Times are BTJD (BJD − 2457000). Depths are in parts per million (ppm). 10,000 ppm is 1%.

## Data

| Source | Used for |
| --- | --- |
| TESS 2-minute light curves, Sector 110 (uploaded 27–28 December 2026) | The search |
| TESS-SPOC full-frame light curves, Sectors 1–26 | The audit |
| TESS-SPOC, 2-minute and QLP light curves, all sectors | Following up single stars |

SPOC results use the `PDCSAP_FLUX` column. QLP results use the raw `SAP_FLUX` column, so the two share as little processing as possible. Points with the standard bad-quality flags are removed.

## Search

1. Average each light curve into 10-minute bins.
2. Drop the first 6 hours and last 2.4 hours of each continuous stretch, where scattered light is worst.
3. Divide by a 1.5-day running median.
4. Run a box least-squares search from 0.45 to 13 days.

A star passes as "repeating" when all of these hold:

- depth signal-to-noise above 10
- signal detection efficiency above 9
- at least three dips, with 70% of them individually clear
- no single dip carrying 60% or more of the signal

**Sharp dips** last under 4.5 hours in the refined fit. Longer ones in this sample were nearly all starspot rotation.

**Pulsators** have a rhythm faster than 5 cycles per day, a Lomb–Scargle power above 0.08, a peak more than 40 times the median power, a TESS magnitude below 13, and more than 80% of the light coming from the target. Four stars already in the TESS Eclipsing Binary Catalog and one cool star, probably a fast rotator, were removed by hand.

### Two runs

The counts in the README come from the first, exploratory run. The code was then rewritten as this package and the whole sector was searched again.

| | First run | Packaged code |
| --- | --- | --- |
| Stars searched | 11,491 | same 11,491 |
| Repeating dips | 771 | 788 |
| Final 14 sharp-dip stars found | 14 | 14 |
| Pulsation rate agrees within 1% | 53 | 53 (one falls just below a cut) |

The small differences come from slightly different trend removal near the thresholds. About 40 stars that pass only in the second run have not been vetted. Another 52 stars were too faint to measure and are excluded from both columns.

### How sensitive is it?

Box-shaped dips with random periods of 1–9 days were added to quiet, real light curves before cleaning.

| Depth (ppm) | Recovered |
| --- | --- |
| 300–1,000 | 16 of 40 |
| 1,000–3,000 | 29 of 40 |
| 3,000–10,000 | 37 of 40 |

This is a small test on 40 stars per row, so treat the rates as rough.

## TIC 4809705

| Quantity | Value |
| --- | --- |
| Period | 1.46451 days |
| Reference dip | BTJD 4345.760 |
| Mean depth, central 42 minutes | 2,716 ± 54 ppm |
| Depth at the published period and start time | consistent with zero in every SPOC sector |

- **Period.** Testing 1.460–1.469 days across the full 2019–2026 span gives one clear peak, at signal-to-noise 50. The next separate peak reaches 29.
- **Alternate dips.** Even dips average 2,980 ppm and odd dips 2,462 ppm. With white-noise errors that looks like almost 5σ. Allowing for correlated noise reduces it to about 3σ, which is the figure to use.
- **Second eclipse.** None found halfway between dips.
- **Position.** Difference images from Sectors 99 and 110 both peak on the target's pixel. Their centroids sit about 11 arcseconds from the star, in different pixel directions, so the source is only located to about half a pixel. That offset is not fully explained.
- **Nearby star.** TIC 873215894 is 3.6 arcseconds away and 5.6 magnitudes fainter. If it lost about half its light, it could produce the whole signal.

## Audit

For each row of Table 3 in Salinas et al. (2025), the printed period may move by ±0.0015 days and the start time by ±0.4 of the duration, enough to cover rounding. The best depth in that window is kept.

"Reproduced" means that depth is above half the published value **and** above 7σ. Choosing the best of many trials favours a match, so the test is generous to the published values.

The table was read from the arXiv PDF by a script. It returned 122 rows, the number stated in the abstract.

`blind_period_d` in the results is a machine's first guess. For stars with few dips it is often wrong. Do not treat it as a corrected period.

## False alarms

**TIC 319367605.** JPL's small-body search gives one asteroid brighter than magnitude 18 in the field. JPL Horizons, using the TESS spacecraft as the observer, puts 314 Rosalia (magnitude 14.7) 44 arcseconds away at about 22:35–22:40 UT on 20 November 2026. The spike peaked at 23:04. The asteroid should add about 1.3% to the star's light. The spike was 1.1%.

**HD 36815 (TIC 46370644).** Two dips appear 12.9 days apart in Sector 110. No regular orbit with that spacing, or half or a third of it, could have hidden in Sectors 6 and 32. In the pixels, some brighten while others fade, and the lost light is centred 1.8 pixels from the star.

## Spacecraft passes

- **Which tests.** A list of nuclear tests was compared by date with crewed flights from 1961 to 1981. Underground tests were dropped, as was a 1963 Nevada safety test with no yield during Mercury-Atlas 9. Apollo 8 is left to the work that inspired this project. Test times and positions come from Wikipedia's tables, not primary records, and most are given only to the minute.
- **Orbits.** Each test uses the last published elements before it, run through SGP4 without drag. Skylab's are up to nine days old.
- **Check.** All eleven sites stay more than 15 degrees below the horizon if the listed time is moved two minutes either way.
- **Limits.** Mountains, refraction, cloud and window direction are ignored. "Above the horizon" does not mean anyone was looking.
