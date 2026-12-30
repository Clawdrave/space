# Two pairs of stars that eclipse

Both were found in NASA's TESS data, in the first month TESS ever watched them. Earlier TESS pointings just missed both, by about 25 pixels. In each, two stars pass in front of each other as seen from Earth. Such pairs are valuable because the eclipses, combined with the stars' speeds, give their sizes and masses directly.

## HD 31412 B: one red dwarf is really two

HD 31412 is a Sun-like star 117 light-years away, just bright enough for binoculars. It has a close faint companion, and a red dwarf, HD 31412 B, 22 arcseconds away. The red dwarf is listed as a single star in the [2025 CARMENES survey of multiple stars](https://arxiv.org/abs/2412.12264). The new data show it is two. That would make HD 31412 a system of four stars.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/eclipses-dark.png">
  <img src="../assets/eclipses-light.png" alt="Left: the missing light is centred on the red dwarf, not the bright star. Middle: two sets of eclipses with the same depth and shape. Right: dips alternate between about 12 minutes late and 12 minutes early.">
</picture>

| | |
| --- | --- |
| Orbit | 6.6385 ± 0.0002 days |
| Middle of one eclipse | BTJD 4346.070 (add 2,457,000 for BJD) |
| Second eclipse | 26.2 ± 0.9 minutes before the halfway point, so the orbit is slightly oval |
| Each eclipse lasts | 1.88 ± 0.03 hours |
| Depth | 0.163% of all the light, about 4% of the red dwarf's own |

**Why the red dwarf?** The missing light is centred within about 4 arcseconds of it, and 22 arcseconds from the bright star. It is by far the brightest thing there.

**Why two stars, and not a planet?**

- **Timing.** One object would cross at even intervals. These dips alternate early and late, by up to 17 minutes, when each is timed to about one minute. Even spacing gives a chi-squared of 888 for 4 degrees of freedom. Two eclipses per orbit gives 2.2 for 3.
- **Brightness.** HD 31412 B gives out nearly three times as much light as a typical single red dwarf of its colour. Two similar stars explain most of that.
- **Size.** Two ordinary red dwarfs of about 0.45 solar radii, grazing each other for 1.9 hours, should hide 4 to 5% of their light. The measured dip is about 4%.

One of the seven dips (number 3) is cut short by a jump in the data, so it is left out of the timing.

## BD-01 454: a known pair, now seen to eclipse and weighed

BD-01 454 was already known to be two stars, from the double lines in its spectrum ([Kounkel et al. 2021](https://arxiv.org/abs/2107.10860), and Gaia). We found no report of eclipses. TESS shows five, each 2.4 hours long and about 0.84% deep, 3.428 days apart and centred on the star.

**The orbit is 6.857 days.** Dips 3.428 days apart could mean one eclipse per orbit or two. The Kounkel study measured the speed of both stars on three nights in 2016, which settles it. We took the eclipse times from 2026, counted back 533 orbits, and asked whether the speeds fit.

| Orbit | Fit to the six speeds (chi-squared, 3 degrees of freedom) |
| --- | --- |
| **6.857 days**, two eclipses per orbit | **0.1** |
| 3.428 days, one eclipse per orbit | over 500 |

The eclipses line up across the ten years to within about 20 minutes. Together they give:

| | |
| --- | --- |
| Orbit | 6.85660 ± 0.00004 days |
| Speeds around the orbit | 72 and 74 km/s |
| Masses | **1.13 ± 0.03 and 1.09 ± 0.03 Suns** |

Gaia lists an orbit of 0.616 days. Its own quality score for that fit is poor (17, where a good fit is near 0), and the eclipses do not repeat at that period.

This assumes a circular orbit seen edge-on. Both are close to true, because the eclipses fall almost exactly half an orbit apart and the stars do cross. A slight tilt would make the stars a little heavier. Three nights is few, so more speeds would still help.

## What is still needed

- **Speeds.** Spectra of HD 31412 B through one orbit would confirm it and give the masses.
- **More eclipses.** One month of data fixes the period of each, but not how the orbits change.
- **A fuller search for earlier reports.** Neither star is listed as eclipsing in the AAVSO variable star index, the TESS eclipsing binary catalogue or ExoFOP, as of 30 December 2026. The papers listed for them in SIMBAD do not mention eclipses in their titles; we read the most relevant ones, not all. Neither is in the published lists of [occulta](https://zenodo.org/records/24440416), a large independent search, but those lists stop at TESS Sector 104, before either star was seen. The main variable and eclipsing star lists in VizieR do not have them either, nor does the queue for the next TESS eclipsing binary release.

## Repeat it

```sh
python scripts/time_eclipses.py 262501618 --sector 110 --spacing 3.3192 --first 4346.07 --skip 3
python scripts/time_eclipses.py 49824041 --sector 109 --spacing 3.4280 --first 4319.034
python scripts/weigh_stars.py
```

The measured times are in [`data/eclipses`](../data/eclipses).
