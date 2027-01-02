# HD 31412 B: one red dwarf that is most likely two

*Short version: [two-page write-up (PDF)](hd-31412-b.pdf).*

This was found in NASA's TESS data from November 2026, the first month TESS could see the star. Earlier TESS pointings just missed it, by about 25 pixels. Eclipsing pairs are valuable because the eclipses, combined with the stars' speeds, give their sizes and masses directly.

**Found twice.** [Toukir Dosani](https://doi.org/10.5281/zenodo.25687887) published a note on the same eclipses on 27 December 2026, three days before this page. We found them independently and learned of that note on 1 January 2027. The two agree: 6.639 days there and 6.6385 here, with every second dip 28 minutes early there and 26 here. Both use the same TESS data, so this checks the analysis, not the data. That note also says a 2022 table marks the star as "Binary", without a period.

HD 31412 is a Sun-like star 117 light-years away, just bright enough for binoculars. It has a close faint companion, and a red dwarf, HD 31412 B, 22 arcseconds away. The red dwarf is listed as a single star in the [2025 CARMENES survey of multiple stars](https://arxiv.org/abs/2412.12264). The new data point to two. That would make HD 31412 a system of four stars.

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

**Did another telescope see two stars?** Yes. Gaia DR4, new this month, marks HD 31412 B as a likely pair, because 64% of its spectra showed more than one set of lines. It gives no speed and no orbit for it, so the 6.64-day period is still only from the eclipses.

The flag is rarely given. Of 2,397 nearby red dwarfs of similar brightness and colour, 51 have it (2%). A bright star close by could fool it, as HD 31412 A might here, but none of 23 others with a much brighter star 8 to 45 arcseconds away was flagged. That supports two stars but does not prove it.

## A second look with Keck

In February 2017 the Keck telescope in Hawaii took eight infrared spectra of HD 31412 B, for a [study of red dwarf ages](https://koa.ipac.caltech.edu/) led by M. Veyette. They are public. We found no sign that anyone has reported anything odd in them.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/keck-dark.png">
  <img src="../assets/keck-light.png" width="75%" alt="An ordinary red dwarf gives one narrow peak. HD 31412 B gives a peak twice as wide with a flat top.">
</picture>

**The lines are twice as wide as normal.** The best two-star fit has two almost equally bright stars, moving 22 ± 2 km/s apart along our line of sight. Three different comparison stars give the same answer.

**Could it be one star spinning fast?** The spectra alone cannot rule that out. Two stars fit slightly better against two of the comparison stars and equally well against the third. In a test with fake stars, a clean pair wins by about five times as much. But one star would have to spin about once a day to widen its lines this much, and its spots should then make the light rise and fall daily. TESS shows nothing like that above about 0.12% of the red dwarf's light, and Gaia DR4 gives a spot rhythm of 9.7 days.

**Does it fit the orbit?** Yes, but only loosely. Counting back 536 orbits puts the pair within about 3 hours of an eclipse that night, when both stars move at nearly the same speed. A gap of 22 km/s needs about 5 hours, which is twice the uncertainty.

One of the seven dips (number 3) is cut short by a jump in the data, so it is left out of the timing.

## What is still needed

- **Speeds.** Spectra of HD 31412 B through one orbit would confirm it and give the masses. The best nights are halfway between eclipses, when the two stars should be about 110 km/s apart if each weighs about 0.45 Suns.
- **An eclipse from the ground.** A telescope that separates the two stars should see the red dwarf dim by about 4%.
- **More eclipses.** One month of data fixes the period, but not how the orbit changes.
- **A fuller search for earlier reports.** Our first search missed Dosani's note, so there may be others. As of 30 December 2026 the star is not listed as eclipsing in the AAVSO variable star index, the TESS eclipsing binary catalogue or the queue for its next release, ExoFOP, or the main variable star lists in VizieR. The double-star and eclipse tables of Gaia DR4, new this month, have no orbit or eclipses for it. It is not in the lists of [occulta](https://zenodo.org/records/24440416), a large independent search, but those stop before the star was seen. The papers listed for it in SIMBAD do not mention eclipses in their titles; we read the most relevant ones, not all.

## Repeat it

```sh
python scripts/time_eclipses.py 262501618 --sector 110 --spacing 3.3192 --first 4346.07 --skip 3
```

To repeat the Keck test, which downloads about 220 MB:

```sh
python scripts/keck_lines.py
```

The measured times are in [`data/eclipses`](../data/eclipses). The Gaia flag comes from the [Gaia archive](https://gea.esac.esa.int/archive/):

```sql
SELECT rv_assumed_sb2, fraction_double_lined, nb_transits_total
FROM gaiadr4.all_source_rvs WHERE source_id = 3239548631415741440
```
