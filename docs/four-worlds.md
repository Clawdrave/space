# Four more candidate worlds beyond Neptune

**What they are.** Four small, probably icy bodies in the Kuiper Belt, found in the same public pictures as [Hogmanay](hogmanay.md) and [the five after it](five-worlds.md), so they are numbered from 7. **The names are our nicknames, not official ones.** We found them on 1 and 2 January 2027, so they are about the New Year as well. They have not been submitted to the Minor Planet Center, which keeps the official list, and nobody else has confirmed them.

- **Capodanno:** New Year's Day in Italy, literally "head of the year".
- **Nochevieja:** New Year's Eve in Spain, literally "old night".
- **Seollal:** the Korean New Year.
- **Hatsuyume:** in Japan, the first dream of the new year.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/four-worlds-dark.png">
  <img src="../assets/four-worlds-light.png" alt="Twelve small pictures: each of the four worlds as a dot in September 2019, September 2021 and August 2022.">
</picture>

*Each square is many pictures from one night added together, sliding along with the object. The dot is the object.*

| | Average distance (au) | Closest and farthest (au) | One orbit | Eccentricity | Tilt |
| --- | --- | --- | --- | --- | --- |
| **Capodanno** (World 7) | 42.62 ± 0.13 | 39.9 and 45.3 | 278 years | 0.064 | 2.54° |
| **Nochevieja** (World 8) | 44.42 ± 0.10 | 41.7 and 47.1 | 296 years | 0.061 | 1.19° |
| **Seollal** (World 9) | 45.18 ± 0.11 | 42.9 and 47.5 | 304 years | 0.051 | 3.05° |
| **Hatsuyume** (World 10) | 43.80 ± 0.09 | 42.2 and 45.4 | 290 years | 0.036 | 3.38° |

One au is the distance from the Earth to the Sun. The ± covers the measuring errors only. Nochevieja, Seollal and Hatsuyume are the brightest we have found, and very roughly 80 to 200 km across. Capodanno is fainter, very roughly 50 to 100 km. Both are guesses from brightness.

## How they turned up

**Capodanno** came from the same search as the first six. It was a dot on both 2019 nights that matched one in 2021 and one in 2022.

**The other three** came from starting at the other end. That search needed a dot to show on both 2019 nights, and each of these had a problem on one of them. Seollal slid off the edge of its chip. Hatsuyume sat in a gap between two chips. Nochevieja's chip had only been searched quickly. So we took 135 strong moving dots from 2021 and 2022, looked for pairs that fit one orbit, and worked out where each pair should have been in 2019.

## Why we think they are real

- **They stand out.** The last three are 27 to 62 times above the noise in all three years. Capodanno is 13 to 14 times.
- **One orbit fits each of them.** Over three years, the typical miss is 0.04 arcseconds for the last three and 0.11 for Capodanno.
- **The hidden year lands where it should.** Fit Nochevieja, Seollal and Hatsuyume with 2021 and 2022 only, and the 2019 dot is 0.05 to 0.20 arcseconds from the predicted line. Do the same for Capodanno with 2022 hidden, and it is 0.09 away.
- **They are there on other nights too.** The telescope came back to these fields a night or two later. Nochevieja, Seollal and Hatsuyume were all seen again on 11 September 2021 and on two more nights in August 2022.
- **Luck should rarely do this.** For each of the last three, the chance that an unrelated dot fits in 2019 is about 1 in 400 or less. For Capodanno, we expect about 0.08 false matches in the whole search.
- **The search works.** Starting from 2021 and 2022, it found the known object 1999 RT214 and five of our earlier worlds again in 2019.
- **Two programs agree.** The code in this repo was written separately from the search code, and gives the same orbits.

## Are they new?

On 2 January 2027 none matched anything in:

- the Minor Planet Center's list of distant objects (the nearest was over 350 arcseconds away)
- its file of sightings nobody has identified
- SkyBoT, which lists the known asteroids in any patch of sky
- the 110 objects published by DEEP, the survey that took the 2021 and 2022 pictures

The teams who took the pictures may have seen them and not said so yet.

## What is still open

- **Nobody else has checked them.** A big telescope could. This is where they should be on 15 September 2027:

| | RA | Dec | Within about |
| --- | --- | --- | --- |
| Capodanno | 358.653° | -2.756° | 17 arcsec |
| Nochevieja | 357.157° | -2.389° | 13 arcsec |
| Seollal | 358.455° | -3.214° | 13 arcsec |
| Hatsuyume | 357.629° | -1.850° | 14 arcsec |

- **Capodanno is the least certain.** It is the faintest of the four. On 10 September 2021 it is clear in the first half of the night and weak in the second, so only the first half is used. It also shows faintly on three extra nights, too weakly to measure its place well.
- **There are more.** At least five other pairs fit one orbit in 2021 and 2022, but have not been found in a third year, so they are not claimed here.

## Repeat it

```sh
python scripts/worlds.py Capodanno Nochevieja Seollal Hatsuyume
```

It works offline in under a minute. It fits each orbit, then hides one year and predicts it. The wide search that first found them is not included.

The [positions](../data/distant/four_worlds.csv) come with a list of [the pictures searched](../data/distant/four_worlds_pictures.csv) on each night. On the main nights, each position adds up about a quarter of the night's pictures. On the extra nights, it adds up all of them. Positions are tied to Gaia stars.

## Where the pictures come from

[NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/), Dark Energy Camera on the Víctor M. Blanco 4-metre Telescope, Cerro Tololo. Programmes 2019B-1010 (PI: J. Peña) and 2019A-0337 (PI: D. Trilling).
