# Six more candidate worlds beyond Neptune

**What they are.** Six small, probably icy bodies in the Kuiper Belt, the ring of leftovers from the birth of the planets that also holds Pluto. We found them in the same public pictures as [Hogmanay](hogmanay.md), so they are numbered from 2. **The names are our nicknames, not official ones.** They turned up between 31 December 2026 and 2 January 2027, so they are about the New Year, as Hogmanay is. They have not been submitted to the Minor Planet Center, which keeps the official list, and nobody else has confirmed them.

- **Silvester:** New Year's Eve in Germany, after the saint whose day is 31 December.
- **Callie:** from *Lá Caille*, an Irish name for New Year's Day.
- **Samhain:** the old Irish festival that starts the winter. It is often called the Celtic New Year.
- **Omisoka:** New Year's Eve in Japan.
- **Capodanno:** New Year's Day in Italy, literally "head of the year".
- **Seollal:** the Korean New Year.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/other-worlds-dark.png">
  <img src="../assets/other-worlds-light.png" alt="Eighteen small pictures: each of the six worlds as a dot in September 2019, September 2021 and August 2022.">
</picture>

*Each square is many pictures from one night added together, sliding along with the object. The dot is the object.*

| | Average distance (au) | Closest and farthest (au) | One orbit | Eccentricity | Tilt |
| --- | --- | --- | --- | --- | --- |
| **Silvester** (World 2) | 43.61 ± 0.06 | 41.5 and 45.8 | 288 years | 0.049 | 7.45° |
| **Callie** (World 3) | 43.92 ± 0.15 | 41.7 and 46.2 | 291 years | 0.051 | 1.71° |
| **Samhain** (World 4) | 42.99 ± 0.13 | 39.8 and 46.2 | 282 years | 0.075 | 3.65° |
| **Omisoka** (World 5) | 43.55 ± 0.18 | 37.0 and 50.1 | 287 years | 0.150 | 3.36° |
| **Capodanno** (World 6) | 42.62 ± 0.13 | 39.9 and 45.3 | 278 years | 0.064 | 2.54° |
| **Seollal** (World 7) | 45.18 ± 0.11 | 42.9 and 47.5 | 304 years | 0.051 | 3.05° |

One au is the distance from the Earth to the Sun. The ± covers the measuring errors only. Seollal is the brightest we have found, and very roughly 80 to 200 km across. The others are fainter than Hogmanay, and very roughly 40 to 110 km. These are guesses from brightness.

## How they turned up

Hogmanay came from 12 of the camera's 61 chips. We then searched the other 49 in the pictures from 1 and 2 September 2019, and went back to the dots we already had. Each chip was also searched backwards, to see how often noise alone makes a moving dot.

Two nights in a row are too short to give an orbit. So for each dot we worked out every orbit it could be on, and looked for it again on 10 September 2021. Each possible match gave a thin line on the sky for August 2022. We then checked whether a dot was on that line. That gave the first five.

**Seollal** came from starting at the other end. It slid off the edge of its chip on the second 2019 night, so the first search missed it. We took 135 strong moving dots from 2021 and 2022, looked for pairs that fit one orbit, and worked out where each pair should have been in 2019.

## Why we think they are real

- **They stand out.** Seollal is 27 to 40 times above the noise in all three years. The others are at least 8 times above it on all four nights.
- **One orbit fits each of them.** Over three years, the typical miss is 0.04 to 0.13 arcseconds.
- **The hidden year lands where it should.** Fit the first five with 2019 and 2021 only, and the 2022 dot is within 0.02 to 0.17 arcseconds of the predicted line. Fit Seollal with 2021 and 2022 only, and the 2019 dot is 0.05 away.
- **Seollal is there on other nights too.** The telescope came back to its field a night or two later, and it was seen again on 11 September 2021 and 26 and 27 August 2022.
- **Luck should rarely do this.** Silvester, Callie and Samhain were seen on 22 August 2022, when we expect about 0.05 false matches in the whole search. Omisoka was seen on 28 August, when we expect about 0.3. For Capodanno, we expect about 0.08. For Seollal, the chance that an unrelated dot fits in 2019 is about 1 in 1,000.
- **The search works.** It found Hogmanay again without being told where it was. The step that matches 2019 to 2021 also picked up all 88 made-up objects we tested it on.
- **Two programs agree.** The code in this repo was written separately from the search code, and gives the same orbits.

## Are they new?

On 2 January 2027 none matched anything in:

- the Minor Planet Center's list of distant objects
- its file of sightings nobody has identified
- SkyBoT, which lists the known asteroids in any patch of sky
- the 110 objects published by DEEP, the survey that took the 2021 and 2022 pictures
- [Skydex](https://github.com/dexes-org/skydex), a public list of more than 4,600 findings, and other recent public lists of candidates from the same camera

The teams who took the pictures may have seen them and not said so yet.

**Three we took off this page.** Reveillon, Nochevieja and Hatsuyume were listed here until 2 January 2027. We found them on our own, but others had posted them first. They are Danielius Stasiulis's [DTN0009](https://github.com/dexes-org/skydex/blob/main/findings/decam-dtn0009.md) and [DTN0007](https://github.com/dexes-org/skydex/blob/main/findings/decam-dtn0007.md), and Frank Liao's [DSO0190](https://github.com/dexes-org/skydex/blob/main/findings/dso0190-tno-41-62-au-2019.md).

## What is still open

- **Nobody else has checked them.** A big telescope could. This is where they should be on 15 September 2027:

| | RA | Dec | Within about |
| --- | --- | --- | --- |
| Silvester | 357.538° | -1.338° | 11 arcsec |
| Callie | 357.363° | -2.928° | 23 arcsec |
| Samhain | 358.315° | -1.962° | 24 arcsec |
| Omisoka | 359.743° | -2.524° | 16 arcsec |
| Capodanno | 358.653° | -2.756° | 17 arcsec |
| Seollal | 358.455° | -3.214° | 13 arcsec |

- **Some are surer than others.** Seollal is the clearest and Samhain the faintest. Omisoka rests on the 2022 night with the higher chance of a false match, and fits its orbit a little less tightly. On 10 September 2021 Capodanno is clear in the first half of the night and weak in the second, so only the first half is used.
- **The brightness is rough.** The 2019 and 2021 pictures used different colour filters. Samhain looks a bit brighter in 2021 than the others do by comparison.
- **There are more dots.** About 40 others were seen on the two 2019 nights only, and that is too short to work out an orbit. At least five more pairs fit one orbit in 2021 and 2022, but have not been found in a third year. None of these are claimed here.

## Repeat it

```sh
python scripts/worlds.py
```

It works offline in under a minute. It fits each orbit, then hides one year and predicts it. The wide search that first found them is not included.

The [positions](../data/distant/other_worlds.csv) come with a list of [the pictures searched](../data/distant/other_worlds_pictures.csv) on each night. On the main nights, each position adds up about a quarter of the night's pictures. On Seollal's three extra nights, it adds up all of them. Positions are tied to Gaia stars. A few weak ones were left out.

## Where the pictures come from

[NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/), Dark Energy Camera on the Víctor M. Blanco 4-metre Telescope, Cerro Tololo. Programmes 2019B-1010 (PI: J. Peña) and 2019A-0337 (PI: D. Trilling).
