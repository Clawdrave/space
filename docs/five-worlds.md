# Five more candidate worlds beyond Neptune

**What they are.** Five small, probably icy bodies in the Kuiper Belt, the ring of leftovers from the birth of the planets that also holds Pluto. We found them in the same public pictures as [Hogmanay](hogmanay.md), so they are numbered from 2. **The names are our nicknames, not official ones.** We found all six on their fourth night on 31 December 2026, and Hogmanay is the Scottish word for New Year's Eve, so the others are about the New Year too. They have not been submitted to the Minor Planet Center, which keeps the official list, and nobody else has confirmed them.

- **Silvester:** New Year's Eve in Germany, after the saint whose day is 31 December.
- **Callie:** from *Lá Caille*, an Irish name for New Year's Day.
- **Samhain:** the old Irish festival that starts the winter. It is often called the Celtic New Year.
- **Reveillon:** the New Year's Eve party in France and Brazil, from the French for "to wake".
- **Omisoka:** New Year's Eve in Japan.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/five-worlds-dark.png">
  <img src="../assets/five-worlds-light.png" alt="Twenty small pictures: each of the five worlds as a dot on four nights, 1 and 2 September 2019, 10 September 2021 and August 2022.">
</picture>

*Each square is many pictures added together, sliding along with the object. The dot is the object.*

| | Average distance (au) | Closest and farthest (au) | One orbit | Eccentricity | Tilt |
| --- | --- | --- | --- | --- | --- |
| **Silvester** (World 2) | 43.61 ± 0.06 | 41.5 and 45.8 | 288 years | 0.049 | 7.45° |
| **Callie** (World 3) | 43.92 ± 0.15 | 41.7 and 46.2 | 291 years | 0.051 | 1.71° |
| **Samhain** (World 4) | 42.99 ± 0.13 | 39.8 and 46.2 | 282 years | 0.075 | 3.65° |
| **Reveillon** (World 5) | 43.73 ± 0.10 | 40.8 and 46.6 | 289 years | 0.066 | 4.38° |
| **Omisoka** (World 6) | 43.55 ± 0.18 | 37.0 and 50.1 | 287 years | 0.150 | 3.36° |

One au is the distance from the Earth to the Sun. The ± covers the measuring errors only. All five are fainter than Hogmanay, and very roughly 40 to 110 km across, guessed from their brightness.

## How they turned up

Hogmanay came from 12 of the camera's 61 chips. We then searched the other 49 in the pictures from 1 and 2 September 2019, and went back to the dots we already had. Each chip was also searched backwards, to see how often noise alone makes a moving dot.

Two nights in a row are too short to give an orbit. So for each dot we worked out every orbit it could be on, and looked for it again on 10 September 2021. Each possible match gave a thin line on the sky for August 2022. We then checked whether a dot was on that line.

## Why we think they are real

- **Each is there on all four nights**, at least 8 times above the noise.
- **One orbit fits each of them.** Over three years, the typical miss is 0.07 to 0.13 arcseconds.
- **2022 lands where it should.** Fit only 2019 and 2021, and the 2022 dot is within 0.02 to 0.17 arcseconds of the predicted line.
- **Luck should rarely do this.** Silvester, Callie and Samhain were seen on 22 August 2022, when we expect about 0.05 false matches in the whole search. Reveillon and Omisoka were seen on 28 August, when we expect about 0.3.
- **The search works.** It found Hogmanay again without being told where it was. The step that matches 2019 to 2021 also picked up all 88 made-up objects we tested it on.
- **Two programs agree.** The code in this repo was written separately from the search code, and gives the same orbits.

## Are they new?

None matches anything in:

- the Minor Planet Center's list of distant objects
- its file of sightings nobody has identified
- SkyBoT, which lists the known asteroids in any patch of sky
- the 110 objects published by DEEP, the survey that took the 2021 and 2022 pictures

The teams who took the pictures may have seen them and not said so yet.

## What is still open

- **Nobody else has checked them.** A big telescope could. This is where they should be on 15 September 2027:

| | RA | Dec | Within about |
| --- | --- | --- | --- |
| Silvester | 357.538° | -1.338° | 11 arcsec |
| Callie | 357.363° | -2.928° | 23 arcsec |
| Samhain | 358.315° | -1.962° | 24 arcsec |
| Reveillon | 359.774° | -2.533° | 12 arcsec |
| Omisoka | 359.743° | -2.524° | 16 arcsec |

- **Some are surer than others.** Samhain is the faintest. Reveillon and Omisoka rest on the 2022 night with the higher chance of a false match, and Omisoka fits its orbit a little less tightly.
- **The brightness is rough.** The 2019 and 2021 pictures used different colour filters. Samhain and Reveillon look a bit brighter in 2021 than the others do by comparison.
- **There are more.** We have since found [four more candidates](four-worlds.md). About 40 other dots were seen on the two 2019 nights only, and that is too short to work out an orbit, so they are not claimed here.

## Repeat it

```sh
python scripts/worlds.py Silvester Callie Samhain Reveillon Omisoka
```

It works offline in under a minute. It fits each orbit, then hides 2022 and predicts it. The wide search that first found them is not included.

The [positions](../data/distant/five_worlds.csv) come with a list of [the pictures searched](../data/distant/five_worlds_pictures.csv) on each night. Each position adds up about a quarter of a night's pictures. Positions are tied to Gaia stars. Three weak ones were left out.

## Where the pictures come from

[NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/), Dark Energy Camera on the Víctor M. Blanco 4-metre Telescope, Cerro Tololo. Programmes 2019B-1010 (PI: J. Peña) and 2019A-0337 (PI: D. Trilling).
