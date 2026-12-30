<p align="center">
  <img src="assets/banner.svg" width="100%" alt="space: discovering things in public space data">
</p>

<p align="center">
  <img alt="language" src="https://img.shields.io/badge/language-Python-58a6ff?style=flat-square&labelColor=161b22">
  <img alt="data" src="https://img.shields.io/badge/data-public-3fb950?style=flat-square&labelColor=161b22">
  <img alt="status" src="https://img.shields.io/badge/status-not%20peer%20reviewed-ff7b72?style=flat-square&labelColor=161b22">
</p>

Space agencies publish far more than anyone has time to look at. This repo goes exploring in it, from Cold War missions to brand-new telescope data. When something turns out not to be what it seemed, we show why. No account, API key or telescope is needed to repeat any of it.

## Findings

| | Result | Status |
| --- | --- | --- |
| **1** | Mission Control ordered the crew of **Gemini 10** not to look at a French nuclear test. The order ended **before** their closest pass. | Order: in NASA's transcript. Timing: calculated here |
| **2** | An undated **Skylab** photo of Pacific atolls was most likely taken on **2 September 1973, about 22:27 UTC**. | Orbit match, plus the order of photos on the roll |
| **3** | A Skylab photo logged only as "Pacific Atoll" shows **Pratas**, a disputed island held by Taiwan. | Outline matches today's map |
| **4** | The published orbit of planet candidate TIC 4809705 does not match the data. The dips repeat every **1.4645 days**, not 4.461. | Seen in seven sectors and two independent pipelines |
| **5** | **104 of 122** candidates in the same published table reproduce. The other 18 need a closer look. | Measured, not yet reviewed one by one |
| **6** | **53** fast-pulsating stars have no entry in the AAVSO variable star index. | Candidates, literature check still to do |

### 1. "Don't look at the ground"

On 19 July 1966, John Young and Michael Collins were in orbit when France dropped a 50-kiloton bomb near Mururoa. NASA's transcript has Mission Control telling them:

> "between time 17:45 and 17:55 keep your eyes in the cockpit, don't look at the ground"

Five hours later Deke Slayton teased them for being so quiet: "As soon as the French stop shooting at you, why don't you do a little more talking from here on?"

Working from the tracked orbit, the site rose into view at about 17:50, was closest at about 17:58 and set at about 18:05. So the order covered the approach but not the closest part of the pass. The bomb itself had gone off 73 minutes before that, with the spacecraft on the other side of the horizon.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/gemini10-dark.png">
  <img src="assets/gemini10-light.png" alt="Height of Gemini 10 above the test site's horizon against mission time. The order not to look covers 17:45 to 17:55. The closest approach comes at about 17:58, after it ends.">
</picture>

**Is there a photo?** None found. [The full account](docs/gemini10.md) covers the evidence, a second warning two days later that left the crew guessing, and what could be wrong.

**Everyone else in orbit.** Apollo 8 aside, eleven French and Chinese atmospheric tests were found to fall within a crewed flight, from Gemini 10 to Salyut 6. In every case the site was below the crew's horizon at the moment of the blast.

### 2. Dating a photo from the islands in it

Skylab photo [SL3-121-2332](https://eol.jsc.nasa.gov/SearchPhotos/photo.pl?mission=SL3&roll=121&frame=2332) shows the Tuamotu atolls. NASA's 1973 log and its database give no date. But the pattern of islands shows where the camera was, and two Skylab passes fit closely: 2 September and 20 August. Earlier frames on the same roll show the aftermath of an earthquake on 28 August and a storm that formed on 1 September. If the roll is in order, it was 2 September.

<p align="center"><img src="assets/skylab-tuamotu.jpg" width="80%" alt="Left: Skylab's photo of atolls. Right: the same photo with today's coastlines drawn over it in red. They line up."></p>

*Left, the photo. Right, today's coastlines drawn on it from the calculated position.* It was a lead for a nuclear test seen from orbit, because Skylab passed 794 km from the *Pallas* test 22 minutes after it. That pass does not fit the photo.

### 3. The "Pacific Atoll" that is Pratas

Frame [SL3-124-2758](https://eol.jsc.nasa.gov/SearchPhotos/photo.pl?mission=SL3&roll=124&frame=2758) is logged as "Pacific Atoll" and has no place name in NASA's database. It is Pratas, also called Dongsha, in the South China Sea.

<p align="center"><img src="assets/skylab-pratas.jpg" width="80%" alt="Left: Skylab's photo of a ring-shaped reef with a small island on its rim. Right: today's map of Pratas, turned upside down, with the same outline."></p>

*Left, the photo. Right, today's map, turned so south is up. Yellow is the island; red is its modern runway.* [How both photos were worked out](docs/skylab.md).

### 4. A planet candidate on the wrong orbit

[Salinas et al. (2025)](https://doi.org/10.1093/mnras/staf347) list something crossing the Sun-like star TIC 4809705 every 4.461 days. Folding the starlight at that period shows nothing. Folding it at 1.4645 days shows a clean dip of about 0.3%.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/candidate-dark.png">
  <img src="assets/candidate-light.png" alt="Left: brightness folded every 1.4645 days shows a clear V-shaped dip of 0.3 percent. Right: the same data folded every 4.461 days is flat.">
</picture>

- **Repeatable.** A blind search returns the same period in every sector tested: 8, 9, 35, 62, 89, 99 and 110, from 2019 to 2026.
- **Independent.** Light curves from NASA's SPOC pipeline and MIT's QLP pipeline agree.
- **On target.** The missing light peaks on the star's own pixel.

**What is it?** Still open. The dip is V-shaped, and alternate dips may differ in depth (about 3σ). Both would fit two stars eclipsing each other better than a planet. A faint star 3.6 arcseconds away could also be the source.

### 5. Checking the rest of the table

One mismatch could be a mistake in this code. So the same test was run on all 122 candidates in the table, allowing for rounding in the printed values. Most land on the line, which shows the method works.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/audit-dark.png">
  <img src="assets/audit-light.png" alt="Scatter plot of published against measured depth. 104 candidates follow the one-to-one line. 18 fall below it, including TIC 4809705.">
</picture>

The 18 orange points are **not** 18 errors. Most show a real dip whose printed period or start time is slightly off, and some are too faint to judge here. TIC 4809705 stands out because neither printed value lands on a dip, while a strong signal sits at another period. Every measurement is in [`data/audit_salinas2025.csv`](data/audit_salinas2025.csv).

### 6. Fifty-three pulsating stars

These stars brighten and dim every 27 minutes to 5 hours. None is listed in the [AAVSO International Variable Star Index](https://vsx.aavso.org/) within about 2 arcminutes. Some may already appear in other papers. The list is in [`data/pulsator_candidates.csv`](data/pulsator_candidates.csv).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/pulsators-dark.png">
  <img src="assets/pulsators-light.png" alt="Six example light curves, with rhythms from 4.4 hours down to 27 minutes.">
</picture>

## The ones that got away

Two signals looked like discoveries and were not. Here is what they really were.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/imposters-dark.png">
  <img src="assets/imposters-light.png" alt="Left: a dip and spike caused by asteroid 314 Rosalia. Right: a convincing dip on HD 36815 caused by the camera.">
</picture>

- **An asteroid.** The "planet" at TIC 319367605 was 314 Rosalia. JPL's records put it 44 arcseconds from the star, as seen from the spacecraft, within about 30 minutes of the spike.
- **The camera.** HD 36815 dipped twice in Sector 110 and never in Sectors 6 or 32. The missing light was centred nearly two pixels from the star.

## How it works

1. **Stream** every light curve from the public archive.
2. **Search** each one for repeating dips, single dips and fast pulsation.
3. **Compare** with catalogues of known planets, candidates, variables and eclipsing binaries.
4. **Challenge** what is left: other sectors, another pipeline, individual pixels and passing asteroids.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/funnel-dark.png">
  <img src="assets/funnel-light.png" alt="Bar chart on a log scale: 11,491 stars searched, 771 with repeating dips, 586 not known planets, 104 with no known variable nearby, 14 with short sharp dips, 1 not in the eclipsing-binary catalogue.">
</picture>

The one survivor was TIC 4809705.

## Quick start

Needs Python 3.10 or newer.

```sh
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest
```

**Check the planet candidate yourself.** This takes about ten seconds:

```sh
python scripts/check_candidate.py 4809705 --period 1.464512 --epoch 4345.7598
python scripts/check_candidate.py 4809705 --period 4.461 --epoch 1549.352 --duration 3.12
```

| To do this | Run this |
| --- | --- |
| See who was over which nuclear test, offline | `python scripts/cold_war_passes.py` |
| Date the Skylab photo, offline | `python scripts/date_photo.py` |
| Search a few hundred stars | `python scripts/search_sector.py --sector 110 --limit 200` |
| Search a whole sector (streams about 21 GB) | `python scripts/search_sector.py --sector 110` |
| Repeat the audit of the published table | `python scripts/audit_table.py data/salinas2025_table3.csv` |
| Name a passing asteroid | `python scripts/identify_asteroid.py 84.93524 5.34354 "2026-11-20 23:04"` |
| Redraw every figure, offline | `python scripts/make_figures.py` |

<details>
<summary><b>What is in the repository</b></summary>

```text
space/           the library: archives, light curves, search, catalogues, asteroids, spacecraft passes
scripts/         command-line tools built on it
data/            results, plus the small files behind each figure
docs/            methods and weak points, plus the Gemini 10 and Skylab accounts
tests/           offline tests on synthetic stars with known answers
assets/          figures in light and dark versions
```

</details>

## Limits

- **Shallow dips are often missed.** In a test with fake planets, the search found 37 of 40 deep dips (0.3–1%), 29 of 40 medium ones (0.1–0.3%) and only 16 of 40 shallow ones (0.03–0.1%).
- **"Not in a catalogue" is not "new".** SIMBAD and Gaia were overloaded during this run, so neither has been checked for the pulsating stars.
- **TESS pixels are large.** Each covers 21 arcseconds, so a signal can come from a neighbouring star.
- **The analysis was written with an AI assistant.** Check anything here before relying on it.

## Next

- [ ] Identify the other unnamed atolls in the Skylab 3 photos and date the Pratas frame
- [ ] Offer the date and place name to NASA's photo archive
- [ ] Inspect the unlocated Gemini 10 cloud photos at full size
- [ ] Extend the search to uncrewed weather satellites, which watched the Pacific during the French tests
- [ ] Work out whether TIC 4809705 is a planet candidate or an eclipsing binary
- [ ] Share the orbit correction with the authors and ExoFOP
- [ ] Review the 18 unmatched candidates one at a time
- [ ] Check the 53 pulsating stars against the literature, then submit any new ones to AAVSO
- [ ] Search Gaia DR4

## Credits

Inspired by Ankit Panda's [investigation of an Apollo 8 photograph](https://panda.substack.com/p/verifying-if-apollo-8s-crew-saw-chinas) and its [open code](https://github.com/ankitpanda/Apollo8CHIC8).

Historical orbits come from [Jonathan McDowell's archive](https://planet4589.org/space/elements/), Gemini transcripts from [NASA](https://www.nasa.gov/history/mission-transcripts-mercury-gemini-and-apollo/), Gemini photographs from [March to the Moon](https://tothemoon.im-ldi.com/gallery/gemini), Skylab photographs from [NASA's astronaut photo archive](https://eol.jsc.nasa.gov/), coastlines from [OpenStreetMap](https://www.openstreetmap.org/copyright) contributors (ODbL), and test times from Wikipedia's lists of [French](https://en.wikipedia.org/wiki/List_of_nuclear_weapons_tests_of_France) and [Chinese](https://en.wikipedia.org/wiki/List_of_nuclear_weapons_tests_of_China) tests.

The star search uses public data from NASA's TESS mission, held at the [Mikulski Archive for Space Telescopes](https://archive.stsci.edu/), including [TESS-SPOC](https://doi.org/10.17909/t9-wpz1-8s54) and QLP light curves. It also uses the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), [ExoFOP](https://exofop.ipac.caltech.edu/tess/), the [AAVSO VSX](https://vsx.aavso.org/), the [TESS Eclipsing Binary Catalog](http://tessebs.villanova.edu/), [SIMBAD](https://simbad.cds.unistra.fr/simbad/) and [JPL Solar System Dynamics](https://ssd.jpl.nasa.gov/). The candidate table is transcribed from Salinas et al. (2025), [MNRAS](https://doi.org/10.1093/mnras/staf347), [arXiv:2502.07542](https://arxiv.org/abs/2502.07542).
