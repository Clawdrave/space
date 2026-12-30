<p align="center">
  <img src="assets/banner.png" alt="Second Light. A band of 11,491 stars at their real sky positions, crossed by a measured dip in starlight.">
</p>

<p align="center">
  <a href="#findings">Findings</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="#how-it-works">How it works</a> ·
  <a href="#limits">Limits</a> ·
  <a href="docs/methods.md">Methods</a>
</p>

A telescope's first image is called *first light*. This project takes the second look: it searches public space data for things worth reporting, then tries hard to prove each one wrong.

The first run covers **11,491 stars** from TESS Sector 110, downloaded two days after NASA released it. No account, API key or telescope is needed to repeat it.

> [!IMPORTANT]
> These are working results. They have not been peer reviewed, and no new planet is claimed.

## Findings

| | Result | Status |
| --- | --- | --- |
| **1** | The published orbit of planet candidate TIC 4809705 does not match the data. The dips repeat every **1.4645 days**, not 4.461. | Seen in seven sectors and two independent pipelines |
| **2** | **104 of 122** candidates in the same published table reproduce. The other 18 need a closer look. | Measured, not yet reviewed one by one |
| **3** | **53** fast-pulsating stars have no entry in the AAVSO variable star index. | Candidates, literature check still to do |

### 1. A planet candidate on the wrong orbit

[Salinas et al. (2025)](https://doi.org/10.1093/mnras/staf347) list something crossing the Sun-like star TIC 4809705 every 4.461 days. Folding the starlight at that period shows nothing. Folding it at 1.4645 days shows a clean dip of about 0.3%.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/candidate-dark.png">
  <img src="assets/candidate-light.png" alt="Left: brightness folded every 1.4645 days shows a clear V-shaped dip of 0.3 percent. Right: the same data folded every 4.461 days is flat.">
</picture>

- **Repeatable.** A blind search returns the same period in every sector tested: 8, 9, 35, 62, 89, 99 and 110, from 2019 to 2026.
- **Independent.** Light curves from NASA's SPOC pipeline and MIT's QLP pipeline agree.
- **On target.** The missing light peaks on the star's own pixel.

**What is it?** Still open. The dip is V-shaped, and alternate dips may differ in depth (about 3σ). Both would fit two stars eclipsing each other better than a planet. A faint star 3.6 arcseconds away could also be the source.

### 2. Checking the rest of the table

One mismatch could be a mistake in this code. So the same test was run on all 122 candidates in the table, allowing for rounding in the printed values. Most land on the line, which shows the method works.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/audit-dark.png">
  <img src="assets/audit-light.png" alt="Scatter plot of published against measured depth. 104 candidates follow the one-to-one line. 18 fall below it, including TIC 4809705.">
</picture>

The 18 orange points are **not** 18 errors. Most show a real dip whose printed period or start time is slightly off, and some are too faint to judge here. TIC 4809705 stands out because neither printed value lands on a dip, while a strong signal sits at another period. Every measurement is in [`data/audit_salinas2025.csv`](data/audit_salinas2025.csv).

### 3. Fifty-three pulsating stars

These stars brighten and dim every 27 minutes to 5 hours. None is listed in the [AAVSO International Variable Star Index](https://vsx.aavso.org/) within about 2 arcminutes. Some may already appear in other papers. The list is in [`data/pulsator_candidates.csv`](data/pulsator_candidates.csv).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/pulsators-dark.png">
  <img src="assets/pulsators-light.png" alt="Six example light curves, with rhythms from 4.4 hours down to 27 minutes.">
</picture>

## The ones that got away

Two signals looked like discoveries and were not. They are kept here because catching them is the point.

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

**Check the headline result yourself.** This takes about ten seconds:

```sh
python scripts/check_candidate.py 4809705 --period 1.464512 --epoch 4345.7598
python scripts/check_candidate.py 4809705 --period 4.461 --epoch 1549.352 --duration 3.12
```

| To do this | Run this |
| --- | --- |
| Search a few hundred stars | `python scripts/search_sector.py --sector 110 --limit 200` |
| Search a whole sector (streams about 21 GB) | `python scripts/search_sector.py --sector 110` |
| Repeat the audit of the published table | `python scripts/audit_table.py data/salinas2025_table3.csv` |
| Name a passing asteroid | `python scripts/identify_asteroid.py 84.93524 5.34354 "2026-11-20 23:04"` |
| Redraw every figure, offline | `python scripts/make_figures.py` |

<details>
<summary><b>What is in the repository</b></summary>

```text
secondlight/     the library: archive access, light curves, search, catalogues, asteroids
scripts/         command-line tools built on it
data/            results, plus the small files behind each figure
docs/methods.md  thresholds, assumptions and known weak points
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

- [ ] Work out whether TIC 4809705 is a planet candidate or an eclipsing binary
- [ ] Share the orbit correction with the authors and ExoFOP
- [ ] Review the 18 unmatched candidates one at a time
- [ ] Check the 53 pulsating stars against the literature, then submit any new ones to AAVSO
- [ ] Search Gaia DR4

## Credits

Inspired by Ankit Panda's [investigation of an Apollo 8 photograph](https://panda.substack.com/p/verifying-if-apollo-8s-crew-saw-chinas) and its [open code](https://github.com/ankitpanda/Apollo8CHIC8).

This work uses public data from NASA's TESS mission, held at the [Mikulski Archive for Space Telescopes](https://archive.stsci.edu/), including [TESS-SPOC](https://doi.org/10.17909/t9-wpz1-8s54) and QLP light curves. It also uses the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), [ExoFOP](https://exofop.ipac.caltech.edu/tess/), the [AAVSO VSX](https://vsx.aavso.org/), the [TESS Eclipsing Binary Catalog](http://tessebs.villanova.edu/), [SIMBAD](https://simbad.cds.unistra.fr/simbad/) and [JPL Solar System Dynamics](https://ssd.jpl.nasa.gov/). The candidate table is transcribed from Salinas et al. (2025), [MNRAS](https://doi.org/10.1093/mnras/staf347), [arXiv:2502.07542](https://arxiv.org/abs/2502.07542).
