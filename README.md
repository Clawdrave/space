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
| **1** | **The Moon shook during eclipses.** At the Apollo sites the ground shook as the Earth's shadow arrived, and again as sunlight returned. Some of the same quakes came back at eclipse after eclipse. | Seen in all 18 usable records of total eclipses, 1971 to 1975, and on four more sensors in 1976 and 1977. [Frederick Duennebier reported it in 1976](https://ui.adsabs.harvard.edu/abs/1976LPSC....7.1073D/abstract) for one eclipse at Apollo 17. The pattern across many eclipses and sites, and the returning quakes, may be new |
| **2** | **Seven candidate icy worlds beyond Neptune** that were on no list we checked when we posted them. We call them **Hogmanay, Silvester, Callie, Samhain, Omisoka, Capodanno and Seollal**. Each takes about 280 to 300 years to go around the Sun. | Each seen on at least four nights from 2019 to 2022, and one orbit fits them all. Hide one year, and the other two predict it. Not officially confirmed, and they have no official names |
| **3** | **Galaxies spin both ways equally.** A 2025 study of one deep Webb image found 60% of its spirals turning clockwise, and made headlines about living inside a black hole. We measured 3,917 spirals in seven deep Webb fields. The split is **50.9% to 49.1%**, and the excess is gone from the original field too. | The cuts and the rule for the verdict were fixed before any direction was seen. A 10-point excess is ruled out at 5.5 sigma, or 3.0 sigma counting the claim's own uncertainty. 164,375 nearby spirals are even as well. The black hole idea itself is not tested |
| **4** | **Four asteroids are being pushed sideways by something unseen**, and three more may be. Gravity, sunlight and heat do not explain it. Objects like this are called dark comets. NASA lists a sideways push for only eight asteroids this small. They are **2021 ER, 2007 EG, 2019 XN3 and 2013 KS1**, plus 2017 RH16, 2015 WN1 and 2003 BM4 as candidates. | The four stand at 20, 11, 11 and 9 sigma, and NASA's own orbit calculator agrees. For 2021 ER and 2013 KS1, the push predicted where they would be in photos nobody had reported. No gas has been seen, so the cause is open |
| **5** | The nearby red dwarf **HD 31412 B** is most likely **two stars** that eclipse each other every 6.64 days. | Pinned to the star, timed to about a minute, and supported by Gaia and Keck. Not yet confirmed by measured speeds. [Toukir Dosani](https://doi.org/10.5281/zenodo.25687887) reported the eclipses first, three days before us. We found them independently |
| **6** | A **probable new crater** on the Moon, formed between October 2020 and May 2021, and **49 dark marks** that appeared nearby since 2009. | Crater seen in four photos, each mark checked in photos not used to find it |
| **7** | The published orbit of planet candidate TIC 4809705 does not match the data. The dips repeat every **1.4645 days**, not 4.461. | Seen in seven sectors and two independent pipelines |
| **8** | The red dwarf pair **TIC 35349987** eclipses every **21.48 days**, not the 42.96 days listed. | Predicted an eclipse in unused 2026 data to within a minute |
| **9** | An undated **Skylab** photo of Pacific atolls was most likely taken on **2 September 1973, about 22:27 UTC**. | Orbit match, plus the order of photos on the roll |
| **10** | **52** fast-pulsating stars have no entry in the AAVSO variable star index. | Candidates. 11 are already in studies of variable or pulsating stars. We found no such study for the other 41 |

Smaller things found along the way are in [`docs/notes`](docs/notes/README.md).

### 1. The Moon shook during eclipses

The Apollo astronauts left earthquake sensors on the Moon that ran until 1977. We checked what they felt each time the Earth blocked the Sun. In every total eclipse there were two bursts of shaking, one as the shadow arrived and one as sunlight came back.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/eclipse-shaking-dark.png">
  <img src="assets/eclipse-shaking-light.png" alt="Shaking at Apollo 14, 15 and 16 during total eclipses. Each shows a burst as the shadow arrives, quiet in the dark, and a second burst as sunlight returns. Ordinary months are flat.">
</picture>

- **Only during eclipses.** The same hours in the months before and after stay flat.
- **It follows the change, not the dark.** In all 18 records, the shaking follows how fast the surface cools or warms, and not how dark or cold it is. Apollo 15's own thermometers show the same in two eclipses. Soil and rock shifting as they shrink and swell would do that.
- **The same quakes come back.** One source near Apollo 14 left the same wiggles in seven eclipses from 1971 to 1975. Repeats like this are common in eclipses there (111 in seven) and rare at ordinary full moons (6 in 24).
- **The ground really moves.** At Apollo 17, waves can be seen crossing from one sensor to the next at about 40 metres per second.
- **Known and new.** Small moonquakes from daily heating and cooling, repeating every lunar month, have been known since the 1970s. In 1976, [Duennebier](https://ui.adsabs.harvard.edu/abs/1976LPSC....7.1073D/abstract) reported extra moonquakes at Apollo 17 during one eclipse. What we add is the same thing in 18 records from three other sites, the two bursts, quakes that return from one eclipse to the next, and the match with temperature. We found no earlier report of those, but some older papers are unread. At Apollo 15, the repeating quakes arrive spread out by pitch, as waves crossing the ground would. At Apollo 14 and 16, creaking instruments are not ruled out.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/repeating-quakes-dark.png">
  <img src="assets/repeating-quakes-light.png" alt="Left: seven recordings from 1971 to 1975 with nearly identical wiggles. Right: the times this quake struck in each eclipse, mostly as sunlight returned.">
</picture>

[Write-up (PDF)](docs/moon-eclipse-shaking.pdf), and [how it was done](docs/eclipse-shaking.md).

### 2. Seven candidate worlds beyond Neptune

A telescope in Chile photographed the sky around Neptune for other projects, and the pictures are public. We added hundreds of them together, sliding each one to follow anything that moves. One faint dot showed up that matches no known object. We call it Hogmanay, the Scottish word for New Year's Eve, because that is the day we found it on a fourth night. That is a nickname, not an official name.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/hogmanay-dark.png">
  <img src="assets/hogmanay-light.png" alt="Left: the orbit of Hogmanay drawn around the orbit of Neptune. Right: the same dot on four nights, 1 and 2 September 2019, 10 September 2021 and 28 August 2022.">
</picture>

- **It passed a prediction.** The 2019 and 2021 nights gave a thin line on the sky for August 2022. The dot was 0.2 arcseconds from it, at the right speed and brightness.
- **One orbit fits all of it.** It explains 14 positions over three years to about 0.04 arcseconds.
- **It looks like a Kuiper Belt object.** It is reddish, roughly 50 to 100 km across, and stays between 37 and 50 times as far from the Sun as we are.
- **Is it new?** It is not in the Minor Planet Center's list of distant objects or its file of unidentified sightings. The teams who took the pictures may already have seen it.

**Then six more.** We searched the rest of the camera and went back over the dots we already had. Six more each follow one orbit from 2019 to 2022. Their nicknames are about the New Year too: Silvester, Callie, Samhain, Omisoka, Capodanno and Seollal.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/other-worlds-dark.png">
  <img src="assets/other-worlds-light.png" alt="Eighteen small pictures: each of the six worlds as a dot in September 2019, September 2021 and August 2022.">
</picture>

- **All six look like ordinary Kuiper Belt objects.** They average 43 to 45 times as far from the Sun as we are. Seollal is the brightest we have found, very roughly 80 to 200 km across. The others are very roughly 40 to 110 km.
- **The hidden year landed where it should.** Leave one year out, and the other two predict it to within 0.2 arcseconds of a line.
- **Known worlds, seen early.** The same pictures show [two objects](docs/hogmanay.md#two-known-worlds-seen-years-earlier) four and six years before their official discovery in 2025.

None of the seven is officially confirmed yet. **The six:** [how it was done](docs/other-worlds.md), and [the positions](data/distant/other_worlds.csv). **Hogmanay:** [three-page write-up (PDF)](docs/hogmanay.pdf), [how it was done](docs/hogmanay.md), and [the positions](data/distant/hogmanay.csv).

### 3. Galaxies spin both ways equally

If the universe has no favourite direction, as many spiral galaxies should turn clockwise as counterclockwise. In 2025, [a study](https://doi.org/10.1093/mnras/staf292) of one deep James Webb image counted 158 against 105. One proposed explanation was that our universe sits inside a spinning black hole. We checked whether the excess is there in other galaxies. It is not.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/galaxy-spin-dark.png">
  <img src="assets/galaxy-spin-light.png" alt="Share of spirals turning clockwise in seven deep Webb fields. Every field sits near 50%, and the same field the claim came from gives 48%. The 2025 claim stands apart at 60%.">
</picture>

- **The same field is even.** Counting every clear spiral there gives 156 clockwise and 168 counterclockwise.
- **So are six others,** and so are 164,375 nearby spirals on both halves of the sky.
- **The excess came from the list.** The directions on it are right, but it holds 65% of the clear clockwise spirals in its area and only 48% of the counterclockwise ones. We do not know why.
- **The method cannot pick a side.** It scores each galaxy and its mirror image the same way, and the directions stayed sealed until the rules were written.
- **The black hole idea is not ruled out.** It has lost this piece of evidence. A parent black hole that hardly spins would leave nothing to see.

[Full story, data and code](galaxy-spin/README.md), [paper (PDF)](galaxy-spin/paper/main.pdf), and a [two-page note (PDF)](galaxy-spin/paper/rnaas.pdf).

### 4. Asteroids pushed sideways

Sunlight and heat can push a small asteroid, but only within the flat plane of its orbit. We checked 6,803 near-Earth asteroids, most of them small, for a push out of that plane. Four that were on no list have one, and three more may. The best-known explanation is gas leaking from hidden ice, too thin to see.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/sideways-blind-dark.png">
  <img src="assets/sideways-blind-light.png" alt="2021 ER in photos from Texas and Tenerife. The orbit with a sideways push lands on it, 0.5 and 0.6 arcseconds off. The best orbit without one misses by 3.6 and 4.1 arcseconds.">
</picture>

- **It passed a prediction.** These photos of 2021 ER are public, but no positions from them were in the official record. The orbit with a push, worked out without them, lands on the asteroid. The best orbit without one misses, by 14 sigma. 2013 KS1 passed the same kind of test in [photos from May 2022](docs/dark-comets.md#the-best-evidence-photos-nobody-had-reported).
- **It takes very little.** 2021 ER weighs very roughly 2,000 tonnes, and the force on it is about the weight of a paperclip. Losing a gram of gas every minute and a half would do it.
- **Others rarely do this.** We ran the same test on 867 other asteroids. Seven scored above 5 sigma, and five of those collapsed when one night or observatory was removed. The two that held up were 2013 KS1 and 2015 WN1, which is how we found them.
- **Bad clocks are not the cause.** We took out the clock errors that [another team measured](https://skydex.org/asteroid-station-time-offsets) at 135 observatories. The pushes got stronger, not weaker.
- **The weak point.** 2021 ER leans on one observatory, Mount Lemmon in Arizona. We checked that telescope's clock against 19 other fast asteroids, and it is good to about half a second. To fake the push it would have to be off by 10 to 18.
- **Why it matters.** Nobody is sure what drives dark comets, and few are known. In 2026 one of them turned out to have [a faint tail](https://phys.org/news/2026-07-asteroid-unexplained-orbital-shift-dark.html), and a study of another found it [too warm for ice](https://doi.org/10.1016/j.icarus.2026.117361).
- **The next test.** On 10 March 2028, 2007 EG should be 0.8 arcseconds east of NASA's current prediction. 2017 RH16 comes back even sooner, in November 2027, but it will be very faint.

[Full story, with the weak points](docs/dark-comets.md), and [the data](data/sideways).

### 5. One star that looks like two

HD 31412 is a Sun-like star 117 light-years away with a red dwarf, HD 31412 B, beside it. NASA's TESS telescope watched them for the first time in late 2026. Every 3.3 days the light drops by 0.16%, and the missing light is at the red dwarf.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/eclipses-dark.png">
  <img src="assets/eclipses-light.png" alt="Left: the missing light is centred on the red dwarf, not the bright star. Middle: two sets of eclipses with the same depth and shape. Right: dips alternate between about 12 minutes late and 12 minutes early.">
</picture>

- **Two stars, not a planet.** The dips alternate early and late, which one orbiting object cannot do. Two similar stars on a slightly oval orbit fit to within about a minute.
- **It was too bright all along.** The red dwarf gives out nearly three times the light expected for its colour. A second star explains most of that.
- **Gaia sees two as well.** The new Gaia DR4 catalogue flags the red dwarf as a likely pair, from two sets of lines in its light. Only 2% of similar stars get that flag. It gives no orbit.
- **So does Keck.** Public spectra from 2017 show lines twice as wide as normal, as two stars moving 22 km/s apart would make. One star spinning very fast could do it too, but TESS sees no sign of that.
- **That makes four.** The bright star already had a close companion, so this would be a system of four stars.
- **Found twice.** [Toukir Dosani](https://doi.org/10.5281/zenodo.25687887) published the same eclipses on 27 December 2026, three days before us. We had not seen that note, and both got 6.64 days. The Keck evidence above is our addition.

Its speeds, measured from Earth, would confirm it and give the masses. [Two-page write-up (PDF)](docs/hd-31412-b.pdf), and [how it was done](docs/eclipses.md).

### 6. Fresh marks on the Moon

NASA's Lunar Reconnaissance Orbiter has photographed the same ground many times since 2009. We compared old and new photos of about 265 km² where the Soviet probe Luna 13 landed in 1966. Something hit the ground there between 9 October 2020 and 1 May 2021. It left a bright point about 3 metres across with a dark halo.

<p align="center"><img src="assets/moon-crater.jpg" width="60%" alt="Six photos of one spot on the Moon. The ground is plain in 2013, 2018 and 2020. From May 2021 there is a bright point with a dark halo."></p>

No pit can be made out yet, so it is a probable crater, not a certain one. Around it, 49 dark marks have appeared too, most of them 5 to 15 metres across. They are most likely soil stirred up by smaller hits.

<p align="center"><img src="assets/moon-marks.jpg" width="80%" alt="Four patches of the Moon, each in five photos. In every row a dark spot is missing from the first three photos and present in the last two."></p>

*Four of the 49. Each row is one patch of ground, and red marks the photos where the new spot is there.*

- **They appear once and stay.** Each mark is missing from every earlier photo and present in every later one.
- **Few can be chance.** The same test on 2,160 random patches suggests about one false mark in the list.
- **Possibly already known.** NASA's public list of new craters has nothing within 100 km. The camera team has counted many more since, but we found no list of where they are. [How it was done](docs/moon.md), and [the full list](data/moon/new_marks.csv).

### 7. A planet candidate on the wrong orbit

[Salinas et al. (2025)](https://doi.org/10.1093/mnras/staf347) list something crossing the Sun-like star TIC 4809705 every 4.461 days. Folding the starlight at that period shows nothing. Folding it at 1.4645 days shows a clean dip of about 0.3%.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/candidate-dark.png">
  <img src="assets/candidate-light.png" alt="Left: brightness folded every 1.4645 days shows a clear V-shaped dip of 0.3 percent. Right: the same data folded every 4.461 days is flat.">
</picture>

- **Repeatable.** A blind search returns the same period in every sector tested: 8, 9, 35, 62, 89, 99 and 110, from 2019 to 2026.
- **Independent.** Light curves from NASA's SPOC pipeline and MIT's QLP pipeline agree.
- **On target.** The missing light peaks on the star's own pixel.
- **The method works.** The same test recovers 104 of the 122 candidates in the table. [Details](docs/methods.md).

**What is it?** Still open. The dip is V-shaped, and alternate dips may differ in depth (about 3σ). Both would fit two stars eclipsing each other better than a planet. A faint star 3.6 arcseconds away could also be the source. Gaia DR4 lists no orbit or eclipses for the main star.

### 8. The eclipses in between

TIC 35349987 is a red dwarf 266 light-years away that loses up to a fifth of its light for about two hours at a time. The [TESS Eclipsing Binary Catalogue](https://tessebs.villanova.edu/) lists one eclipse every 42.96 days. There is another one in the middle, so the orbit takes 21.48 days.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/long-orbit-dark.png">
  <img src="assets/long-orbit-light.png" alt="Six eclipses from 2019 to 2026, all the same shape. The listed orbit accounts for the first three but not the last three.">
</picture>

- **Why it was missed.** The first eclipse in between fell in a gap in the data in 2019. Three later ones were seen.
- **It passed a prediction.** Five eclipses set the orbit. A sixth, in 2026, came within a minute of the time they gave.
- **Why it matters.** Few red dwarf pairs are known with orbits this long. Stars this far apart barely disturb each other, which makes them good for measuring how big red dwarfs really are.

Gaia DR4 flags the star as a likely pair but gives no orbit. Two identical stars on an almost perfectly round 42.96-day orbit would look the same, though that is unlikely. [How it was done](docs/long-orbit.md).

### 9. Dating a photo that never had a date

Skylab photo [SL3-121-2332](https://eol.jsc.nasa.gov/SearchPhotos/photo.pl?mission=SL3&roll=121&frame=2332) shows the Tuamotu atolls. NASA's 1973 log and its database give no date. But the pattern of islands shows where the camera was, and two Skylab passes fit closely: 2 September and 20 August. Earlier frames on the same roll show the aftermath of an earthquake on 28 August and a storm that formed on 1 September. If the roll is in order, it was 2 September.

<p align="center"><img src="assets/skylab-tuamotu.jpg" width="80%" alt="Left: Skylab's photo of atolls. Right: the same photo with today's coastlines drawn over it in red. They line up."></p>

*Left, the photo. Right, today's coastlines drawn on it from the calculated position.* It was first checked as a lead for a nuclear test seen from orbit, because Skylab passed 794 km from the *Pallas* test 22 minutes after it. That pass does not fit the photo. [How it was worked out](docs/skylab.md).

### 10. Fifty-two pulsating stars

These stars brighten and dim every 27 minutes to 5 hours. None is listed in the [AAVSO International Variable Star Index](https://vsx.aavso.org/) within about 2 arcminutes. SIMBAD does not list any as a confirmed pulsator, though it suspects one (HD 47061). For eight of them, Gaia DR4 independently puts the chance of a common pulsating type, delta Scuti, above half. Eleven already appear in studies of pulsating or variable stars, and the list names those papers. For the other 41, no paper linked in SIMBAD has a title about pulsation or variability that points to a detection, but we did not read them all. The list is in [`data/pulsator_candidates.csv`](data/pulsator_candidates.csv).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/pulsators-dark.png">
  <img src="assets/pulsators-light.png" alt="Six example light curves, with rhythms from 4.4 hours down to 27 minutes.">
</picture>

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
| Measure the shaking in a lunar eclipse (needs `pip install -e ".[moonquakes]"`) | `python scripts/eclipse_shaking.py` |
| Compare the shaking with the ground temperature (same install) | `python scripts/shaking_and_temperature.py` |
| Find the same moonquake in seven eclipses (same install) | `python scripts/repeating_quakes.py` |
| Test whether the quakes crossed the ground (same install) | `python scripts/ground_or_creak.py` |
| Follow one spot on the Moon since 2009 (needs `pip install -e ".[moon]"`) | `python scripts/moon_spot.py 19.2329 297.7258 --reference M107285914RC` |
| Date the Skylab photo, offline | `python scripts/date_photo.py` |
| Fit the orbit of Hogmanay and test its prediction, offline (`--stack` adds up the 2021 pictures, about 330 MB) | `python scripts/distant_world.py` |
| Fit the orbits of the other six candidates, offline | `python scripts/worlds.py` |
| Measure the sideways push on seven asteroids, offline (`--nasa` asks NASA's Horizons for every position) | `python scripts/sideways_push.py` |
| Recompute every galaxy spin result, offline (needs `pip install -r galaxy-spin/requirements.txt`) | `python galaxy-spin/reproduce.py` |
| Time the eclipses of HD 31412 B | `python scripts/time_eclipses.py 262501618 --sector 110 --spacing 3.3192 --first 4346.07 --skip 3` |
| Time the eclipses of TIC 35349987, and test the orbit | `python scripts/long_orbit.py` |
| Compare the lines of HD 31412 B with other red dwarfs (downloads about 220 MB) | `python scripts/keck_lines.py` |
| Find clicks in a day of Mars sound | `python scripts/mars_clicks.py 1916` |
| Search a few hundred stars | `python scripts/search_sector.py --sector 110 --limit 200` |
| Search a whole sector (streams about 21 GB) | `python scripts/search_sector.py --sector 110` |
| Repeat the audit of the published table | `python scripts/audit_table.py data/salinas2025_table3.csv` |
| Name a passing asteroid | `python scripts/identify_asteroid.py 84.93524 5.34354 "2026-11-20 23:04"` |
| Redraw every figure, offline | `python scripts/make_figures.py` |

<details>
<summary><b>What is in the repository</b></summary>

```text
space/           the library: archives, light curves, search, catalogues, asteroids, spacecraft passes, Moon photos, moonquakes, distant worlds, sideways pushes
scripts/         command-line tools built on it
data/            results, plus the small files behind each figure
docs/            methods and weak points, the eclipse shaking, the worlds beyond Neptune, the dark comets, the eclipsing star, the Moon marks, the Skylab photo, and smaller notes
galaxy-spin/     the galaxy spin study: paper, every spin direction, code and frozen plans
tests/           offline tests on synthetic stars with known answers
assets/          figures in light and dark versions
```

</details>

## Limits

- **Shallow dips are often missed.** In a test with fake planets, the search found 37 of 40 deep dips (0.3–1%), 29 of 40 medium ones (0.1–0.3%) and only 16 of 40 shallow ones (0.03–0.1%).
- **"Not in a catalogue" is not "new".** The pulsating stars were checked against VSX, SIMBAD and Gaia DR4, and against the titles of 578 papers, but not the text of each one.
- **TESS pixels are large.** Each covers 21 arcseconds, so a signal can come from a neighbouring star.
- **The analysis was written with an AI assistant.** Check anything here before relying on it.

## Next

- [ ] Ask a moonquake expert which parts of the eclipse shaking are new
- [ ] Get the seven candidate worlds seen again by a large telescope
- [ ] Follow up about 40 more moving dots seen on only two nights
- [ ] Get 2017 RH16 seen in November 2027, and 2007 EG in March 2028
- [ ] Get speeds for HD 31412 B and TIC 35349987, to weigh their stars
- [ ] Ask for the 2025 galaxy list's selection steps, to learn why it is lopsided
- [ ] Compare more of the Moon
- [ ] Look for a sharper photo of the new crater
- [ ] Look for other undated photos the same method can date
- [ ] Offer the photo's date to NASA's archive
- [ ] Extend the search to uncrewed weather satellites, which watched the Pacific during the French tests
- [ ] Work out whether TIC 4809705 is a planet candidate or an eclipsing binary
- [ ] Share the orbit correction with the authors and ExoFOP
- [ ] Review the 18 unmatched candidates one at a time
- [ ] Read the papers on the 41 pulsating stars with no known study, then submit any new ones to AAVSO
- [ ] Search Gaia DR4 for new stars

## Licence

The code is under the [MIT licence](LICENSE). The data, text and figures in `galaxy-spin/` are under [CC BY 4.0](galaxy-spin/LICENSE-DATA.md). Photos, catalogues and other material from the sources below keep their own terms.

## Credits

Inspired by Ankit Panda's [investigation of an Apollo 8 photograph](https://panda.substack.com/p/verifying-if-apollo-8s-crew-saw-chinas) and its [open code](https://github.com/ankitpanda/Apollo8CHIC8).

Historical orbits come from [Jonathan McDowell's archive](https://planet4589.org/space/elements/), Gemini transcripts from [NASA](https://www.nasa.gov/history/mission-transcripts-mercury-gemini-and-apollo/), Gemini photographs from [March to the Moon](https://tothemoon.im-ldi.com/gallery/gemini), Skylab photographs from [NASA's astronaut photo archive](https://eol.jsc.nasa.gov/), coastlines from [OpenStreetMap](https://www.openstreetmap.org/copyright) contributors (ODbL), and test times from Wikipedia's lists of [French](https://en.wikipedia.org/wiki/List_of_nuclear_weapons_tests_of_France) and [Chinese](https://en.wikipedia.org/wiki/List_of_nuclear_weapons_tests_of_China) tests.

The 2017 spectra come from the [Keck Observatory Archive](https://koa.ipac.caltech.edu/), operated by the W. M. Keck Observatory and the NASA Exoplanet Science Institute (NExScI) under contract with NASA. The observing program was led by M. Veyette.

The Apollo 14, 15 and 16 seismic records come from [EarthScope](https://doi.org/10.7914/SN/XA_1969), in the archive restored by [Nunn and others (2022)](https://doi.org/10.3847/PSJ/ac87af). The Apollo 17 recordings come from [CaltechDATA](https://data.caltech.edu/records/d7mk4-f8t44), prepared by [Civilini and others (2023)](https://doi.org/10.1029/2022JE007704).

The pictures of Hogmanay and the other six candidates come from the [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/), taken with the Dark Energy Camera on the Víctor M. Blanco 4-metre Telescope for programmes led by J. Peña (2019B-1010) and D. Trilling (2019A-0337). They were checked against lists from the [Minor Planet Center](https://minorplanetcenter.net/), and measured with stars from Gaia and Pan-STARRS.

The sightings of the seven asteroids come from the [Minor Planet Center](https://minorplanetcenter.net/), and the orbits from [NASA/JPL Horizons](https://ssd.jpl.nasa.gov/horizons/). The photos come from the [ESA NEO Coordination Centre](https://neo.ssa.esa.int/), which took them with its Optical Ground Station and with [Las Cumbres Observatory](https://archive.lco.global/) (proposal TSO2026A-020), from the [Zwicky Transient Facility](https://www.ztf.caltech.edu/), from the [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/) (Dark Energy Camera, Young Supernova Experiment, proposal 2021A-0275) and from the [Canadian Astronomy Data Centre](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/) (Canada-France-Hawaii Telescope, program 17BH99). The clock errors come from [Wentao Li, Samir Mohammad and Mithil Salunkhe](https://skydex.org/asteroid-station-time-offsets), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

The galaxy images come from the James Webb Space Telescope (NASA/ESA/CSA), through the [DAWN JWST Archive](https://dawn-cph.github.io/dja/) and [COSMOS-Web](https://cosmos.astro.caltech.edu/), and from the [DESI Legacy Imaging Surveys](https://www.legacysurvey.org/). The classifier learned from the volunteers of [Galaxy Zoo](https://www.galaxyzoo.org/). The [paper](galaxy-spin/paper/main.pdf) credits each survey.

Moon photographs come from the Lunar Reconnaissance Orbiter Camera (NASA/GSFC/Arizona State University), found through the [Orbital Data Explorer](https://ode.rsl.wustl.edu/moon/).

The star search uses public data from NASA's TESS mission, held at the [Mikulski Archive for Space Telescopes](https://archive.stsci.edu/), including [TESS-SPOC](https://doi.org/10.17909/t9-wpz1-8s54) and QLP light curves. It also uses the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/), [ExoFOP](https://exofop.ipac.caltech.edu/tess/), the [AAVSO VSX](https://vsx.aavso.org/), the [TESS Eclipsing Binary Catalog](http://tessebs.villanova.edu/), [SIMBAD](https://simbad.cds.unistra.fr/simbad/) and [JPL Solar System Dynamics](https://ssd.jpl.nasa.gov/). The candidate table is transcribed from Salinas et al. (2025), [MNRAS](https://doi.org/10.1093/mnras/staf347), [arXiv:2502.07542](https://arxiv.org/abs/2502.07542).
