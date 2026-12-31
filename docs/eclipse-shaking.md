# The Moon shook during eclipses

**In short.** When the Earth's shadow crossed the Apollo landing sites in the 1970s, the ground there shook more than usual. It shook as the shadow arrived and again as sunlight returned, and went almost quiet in between. Some of the same small quakes came back at one eclipse after another. There is also a [short write-up (PDF)](moon-eclipse-shaking.pdf).

## How it turned up

A chat with another AI model, GPT, suggested that the Apollo 17 geophones shook more during two eclipses. We measured it again from the raw recordings, then tested the idea on every eclipse from 1971 to 1977 at the Apollo 14, 15 and 16 stations.

## What was measured

- **Data.** Short-period seismometers at Apollo 14, 15 and 16 (EarthScope, network XA, channel SHZ), and four geophones at Apollo 17 ([CaltechDATA](https://data.caltech.edu/records/d7mk4-f8t44)).
- **Shadow.** For every minute, the fraction of the Sun hidden by the Earth, seen from each site.
- **Shaking.** The strength of the vibration in each minute, at 2 to 5, 5 to 10 and 10 to 20 Hz.
- **Comparison.** The same hours around full moon, one and two months before and after, skipping other eclipses.

## Total eclipses

Shaking at 10 to 20 Hz in shadow, divided by shaking outside it on the same day:

| Station | Total eclipses | Middle value | Range | Ordinary months |
| --- | --- | --- | --- | --- |
| Apollo 14 | 8 | 2.2 | 1.12 to 2.51 | 0.86 to 1.11 (51 records) |
| Apollo 15 | 5 | 1.8 | 1.41 to 1.86 | 0.98 to 1.04 (46 records) |
| Apollo 16 | 5 | 5.2 | 4.08 to 5.82 | 0.87 to 1.17 (42 records) |

- **Every total eclipse beats every ordinary month** at the same station. The weakest, Apollo 14 in February 1971, only just does. The same is true at 2 to 5 Hz, and in 17 of 18 cases at 5 to 10 Hz.
- **Two bursts in all 18 records**, not only in the average.
- **Deeper eclipses tend to shake more** (rank correlation 0.63, 34 records). Those that hid less than about a third of the Sun mostly did little.

Every record is in [`data/moonquakes/eclipses.csv`](../data/moonquakes/eclipses.csv).

## Dark, cold or change?

The shaking could follow the dark, the cold, or how fast the ground changes temperature. We worked out the surface temperature in every minute from the sunlight and how heat moves through Moon soil ([Hayne and others 2017](https://doi.org/10.1002/2017JE005387)). Then we compared each idea with the shaking, using only the hours in shadow and the half hour after. A score of 1 is a perfect match in rank order, and 0 is none.

| Station | Speed of change | Dark | Cold |
| --- | --- | --- | --- |
| Apollo 14 (8 eclipses) | **0.62** | −0.22 | −0.35 |
| Apollo 15 (5) | **0.77** | 0.00 | −0.18 |
| Apollo 16 (5) | **0.74** | −0.17 | −0.30 |

- **Change wins in all 18 records.**
- **Real thermometers agree.** Two sensors lying on the ground at Apollo 15 were read about 100 times around each of two eclipses in 1974 ([data](https://pds-geosciences.wustl.edu/missions/apollo/a15_17_hfe_concatenated.htm)). They fell by more than 200 °C. Their speed of change scores 0.80 to 0.87. Dark and cold score between −0.14 and 0.11.
- **The shaking runs a little late.** Its middle comes about 10 minutes after the middle of the cooling, and about 18 minutes after the middle of the warming.
- **Cooling shakes more.** The first burst is the stronger in 16 of 18 records, although the ground warms faster than it cools.
- **It does not tell ground from equipment.** A thin sheet, such as the cover on the sensor, would change temperature at nearly the same times and fits about as well.

Every score is in [`data/moonquakes/shaking_and_temperature.csv`](../data/moonquakes/shaking_and_temperature.csv).

## The same quakes come back

Small moonquakes at one spot leave the same pattern of wiggles each time, like a fingerprint. We looked for patterns that turn up in more than one eclipse.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/repeating-quakes-dark.png">
  <img src="../assets/repeating-quakes-light.png" alt="Left: seven recordings from 1971 to 1975 with nearly identical wiggles. Right: the times this quake struck in each eclipse, mostly as sunlight returned.">
</picture>

*One source near Apollo 14. In January 1972 it struck about every ten minutes as sunlight returned.*

Each eclipse was matched only with fingerprints from other eclipses, over seven hours around full moon. A match means a correlation above 0.8 for ten seconds. Chance gives about as many upside-down matches as right-way ones, so the last column shows how many could be false.

| Station | Repeats in total eclipses | Repeats at ordinary full moons | Upside-down, in eclipses |
| --- | --- | --- | --- |
| Apollo 14 | 111 in 7 | 6 in 24 | 10 |
| Apollo 15 | 30 in 5 | 3 in 24 | 7 |
| Apollo 16 | 17 in 5 | 1 in 20 | 9 |

- **Strong at Apollo 14, good at Apollo 15, weak at Apollo 16**, where about half could be chance.
- **The match goes on.** The 16 seconds after the part used to find each fingerprint also match. The typical correlation was between 0.3 and 0.9, depending on the fingerprint. Random stretches gave about 0.05.
- **Not only in eclipses.** In a month of data from Apollo 15, its sources also struck on ordinary days between sunrise and noon.
- **Several fingerprints may be one source.** The 28 fingerprints are not 28 separate places.

Every match is in [`data/moonquakes/repeats.csv`](../data/moonquakes/repeats.csv).

## Ground or creak?

A creak right at the sensor should start at every pitch at once. Waves that cross loose, layered ground spread out, so some pitches arrive later. We added up the repeats of each quake, timed when four pitches first rose, and did the same with 300 made-up creaks for each one.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/arrival-by-pitch-dark.png">
  <img src="../assets/arrival-by-pitch-light.png" alt="Left: a quake at Apollo 15 starts later at higher pitches, while a made-up creak starts at every pitch at once. Right: all seven Apollo 15 quakes have longer delays than the made-up creaks. Apollo 14 and 16 are mixed.">
</picture>

- **Apollo 15: through the ground.** In all seven fingerprints that could be timed, low pitches came first. The delay was longer than in at least 97% of the made-up creaks, whether a start was set at 15, 25 or 40% of the peak.
- **Apollo 14 and 16: unclear.** Some show the delay at some settings, but none at all three. The source in the chart above is from Apollo 14.
- **It does not clear the landers.** The quakes could start at the old lander or other gear nearby and then cross the ground. A [2023 study](https://doi.org/10.1029/2022JE007704) traced regular morning quakes at Apollo 17 to its lander.
- **The slower sensors did not help.** Adding up as many as 59 repeats showed nothing on them, so there is no direction. They are probably not sensitive enough at these pitches.

Some of the seven may share a source. The made-up creaks are simple, and a cover that rattled for a second could look different. Every delay is in [`data/moonquakes/arrival_by_pitch.csv`](../data/moonquakes/arrival_by_pitch.csv).

## Apollo 17

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/apollo17-shaking-dark.png">
  <img src="../assets/apollo17-shaking-light.png" alt="Shaking at Apollo 17 rises to about four times normal in November 1976 and five times in April 1977, while the Earth hides the Sun. Six other months stay near normal.">
</picture>

- **It is real ground motion.** Waves cross between neighbouring geophones at about 40 m/s. An electrical fault would reach them all at once.
- **It comes from all around.** The waves run both ways, slightly more from the south. The abandoned lander, 187 m to the east, cannot be the main source.
- **It resembles sunset.** On one geophone, over two lunar days, shaking at 6 to 9 Hz rose to about 1.6 times normal before sunset and fell to about half through the night ([table](../data/moonquakes/apollo17_two_lunar_days.csv)). In the same band the eclipses reached 2.7 and 4.3.

## What was already known

Small moonquakes set off by heating and cooling have been known since the 1970s ([Duennebier and Sutton 1974](https://doi.org/10.1029/JB079i029p04351)). [Larose and others (2005)](https://doi.org/10.1029/2005GL023518) showed that the faint hum at Apollo 17 depends on sunlight, and found waves at a similar speed. The 1974 paper also found that these quakes repeat with nearly identical signals every lunar month: 48 kinds at Apollo 14 and 245 at Apollo 15.

**Eclipses were known to set off moonquakes.** [Duennebier (1976)](https://ui.adsabs.harvard.edu/abs/1976LPSC....7.1073D/abstract) recorded six hours around one eclipse with the Apollo 17 geophones. He found about 25 fairly large moonquakes an hour as the ground cooled, then mostly small ones as sunlight returned, still far more than normal. He took it as confirmation that heat is the cause. The paper gives no date, but the times fit the eclipse of 25 May 1975. We read his paper only after measuring the shaking ourselves.

What may be new is the same shaking in 18 records from three other sites, its two bursts, the match with temperature, and quakes that return from one eclipse to the next.

## What is still open

- **Is the rest new?** Seven other related papers, read in full, do not mention eclipses. We could not read the full 1974 paper, Duennebier's 1972 thesis, a 1975 paper by Cooper and Kovach, or a 2017 re-analysis of the Apollo 17 data. They may report more.
- **Ground or equipment?** The Apollo 14, 15 and 16 seismometers had thermal covers and cables that may creak as they warm and cool. A creak at one fixed spot would also repeat exactly. The test above makes that unlikely at Apollo 15, but not at Apollo 14 or 16. The Apollo 17 geophones are the evidence that the ground moves too.
- **What moves?** Fast temperature change fits the timing. Whether soil slides, rocks crack or equipment creaks is not settled.
- **Why is Apollo 16 so strong?** It could be the ground, the instrument, or both.

## Repeat it

```sh
pip install -e ".[moonquakes]"
python scripts/eclipse_shaking.py
python scripts/eclipse_shaking.py --apollo17
python scripts/shaking_and_temperature.py
python scripts/shaking_and_temperature.py --measured
python scripts/repeating_quakes.py
python scripts/ground_or_creak.py
```

The first, third, fourth and fifth take about a minute, the others about two. Add `--all` to the fifth for the full test of repeats, about four minutes. Add `--all --out data` to the first to redo every eclipse, which can take half an hour because the archive is slow. The sunset table and the Apollo 17 chart were made with the same filters in separate working code that is not in this repo. The 10 and 18 minute delays, the thin sheet and the check of the slower sensors are not here either, nor is the search that picked the 28 fingerprints. The fingerprints are in [`fingerprints.npz`](../data/moonquakes/fingerprints.npz).
