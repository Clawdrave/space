# The Moon shook during eclipses

**In short.** When the Earth's shadow crossed the Apollo landing sites in the 1970s, the ground there shook more than usual. It shook as the shadow arrived and again as sunlight returned, and went almost quiet in between. There is also a [three-page write-up (PDF)](moon-eclipse-shaking.pdf).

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

## Apollo 17

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/apollo17-shaking-dark.png">
  <img src="../assets/apollo17-shaking-light.png" alt="Shaking at Apollo 17 rises to about four times normal in November 1976 and five times in April 1977, while the Earth hides the Sun. Six other months stay near normal.">
</picture>

- **It is real ground motion.** Waves cross between neighbouring geophones at about 40 m/s. An electrical fault would reach them all at once.
- **It comes from all around.** The waves run both ways, slightly more from the south. The abandoned lander, 187 m to the east, cannot be the main source.
- **It resembles sunset.** On one geophone, over two lunar days, shaking at 6 to 9 Hz rose to about 1.6 times normal before sunset and fell to about half through the night ([table](../data/moonquakes/apollo17_two_lunar_days.csv)). In the same band the eclipses reached 2.7 and 4.3.

## What was already known

Small moonquakes set off by heating and cooling have been known since the 1970s ([Duennebier and Sutton 1974](https://doi.org/10.1029/JB079i029p04351)). [Larose and others (2005)](https://doi.org/10.1029/2005GL023518) showed that the faint hum at Apollo 17 depends on sunlight, and found waves at a similar speed. What may be new is the shaking during eclipses, and its two bursts.

## What is still open

- **Is it new?** Seven related papers, read in full, do not mention eclipses. We could not read the full 1974 paper, Duennebier's 1976 papers or a 2017 re-analysis of the Apollo 17 data. An earlier report may exist.
- **Ground or equipment?** The Apollo 14, 15 and 16 seismometers had thermal covers and cables that may creak as they warm and cool. The Apollo 17 geophones are the evidence that the ground moves too.
- **Why?** Fast temperature change fits the timing best. We have not compared the shaking with a model of the surface temperature.
- **Why is Apollo 16 so strong?** It could be the ground, the instrument, or both.

## Repeat it

```sh
pip install -e ".[moonquakes]"
python scripts/eclipse_shaking.py
python scripts/eclipse_shaking.py --apollo17
```

The first takes about a minute, the second one to two. Add `--all --out data` to the first to redo every eclipse, which can take half an hour because the archive is slow. The sunset table and the Apollo 17 chart were made with the same filters in separate working code that is not in this repo.
