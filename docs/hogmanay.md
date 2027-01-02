# Hogmanay: a candidate world beyond Neptune

**What it is.** A small, probably icy body that goes around the Sun about every 289 years. It is in the Kuiper Belt, the ring of leftovers from the birth of the planets that also holds Pluto. **Hogmanay is our nickname, not an official name.** It is the Scottish word for New Year's Eve, the day in 2026 when we found it on the fourth night and knew the orbit held. It has not been submitted to the Minor Planet Center, which keeps the official list, and it is not officially confirmed. There is also a [three-page write-up (PDF)](hogmanay.pdf).

| | |
| --- | --- |
| Average distance from the Sun | 43.68 ± 0.05 au (1 au is the distance from the Earth to the Sun) |
| Closest and farthest | 37.4 and 49.9 au |
| Shape and tilt of the orbit | eccentricity 0.143, tilted 4.66° |
| Brightness | about magnitude 24.8, some 25 million times too faint for the naked eye |
| Colour | red (g - r is about 1.0) |
| Size | roughly 50 to 100 km across, guessed from its brightness |

The ± covers the measuring errors only.

## How it turned up

The Dark Energy Camera in Chile photographed the sky around Neptune on 1 and 2 September 2019, and nearby sky in 2021 and 2022. Other teams took those pictures for their own projects, and they are now public.

Hogmanay is too faint to see in any one of them. So we added pictures together, sliding each one to follow a moving object. Stars and noise cancel out, and something moving at the right speed builds up into a dot. We tried 364 speeds on 12 of the camera's 61 chips, and ran the same search backwards to see how often noise alone makes a dot.

## Why we think it is real

- **It is there on all four nights.** Each time it stands 25 to 27 times above the noise.
- **One orbit fits everything.** The 14 positions, spread over three years, miss it by 0.04 arcseconds on average.
- **It passed a prediction.** Before looking at 2022, we used 2019 and 2021 to work out where it should be: somewhere on a very thin line. It was 0.2 arcseconds from that line, with the expected speed and brightness. With the final measurements, the misses are 0.02 to 0.08 arcseconds.
- **It vanishes when run backwards.** Adding the 2021 pictures along the path gives a dot 26 times the noise. Adding them the opposite way gives nothing at that spot.
- **A second program sees it too.** The code in this repo was written separately from the code used in the search, and gives the same orbit and the same dot.

## Is it new?

On 31 December 2026 it matched nothing in:

- the Minor Planet Center's list of 10,437 distant objects (the nearest in the sky was over 700 arcseconds away)
- its file of sightings nobody has identified, which has about 1.2 million in this part of the sky since 2013
- the 110 objects published by DEEP, the survey that took the 2021 and 2022 pictures

The teams who took the pictures may have seen it and not said so yet.

**We posted it first, and someone else has now posted it too.** This page went public on 31 December 2026 at 17:06 UTC. About 18 hours later, Frank Liao posted the same object as [DSO0192](https://github.com/dexes-org/skydex/blob/main/findings/dso0192-tno-36-56-au-2019.md), from the two 2019 nights. Two separate searches landing on the same dot is a good sign that it is real.

## Two known worlds, seen years earlier

The same pictures also show two objects that were only discovered in 2025. They pin down their orbits much better.

| Object | Seen here | Track before | Track now |
| --- | --- | --- | --- |
| 2025 NP562 | 10 September 2021 | 75 days | 1,465 days |
| 2025 NU562 | 1 and 2 September 2019 | 58 days | 2,188 days |

For 2025 NU562 there is nothing yet between 2019 and 2025. The place, direction and speed all match, so we are confident, but a sighting from the years between would settle it. Three more objects were listed here until 2 January 2027. Others had already posted early sightings of them.

Positions are in [`earlier_sightings.csv`](../data/distant/earlier_sightings.csv).

## What is still open

- **Nobody has checked the full orbit.** A big telescope could. On 15 September 2027 it should be at RA 359.790°, Dec -0.985°, to within about 7 arcseconds.
- **Its size is a guess.** It depends on how much light the surface reflects, which is not known.
- **There are more.** We have since searched the rest of the camera and found [six more candidates](other-worlds.md).

## Repeat it

```sh
python scripts/distant_world.py
python scripts/distant_world.py --stack
```

The first works offline and takes a few seconds. It fits the orbit, then hides 2022 and predicts it. The second also downloads the 65 pictures from 10 September 2021 (about 330 MB) and adds them up. The wide search that first found it is not included.

The [14 positions](../data/distant/hogmanay.csv) come with a list of [all 378 pictures](../data/distant/hogmanay_pictures.csv) behind them. Each position is a sum of 20 to 48 pictures of two minutes each. The time given is the middle of a real exposure near the middle of the set. Positions are tied to Gaia DR3 stars and brightness to Pan-STARRS.

## Where the pictures come from

[NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/), Dark Energy Camera on the Víctor M. Blanco 4-metre Telescope, Cerro Tololo. Programmes 2019B-1010 (PI: J. Peña) and 2019A-0337 (PI: D. Trilling).
