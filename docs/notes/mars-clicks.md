# Clicks on Mars that ignore the wind

The Perseverance rover carries a microphone. In 2025, [Chide and colleagues](https://www.nature.com/articles/s41586-025-09736-y) found 55 tiny electric sparks in its recordings, most of them during dust devils and gusts. We searched 38.7 hours of long recordings, up to December 2026, including 10.9 hours from after the two Martian years that study covered.

We were hoping for more sparks. We found 53 sharp **clicks**: a jump in less than a tenth of a millisecond, then a smooth recovery over about ten. That jump and recovery look like part of the spark signal in the study. But these clicks behave differently.

- **They ignore the wind.** Only 12 of the 53 came in the windiest third of recording time. Sparks should cluster there.
- **They keep a steady rate.** About 1.2 an hour in the first two Martian years and 1.7 since, which is the same within the uncertainty.
- **They go both ways.** 28 jump up and 25 jump down.

**What are they?** Not known. Radiation hitting the microphone or its electronics would fit a steady, windless rate, but we have not shown that. Quiet clicks are also harder to hear in strong wind, which hides some of them. A few of the 53 may be real sparks, and some may already be among the study's 55.

The list is in [`data/mars/clicks.csv`](../../data/mars/clicks.csv). To hear for yourself where they fall in one day's recordings:

```sh
python scripts/mars_clicks.py 1915 1916
```

Recordings made during helicopter flights and tests of the rover's machinery are left out. Sound data: NASA/JPL-Caltech/LANL/CNES/CNRS, from the [PDS Geosciences Node](https://pds-geosciences.wustl.edu/missions/mars2020/supercam.htm).
