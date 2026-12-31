# TIC 35349987: a red dwarf pair with a 21.48-day orbit

**Star.** TIC 35349987, UCAC4 172-123885, Gaia DR3 and DR4 5881578006761240448, at 14 59 07.3 -55 39 49 (J2000). It is a red dwarf 266 light-years away (parallax 12.25 mas, G = 12.3).

## How it turned up

Gaia DR4 flags some stars as having two sets of lines in their light. We took 837 flagged stars, mostly within 160 light-years with cooler ones out to 270, and removed those with a Gaia orbit or eclipses. That left 515, of which 341 had enough two-minute TESS data to search. Every one with clean, sharp eclipses was already known. This one had the wrong orbit.

## The eclipses

| Orbit | Sector | Middle (BJD - 2,457,000) | Minutes from the fit | On the listed 42.96-day orbit? |
| --- | --- | --- | --- | --- |
| 0 | 11 | 1604.2570 | 0.0 | yes |
| 2 | 12 | 1647.2124 | 0.0 | yes |
| 34 | 38 | 2334.4985 | -0.3 | yes |
| 35 | 38 | 2355.9764 | +0.1 | **no** |
| 69 | 65 | 3086.2181 | 0.0 | **no** |
| 117 | 101 | 4117.1469 | -0.7 | **no** |

- **Period: 21.4777 days**, from the first five. The sixth was kept back as a test.
- **Two in one sector.** Sector 38 shows two eclipses 21.478 days apart. That alone rules out a single eclipse every 42.96 days.
- **Same depth.** Those two are 19.6% and 19.5% deep. Depths differ between sectors because each measures the light of neighbouring stars differently.
- **It is this star.** In the 2026 images the missing light is centred within a tenth of a pixel, about 2 arcseconds. The brightest neighbour within 40 arcseconds is too faint to cause a dip this deep.
- **Nothing else in the orbit.** TESS covers the whole orbit, with no other dip above 0.6% that lasts an hour or more.

## What is still open

- **One eclipse or two?** On a 21.48-day orbit there is one eclipse per orbit. An oval, slightly tilted orbit does that: the stars line up on one side and miss on the other. The other choice is two almost identical stars on a 42.96-day orbit so round that the eclipses are evenly spaced to within about a minute. For ordinary oval orbits, chance would do that about once in 2,000 times. Speeds would settle it.
- **The masses and sizes are not known.** Nobody has measured the speeds.
- **The last eclipse uses raw images.** Their times are corrected for the middle of the camera chip, so the script corrects them again for the star. The catalogue's own file puts this eclipse about 5 minutes earlier than the raw images do. Its clock matches for the older sectors, and we do not know why it differs here.
- **Earlier reports.** We found no other period in the AAVSO index (which lists it only as a rotating star), Gaia DR4 or a web search.

## Next eclipses

12 January 2027 at 08:00, 2 February at 19:30 and 24 February at 06:55 UTC, to within about five minutes. Those are for the centre of the Solar System. Seen from Earth they can shift by up to seven minutes.

## Repeat it

```sh
python scripts/long_orbit.py
```

It takes under a minute. The table is in [`data/eclipses/tic35349987.csv`](../data/eclipses/tic35349987.csv).
