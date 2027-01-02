# Data

Spin is `1` for clockwise (arms like the letter Z, north up, east left) and `-1` for counterclockwise. Positions are in degrees (J2000).

| File | Rows | What it holds |
| --- | --- | --- |
| `jwst_spirals.csv` | 3,917 | The main sample: clear spirals in seven deep Webb fields |
| `jwst_spirals_looser_cut.csv` | 6,588 | The same with the original, looser cut. `primary_cut` marks the main sample |
| `jwst_plain_method_only.csv` | 7,625 | Spirals picked and measured by the fixed formula alone |
| `published_list_check.csv` | 345 | Every galaxy listed in the 2025 paper, with our directions beside the published ones |
| `mosaic_objects.csv` | 3,385 | Objects in the JADES mosaic, used to test the public code |
| `nearby_spirals.csv.gz` | 164,375 | The nearby sample |
| `galaxy_zoo1_demo.csv.gz` | | Human votes and another team's network on the same survey, used to show how human bias can look like a dipole |

Columns that need explaining:

- `z_kind`: how the distance was measured. `spec` is from a spectrum, `phot` from a published fit to the colours, `colour` from our own match to galaxies of similar colour.
- `r50_arcsec`: radius holding half the light.
- `winding_q`: the network's score, from 0 (surely counterclockwise) to 1 (surely clockwise).
- `plain_short`, `plain_long`: the fixed formula's score in the shorter and longer wavelength band. Positive is clockwise.
- `on_published_list`, `in_colour_area`: whether the galaxy is on the 2025 list, and whether it lies in the area with the three colours that study used.
- `code_views`, `code_views_fixed`: what the public code said for eight views of the galaxy, as written and with one line changed. The first four are quarter turns, the last four are mirror images. `+` is clockwise, `-` counterclockwise, `0` no answer.
- `counted_in_paper`: whether the entry is one of the 263 in the 2025 total.
