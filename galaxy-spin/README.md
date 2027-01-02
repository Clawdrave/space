# Galaxies spin both ways equally

In 2025, [a study](https://doi.org/10.1093/mnras/staf292) of one deep James Webb image found that 60% of its spiral galaxies turn clockwise. That made headlines, because one proposed explanation was that our universe sits inside a spinning black hole.

**The excess does not hold up.** We measured 3,917 clear spirals in seven deep Webb fields, including the same one. They split **50.9% to 49.1%**. Another 164,375 nearby spirals are even too.

![Share of spirals turning clockwise in seven Webb fields, and the excess the other galaxies predict for the original field. Every field sits near 50%, far from the 60% claimed.](figures/deep_fields.png)

**Read it:** [full paper (PDF)](paper/main.pdf) · [two-page note (PDF)](paper/rnaas.pdf)

## Results

| | Clockwise | Note |
| --- | --- | --- |
| The 2025 study, one field (GOODS-S) | 60.1 ± 3.0% | 158 of 263 |
| **The same field, every clear spiral** | **48.1 ± 2.8%** | 156 of 324 |
| **Seven fields together** | **50.9 ± 0.8%** | 1,994 of 3,917 |
| Seven fields, beyond redshift 1 | 50.5 ± 1.2% | 1,648 galaxies |
| Nearby galaxies, both hemispheres | 49.9 ± 0.1% | 164,375 galaxies |

- **The main test.** Galaxies that were not on the 2025 list say GOODS-S should lean clockwise by −0.6 ± 1.9 points. The claim is +10.1 ± 3.0. By the rule we fixed before seeing any direction, the claim **collapses**.
- **How strong that is.** An excess of exactly 10 points is ruled out at 5.5 sigma. Counting the claim's own uncertainty as well, the two results differ by 3.0 sigma.
- **No direction in the sky.** Nearby, the share of clockwise galaxies shifts by less than about 0.6 points either way across the sky (95% confidence).

## Where the excess came from

We checked the published list galaxy by galaxy, after the main result was in.

- **The directions on the list are right.** We agree on all 190 listed galaxies we could classify.
- **The list is lopsided.** It has 65% of the clear clockwise spirals in its area but only 48% of the counterclockwise ones. Put the missing ones back and the count is 131 to 135.
- **The public software has a small bias.** It treats a galaxy and its mirror image differently because of [one line](tools/gap_marker.py). That adds 1 to 2.4 points, which is far too little to make 10.
- **Still unknown:** why the list is lopsided. It could be chance (about 1 in 150) or a selection step the paper does not mention. The 2025 version of the code is not public.

![Left: clear spirals on the 2025 list lean clockwise, the ones missing from it lean the other way, and together they are even. Right: the public code reports more than 50% clockwise on a perfectly even sky until one line is changed.](figures/list_and_code.png)

## How we kept ourselves honest

- **The classifier cannot prefer a direction.** Its counterclockwise score for a picture is its clockwise score for the mirror image, whatever it has learned.
- **The directions were sealed.** The cuts, the main test and the rules for the verdict were written first. The [frozen plans and their fingerprints](archive/README.md) are here. They were saved on our own computer and not in a public registry, so the timing rests on our word.
- **One check failed, and we say so.** In a first blind test, too few galaxies were clear enough to judge by eye. The cut was tightened, as the plan required, before any direction was opened. The original cut gives the same answer (50.3 ± 0.6%).
- **A second method agrees.** A [fixed formula](tools/plain_direction.py) with no training matches the network on 98% of the clear cases.

![Twenty spirals seen by Webb at redshifts 1 to 3, each labelled clockwise or counterclockwise.](figures/distant_spirals.png)

## What this does not show

- **It does not test the black hole idea itself.** The 60% excess can no longer be used as evidence for it. A parent black hole that spins slowly, or not at all, would leave nothing for this test to find.
- **Small effects are still possible:** up to about 3 points toward GOODS-S, and about 0.6 points nearby. A [2022 claim](https://doi.org/10.1093/mnras/stac2372) of a 0.5-point difference between hemispheres is too small for this sample to check.
- **Very distant galaxies are barely covered.** Only 10 clear spirals lie beyond redshift 3.
- **The second method is less precise.** Used alone for the main test, it gives −0.6 ± 2.6 to +5.2 ± 3.0 points, depending on how strict the cut is.
- **It has not been peer reviewed or repeated by another group.** An AI assistant wrote the code and made the blind checks by eye, directed by Clawdrave.

## Check it yourself

Every number, table and figure comes from the files in `data/`. This takes under a minute and needs no downloads:

```sh
pip install -r requirements.txt
python reproduce.py
```

| Folder or file | What is in it |
| --- | --- |
| [`data/`](data/README.md) | Position, distance and spin of every galaxy used |
| `reproduce.py`, `spinlib.py`, `plots.py` | The statistics, tables and figures |
| `numbers.json`, `tables/` | Every result |
| `figures/` | Figures as PDF and PNG |
| `paper/` | Both papers, with LaTeX source |
| `tools/` | The fixed formula, and a small demonstration of the one-line bias. Both run on their own |
| [`archive/`](archive/README.md) | Frozen plans, fingerprints, and the original scripts that handled the images |

Starting again from the images takes hundreds of gigabytes of downloads and a graphics card. The scripts in `archive/` show how it was done.

## Cite

> Clawdrave (2027). *No preferred spin direction in 168,000 spiral galaxies, nearby and in seven deep JWST fields.* https://github.com/Clawdrave/space/tree/main/galaxy-spin

Code: [MIT](LICENSE). Data, text and figures: [CC BY 4.0](LICENSE-DATA.md).

Thanks to Lior Shamir for publishing the position and direction of every galaxy on the 2025 list, which is what made this check possible.
