# New marks on the Moon

NASA's Lunar Reconnaissance Orbiter has photographed the same ground again and again since 2009. This search compared old and new photos of about 265 km² of Oceanus Procellarum, around 18.9°N 62°W, where the Soviet probe Luna 13 landed in 1966. It found **a probable new crater** and **49 small dark marks that were not there before**.

## The crater

<p align="center"><img src="../assets/moon-crater.jpg" width="70%" alt="Six photos of one spot. The ground is plain in 2013, 2018 and 2020. From May 2021 there is a bright point with a dark halo."></p>

Something hit the Moon here **between 9 October 2020 and 1 May 2021**. It left a bright point about 3 m across inside a halo about 40% darker than its surroundings. Four photos show it: two from May 2021, and one each from August and September 2023. None of the earlier photos do.

It is *probable*, not certain. The bright point is only a few camera pixels wide, and low-Sun photos from 2023 and 2024 show no pit, so any hole is too small to make out. A sharper photo would settle it.

A second spot, 3.7 km north, appeared between 21 November 2021 and 7 August 2023. It also has a dark halo, but its bright point is clear in only one photo, so it is only *possible*. Both are in [`new_craters.csv`](../data/moon/new_craters.csv).

## The dark marks

<p align="center"><img src="../assets/moon-marks.jpg" width="85%" alt="Four patches of the Moon, each in five photos. In every row a dark spot is missing from the first three photos and present in the last two."></p>

*Marks 1, 22, 10 and 12 in the list, top to bottom. Contrast is stretched separately in every photo, so compare the pattern, not the exact grey.*

### What they are

Most are 5 to 15 m across and 15 to 35% darker than the ground beside them. The LRO camera team calls marks like these *splotches*. They think most are soil churned up by small impacts, or by debris thrown out of a larger one ([Speyerer et al. 2016](https://doi.org/10.1038/nature19829)). No crater can be made out in these 49, so any crater is too small for the camera.

## How they were found

1. Pick two photos years apart with the Sun at nearly the same height and on the same side. Otherwise every slope looks like a change.
2. Line them up using the craters in both, tile by tile, then remove the last pixel or two of offset.
3. List the spots whose brightness changed most.
4. Follow each spot through every other photo of it with the Sun no more than 46° from overhead.

A mark counts only if it is missing from every earlier photo, present in every later one, and has at least two dates on each side. **The two photos that found it are left out of this test.**

| Strip | Compared | Spots tested | New dark marks |
| --- | --- | --- | --- |
| Centre | Sep 2009, Sep 2021 | 79 | 28 |
| West | Sep 2009, May 2025 | 80 | 14 |
| South-west | Aug 2013, Aug 2023 | 21 | 11 |

Two marks were found twice, from separate pairs. The positions agree within 10 m and the dates are identical. Two more were dropped by eye because the ground was already dark there. That leaves 49. The two craters were spotted by eye among the candidates; this test misses them because the bright centre cancels out the dark halo.

## How sure is it?

- **Chance.** The same test on 2,160 random patches nearby gave 12 dark "marks", or 0.6%. For the 180 spots tested, that is about one false mark in the list.
- **Grades.** 27 marks are `clear`: the change is much larger than the scatter between photos. The other 22 are `likely`.
- **A second program.** The version in this repo was written separately from the one used for the search. Run on mark 1, it finds nothing dark in nine photos from 2009 to 2018 and a dark spot in all five from October 2020 on.

## Are they new to science?

The camera team's [public list of 222 new craters](https://data.lroc.im-ldi.com/lroc/view_rdr/SHAPEFILE_GLOBAL_NEW_CRATERS) has nothing within 100 km of this area. But the team has since counted more than 600 craters and 200,000 dark marks, and we found no public list of where those are. Some of ours may be among them.

## The data

[`data/moon/new_marks.csv`](../data/moon/new_marks.csv) gives each mark's position, change in brightness, and the last photo without it and first photo with it.

LRO's stated photo positions can be off by several hundred metres. A coordinate is therefore only exact in the photo named in `reference_photo`.

To follow any mark, or any other spot on the Moon:

```sh
pip install -e ".[moon]"
python scripts/moon_spot.py 19.2329 297.7258 --reference M107285914RC --save mark1.png
```

This streams about 40 MB per photo and takes two to three minutes. Nothing is stored except the picture you ask for.
