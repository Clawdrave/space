# Gemini 10 and the French bomb

**In short:** NASA told a crew in orbit not to look at the Earth because of a French nuclear test. The order is on the record. By our calculation it ended two to three minutes before their closest approach. No photograph of the site from that pass has been found.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../../assets/gemini10-dark.png">
  <img src="../../assets/gemini10-light.png" alt="Height of Gemini 10 above the test site's horizon against mission time. The order not to look covers 17:45 to 17:55. The closest approach comes at about 17:58, after it ends.">
</picture>

## What happened

Mission times count from launch, taken as 22:20:26 UTC on 18 July 1966.

| Mission time | UTC, 19 July | Event | Source |
| --- | --- | --- | --- |
| 16:16 | 14:37 | Passes 950 km from the site, in darkness | Calculated |
| 16:45 | 15:05 | *Tamouré*, 50 kt, is dropped from a Mirage IV | Published test list |
| about 17:25 | about 15:45 | The Carnarvon station passes on the order | Transcript |
| 17:45–17:55 | 16:05–16:15 | The crew are to keep their eyes in the cockpit | Transcript |
| 17:50 | 16:10 | The site rises into view | Calculated |
| 17:58 | 16:18 | Closest approach: 800 km, Sun 5° up at the site | Calculated |
| 18:05 | 16:26 | The site sets | Calculated |
| 23:05 | 21:26 | Slayton jokes about the French "shooting at you" | Transcript |

NASA's commentator told the public the same morning that the order was "an extra precaution", that France and the United States had coordinated, and that the test had already happened by then.

## The second warning

Two days later, at mission time 63:27, Carnarvon passed on another order: do not look at the ground until the next pass over the United States. This time nobody said why. NASA's commentary ties it to "another French nuclear test". On the spacecraft's own tape, the crew guess:

> "Something to do with Hawaii, I think, and maybe it's a laser ..."

The published time for that day's test, *Ganymède*, is 12:00 UTC. The order came at about 13:48 UTC. Either Mission Control was working from an old schedule or the published time is wrong. We do not know which.

## The search for a photo

The archive lists 374 Gemini 10 images. It gives no times, and its orbit field is zero throughout, so frames can only be placed by what they show.

- One sequence looked promising: clouds at the terminator, then an atoll in the Pacific. It continues to Guadalupe Island and Los Angeles. That fits the first orbit, on launch day. The pass over the test site heads for Central America instead.
- 89 frames of cloud or horizon were viewed as small previews. Nothing stood out. A cloud 73 minutes old could look ordinary, so this does not rule one out.

## What could be wrong

- **The orbit** is a reconstruction. Two sets of elements for this phase, 35 minutes apart, agree on the pass to within about a minute.
- **The time of the bomb** is given only to the minute, in a secondary source. An error of 20 minutes or more would be needed to put the spacecraft in view.
- **Whether they looked** is unknown. The order ended while the site was in view, but the transcript records nothing said between 17:25 and 18:13, and they were just waking up.

## Everyone else in orbit

Apollo 8 aside, eleven French and Chinese atmospheric tests were found to fall within a crewed flight, from Gemini 10 to Salyut 6. In every case the site was below the crew's horizon at the moment of the blast. Run `python scripts/cold_war_passes.py` to see them.

## Is this new?

The warning is not. NASA announced it at the time, and [Galactic Journey](https://galacticjourney.org/july-24-1966-doubling-up-gemini-10/) mentions it. We have not found the timing comparison, or the crew's guess about the laser, discussed elsewhere, but our search was short.

## Sources

- [Air-to-ground and onboard transcript](https://www.nasa.gov/wp-content/uploads/2026/01/gt10-tec.pdf), PDF pages 115, 286 and 287
- [Public affairs commentary](https://www.nasa.gov/wp-content/uploads/2026/01/gt10-pao.pdf), PDF pages 153–155 and 458–459

The scans were read by software and contain errors. Obvious misreadings in the quotes were corrected.
