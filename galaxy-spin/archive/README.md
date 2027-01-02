# Frozen plans and original scripts

These files are kept exactly as they were when the work was done, so their fingerprints can be checked. They are terse working files. To repeat the analysis, use `reproduce.py` in the folder above.

| Folder | What it covers |
| --- | --- |
| `nearby/` | The 164,375 nearby spirals. Plan frozen at 00:24, directions opened at 02:35, 2 January 2027 (US Eastern time) |
| `jwst/` | The seven Webb fields. Plan frozen at 03:19, cut tightened at 04:29, directions opened after 04:31 the same day |

Each folder has the plan (`PREREGISTRATION.md`), the changes made before opening the directions (`ADDENDUM_before_unblinding.md`), the SHA-256 fingerprints, the scripts (`src/`) and the results of the checks (`checks/`). "My eye calls" in these notes means visual checks by the AI assistant that wrote the code.

## What to know before relying on them

- **The fingerprints were saved on our own computer.** They were not posted to a public registry, so nobody else can confirm the times.
- **What was known in advance.** The 2025 totals (158 and 105) were known when both plans were written. The nearby result was known when the Webb plan was written.
- **`jwst/src/sample.py`** differs from the first fingerprint because it holds the tightened cut. It matches the second list, made before the directions were opened.
- **Two follow-up scripts changed after their fingerprint was taken.** `16_gan_mosaic.py` got a new list of code versions to run and a different number of parallel jobs. `17_listed_vs_missing.py` was changed to read the full published list. Both belong to the part done after the main result.
- **The follow-up was not blind.** `FOLLOWUP_PLAN.md` was written after the directions were opened.
- Paths inside the fingerprint files and scripts are those of the original folders. `results/` there is `checks/` here.

## What is not here

- The images, which are public and far too large.
- The trained networks.
- The source of Ganalyzer, because we found no licence for it. `jwst/src/ganalyzer/build.py` says where the archived copy is, checks its fingerprint and compiles it. `variants.py` makes the one-line change.
