# Forensic follow-up: why does the published list lean clockwise?
Written 2 January 2027, **after** the blinded result was opened, but before the paper's software was run on any real galaxy. Nothing here can change the blinded verdict.

**Method found in the paper (arXiv:2502.18781, Data section).** Selection was automatic, with Ganalyzer. A manual look afterwards only collected 82 leftovers, which were not used. So the software branch of the request applies. The paper says mirroring the field gave "exactly inverse" results.

**Software.** The 2025 program itself is not public. The public Ganalyzer source (2011, archived copy) is compiled unedited (`src/ganalyzer/`). Two ways to turn its arms into a label:
- *2011 code*: its own spiral test, direction from the longest arm.
- *2025 wording*: at least 30 arm peaks and slope of at least 0.35, as the paper states.

**Images.** Official JADES DR2 mosaics, 4.4, 2.0 and 0.9 micron as red, green, blue, 0.03 arcsec pixels. The colour stretch is matched to the pictures printed in the paper, without using directions.

**Already known from synthetic spirals:** the public code is close to mirror-symmetric, not exactly (97.5% and 90.3% exact inverses), with a tiny clockwise lean.

## Test 1: does the code resemble what the paper used?
Run it on the 263. Report the share it labels and how often the direction agrees. If agreement is below 95% or it labels fewer than half of the 263, later tests only speak about the public code. The main rule is whichever better separates listed from unlisted galaxies, chosen with directions hidden.

## Test 2 (main): does the code favour clockwise?
Each of the 324 clear GOODS-S spirals is shown 8 ways: 4 quarter turns, each mirrored and not. Every galaxy is therefore shown clockwise 4 times and counterclockwise 4 times. b = correct detections when shown clockwise / when shown counterclockwise, with a galaxy bootstrap. A 50/50 sky would then give a clockwise share b/(1+b).
- *Code bias explains it*: the 95% interval of b excludes 1 and the predicted share is at least 55% (half of the claimed excess).
- *Code bias ruled out as the cause*: the whole 95% interval of the predicted share is below 55%.
- Otherwise undecided.

## Test 3: does the gap follow the galaxies or the code?
Detection rate of the truly clockwise and truly counterclockwise spirals, in the real and in the mirrored sky. If the gap flips with the mirror, the code causes it. If it stays with the same galaxies, it comes from those galaxies.

## Test 4: full mosaic
Run on every object in the mosaic, real and mirrored. Report both splits and whether they are exact inverses.

## Test 5: listed against missing spirals
Brightness, size, roundness, redshift, surface brightness and spiral clarity of the 153 listed and 171 missing, then whether the clockwise gap survives after matching on these. Compared with the human handedness bias from Galaxy Zoo.
