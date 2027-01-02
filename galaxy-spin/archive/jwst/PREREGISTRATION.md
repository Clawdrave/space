# Frozen plan: does the 2025 JWST spin excess replicate?
Written before any JWST galaxy was scored. Claim under test: 158 clockwise, 105 counterclockwise of 263 in GOODS-S (arXiv:2502.18781), a clockwise share of 60.1 +- 3.1%.

**Convention.** Clockwise (CW) = Z-wise arms, counterclockwise = S-wise, as seen on the sky, North up, East left.

**Fields.** GOODS-S (two mosaics), GOODS-N, EGS/CEERS, COSMOS (PRIMER + COSMOS-Web), UDS, Abell 2744, North Ecliptic Pole (NEXUS + Spitzer dark field). Seven directions, because the fit has four unknowns.
Angles from GOODS-S: UDS 29, A2744 43, COSMOS 97, GOODS-N 135, NEP 137, EGS 152 degrees. So GOODS-N is not truly opposite; the sign-flip test uses **South = GOODS-S, UDS, A2744** against **North = GOODS-N, EGS, NEP**.

**Candidates (no spin information).** Brighter than 24.5 mag (COSMOS-Web: Ks < 23.7), half-light radius 0.2 to 2", axis ratio > 0.45, full coverage in two bands. Doubles within 0.4" removed. Galaxies with z > 0.4 within 1.2' of the A2744 core removed (strong lensing can mirror images).
**Bands, scored separately.** F200W and F277W; COSMOS-Web F150W and F277W; NEP F200W and F356W.
**Classifier.** Mirror-antisymmetric network on polar images, trained on Galaxy Zoo 1 votes with added blur, clumps and noise. Never trained on JWST.
**A spin label is accepted if** average winding confidence |q-0.5| > 0.4, average spiral probability > 0.5, both bands give the same direction, and |q(image)+q(mirror)-1| < 0.1. Secondary: 0.3, 0.45, and "each band confident alone".

**Model.** P(CW) = 0.5 + M + d.n, fitted jointly. p-values: 10,000 random-flip mocks at fixed positions. Errors: bootstrap over 2' sky blocks inside fields, which allows for neighbouring galaxies spinning alike.

**Primary statistic.** E = M + d.n(GOODS-S): the clockwise excess toward GOODS-S predicted by all galaxies **not** on the published list. The claim predicts E = +0.10; no effect predicts 0.
The published 263 are kept out because, if their labels are right, they lean 60/40 again whatever the cause. They test labels, not cosmology.

**Verdict rules**
- *Replicates*: E > 0 at p < 0.0027 and consistent with 0.10 within 2 sigma.
- *Collapses*: E = 0.10 excluded by more than 3 sigma and E consistent with 0 within 2 sigma.
- *Inconclusive*: anything else.

**Also reported, whatever they show.** CW share per field with block-bootstrap errors; GOODS-S split into on-list and off-list; South against North; joint (M, A, l, b) and 95% limit; bins z < 0.5, 0.5-1.5, 1.5-3, > 3 (p-values x4); M alone; label agreement with the published directions galaxy by galaxy; my own eye calls on the published 263, made on randomly mirrored images.

**Gates before unblinding**
1. Orientation: every mosaic matches independent ground-based images better unmirrored than mirrored.
2. Mirror error small; half the sample mirrored at random gives no dipole or monopole (p > 0.01).
3. Cross-band: at least 97% same direction when both bands are confident.
4. Eye check on about 48 accepted galaxies (40 at z > 1), randomly mirrored: at least 90% agreement where a direction can be judged, and at least 60% judgeable. If this fails, the cut is tightened in a dated addendum before unblinding.
5. Planted signals recovered.
6. CW and CCW galaxies alike in size, brightness, shape, confidence and redshift: p-values only, each above 0.01/number of tests.

**Already known when this was written.** The published totals (158/105) and that the per-galaxy directions exist; the per-galaxy directions have been stored without being looked at. The low-redshift result (no dipole, A < 0.0056).
