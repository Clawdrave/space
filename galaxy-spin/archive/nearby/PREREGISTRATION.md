# Frozen analysis plan - written before any winding label was examined on the sky
Model: P(CW | n) = 0.5 + m + A (d . n). s = +1 clockwise (Z-wise), -1 counterclockwise (S-wise), as seen on the sky (N up, E left).

**Sample** Galaxy Zoo DESI candidates: featured>0.35, face-on>0.6, spiral>0.4, artifact<0.35 (all parity-blind), random image shards 0..N.
**Classifier** Mirror-equivariant CNN trained on GZ1 votes; 3 sky-blocked folds, every galaxy scored only by the model that never saw its sky block.
**Label accepted if** P(spiral)=p_cw+p_acw > 0.5, winding confidence |q-0.5| > tau=0.4 where q=p_cw/(p_cw+p_acw), and the image and its mirror,
 scored at independent random angles, satisfy |q(I) - (1-q(flip I))| < 0.1. Secondary: tau = 0.3, 0.45.
**Primary estimator** HEALPix nside=16, inverse-variance weights (N per pixel), joint fit of monopole m and dipole A. Secondary: nside=32;
 equal-area-leaning weights 1/(1/N+0.05^2); dipole-only fit (shown to expose monopole leakage, never used for claims).
**Primary p-value** fraction of 10,000 random-flip mocks (same coordinates) with A >= A_obs. Errors: delete-one jackknife and block bootstrap on nside=4 cells (~215 deg^2).
**Redshift bins** z<0.05, 0.05-0.10, 0.10-0.20, >0.20 (Bonferroni x4). **Volume-limited** 0.02<z<0.15, M_r<-21.3 (r < ~18.1, one mag above the r=19 limit).
**Null gate (all must pass before unblinding)**
 G1 mirror antisymmetry of the network at numerical precision; G2 image-level 50/50 mirrored run gives A consistent with 0 (p>0.01);
 G3 injected dipoles A=0.01, 0.02 recovered without bias; mock p-values uniform;
 G4 CW fraction independent of camera region, seeing, PSF ellipticity/angle, airmass, |b|, depth, E(B-V): chi2 p-values only (no signs, no directions printed), each > 0.01/(number of tests).
**Detection** primary p<0.0027 AND same-direction signal in the independent catalog (Jia+2023) AND survives volume limit. Otherwise report a 95% upper limit on A.
**Fixed-axis tests** projection on CMB dipole (264,48), CMB quadrupole-octupole (250,60), Galactic pole, Longo (52,68.5), Shamir DESI (RA 63, Dec -39), Shamir DECaLS (RA 57, Dec -10).
