# Validation summary

How well does the pipeline work? Each claim below was tested on real
telescope data against something independent of the pipeline: catalogued
asteroids' predicted positions, another program's measurements of the same
images, or synthetic asteroids added to real images.

## Data

| Data set | Telescope | Images | Ground truth | Report |
|:--|:--|:--|:--|:--|
| 10 image sets, 2019–2026 | Pan-STARRS1 (1.8 m, 0.26″/px) | 4 × 45 s per set | 14 catalogued asteroids; an independent Astrometrica reduction; 260 injected asteroids | [Pan-STARRS1](pan-starrs1.md) |
| field 451, one night | ZTF (1.2 m Schmidt, 1.0″/px) | 5 + 30 reference | 2 catalogued asteroids | [ZTF](ztf.md) |
| 3 fields with known variables | ZTF | one night each | 3 catalogued variable stars | [A variable star](variable-star.md) |
| (624) Hektor, 6 months | ZTF | 107 exposures | published rotation period | [The light curve of an asteroid](hektor.md) |
| 4 fields, 80 injected asteroids each | Pan-STARRS1 | 4 × 45 s per set | 320 injected asteroids | [Fainter objects by stacking](stacking.md) |
| 11 sets of IASC campaigns, 100 injected asteroids each | Pan-STARRS1 | 4 × 45 s per set | 1,100 injected asteroids, V 21–23.5 | [How faint, on campaign sets](faint.md) |
| 15 known asteroids, 40 arcs since 2024 | MPC astrometry, every station | 3 nights to 30 days | JPL's orbits | [Preliminary orbits](orbits.md) |
| 73 asteroids near opposition, 12 nights of 2025 | MPC astrometry, one station (P07) | 323 tracklets, then 969 false ones added | the objects' designations | [Linking across nights](linking.md) |
| 19 sets of IASC's October 2026 campaign | Pan-STARRS1 | 4 × 45 s per set | the MPC's Isolated Tracklet File | [Already reported: the ITF](itf.md) |
| the same sets | Pan-STARRS1 | 4 × 45 s per set | the MPC's orbits of the asteroids identified | [Near-Earth or not: digest2](digest2.md) |
| 11 sets of IASC campaigns, 100 injected asteroids each | Pan-STARRS1 | 4 × 45 s per set | 1,100 injected asteroids, V 20–23, and the catalogued ones | [Real or false](real-bogus.md) |
| 30 sets for training and 64 others for the test, 100 injected asteroids each | Pan-STARRS1, ZTF, Las Cumbres Observatory, DECam | 4–5 per set | 9,400 injected asteroids; the catalogued ones | [A network on the pixels](cnn.md) |
| the 30 training sets of the network, 100 injected asteroids each | Pan-STARRS1, ZTF, Las Cumbres Observatory, DECam | 4–5 per set | 5,522 points of injected asteroids; JPL's ephemerides of 181 catalogued points | [Learned corrections](corrections.md) |
| the 63 test sets of the network, 100 injected asteroids each | Pan-STARRS1, ZTF, Las Cumbres Observatory, DECam | 4–5 per set | 3,574 points of injected asteroids at S/N 10 or more | [Magnitudes of trailed asteroids](trail-photometry.md) |
| 11 sets of IASC campaigns, as they are and with 60 injected asteroids each | Pan-STARRS1 | 4 × 45 s per set | JPL's ephemerides of 25 catalogued asteroids; 660 injected asteroids | [Uncertainties](uncertainties.md) |
| 8 asteroids, 2022 | ZTF | 21–132 exposures each | published rotation periods, chosen beforehand | [Rotation periods of eight asteroids](ztf-periods.md) |
| 30 asteroids chosen by a rule, 2018–2024 | ZTF | 32–687 exposures each | published rotation periods; a shuffled control | [Rotation periods of thirty asteroids](period-sample.md) |
| 24 sets of minor planets (of 33 tried), raw and as the archive reduced them, 2024 | Las Cumbres Observatory (0.4 m, 1 m, 2 m MuSCAT) | 5 per set | the archive's own reduction (BANZAI); JPL's ephemerides | [Raw frames, reduced here](calibration.md) |
| 15 sets, nothing set for the instrument, 100 injected asteroids each | ZTF (1.01″/px), Las Cumbres Observatory (0.4 m, 1 m), DECam (Blanco 4 m, 0.263″/px) | 4–5 per set | 1,500 injected asteroids; JPL's ephemerides of the catalogued ones | [Other telescopes](telescopes.md) |
| 11 sets of IASC campaigns and the 12 kept aside, 100 fast injected asteroids each | Pan-STARRS1 | 4 × 45 s per set | 2,300 injected asteroids at 100–1000″/h, V 18–21 | [Fast objects and trails](fast.md) |
| 6 sets in the galactic bulge and 3 of a sparse field, 100 injected asteroids each | DECam (Blanco 4 m, 0.263″/px) | 5 per set + 12 of other nights | 900 injected asteroids; the MPC's orbits | [Crowded fields: a deep reference](deep-reference.md) |
| 18 sets of November 2023, as they are and with 100 injected asteroids each | ZTF | 5 per set | JPL's ephemerides of 33 catalogued asteroids; 1,800 injected asteroids | [Uncertainties](uncertainties.md), section 4 |
| the tracklets of [Linking across nights](linking.md) and the four fields of [Fainter objects by stacking](stacking.md) | MPC astrometry (P07); Pan-STARRS1 | 323 tracklets, 969 false ones; 4 × 45 s per set | the objects' designations; 320 injected asteroids | [Other tools on the same data](comparison.md) |

## Results at a glance

| Question | Answer | Measured on |
|:--|:--|:--|
| Are the positions right? | within 0.12–0.17″ of an independent reduction | Pan-STARRS1, 4 frames |
| Are catalogued asteroids found? | 17 of the 30 predicted on the frames; of the 13 missed, 5 are in the one damaged set, 7 are fainter than V≈21, and one crosses a cell gap and a star; with the frames' astrometry fitted together, 28 identified on 20 sets (24 before) | 10, then 20 Pan-STARRS1 sets |
| How faint? | ~82% found to V≈21.5, 21% at 22–22.5 frame by frame; with stacking, 94 of 320 injected at V 21–24 instead of 77 (105 instead of 48 at version 1.8.0, with the synthetic asteroids as wide as the stars); on 11 campaign sets, with the synthetic asteroids as wide as the stars, half found to V 21.3 frame by frame and V 21.95 with stacking (V 21.7 and 21.8 with them sharper), 33% at 22–22.5 with stacking | 180 + 320 + 1,100 injected asteroids |
| How many false candidates? | 31 tracklets to look at across the 9 good sets (5,548 for 6 at first, 98 before the dipole test); 12 not identified across 20 sets (150 before the frames were fitted together, 79 before the dipole test) | Pan-STARRS1 |
| Are damaged sets recognised? | the one damaged set flagged; none of the other nine | Pan-STARRS1 |
| Variable stars? | all 3 confirmed variables found; 0.6–2% of constant stars flagged | ZTF |
| Orbits? | semi-major axis within a median 4.5% from 3 nights, 0.03% from 30 days; 40 of 40 predictions 30 days ahead within 2σ; as good as Find_Orb, which integrates the planets, from the same arcs | MPC astrometry |
| Tracklets linked across nights? | every tracklet of the 47 objects seen on 3 nights or more, none wrong, with or without 969 false tracklets; on 2 nights, 168 wrong among false tracklets | MPC astrometry |
| Were the candidates reported already? | 2 of the 5 unidentified on 19 campaign sets, by Pan-STARRS itself in the same exposures, 0.10–0.21″ from ours; at version 1.8.0, 1 of 10, with the ITF a month later | Pan-STARRS1, the MPC's ITF |
| Near-Earth by digest2? | 25 of 26 catalogued main-belt and Mars-crossing asteroids below 65, the NEO Confirmation Page's threshold; one Mars-crosser at 98; at version 1.8.0, 31 of 32, and 3 of 10 unidentified tracklets at 65 or more, none real when looked at in the frames (all found by stacking, at S/N under 5 but one point on a detector column) | Pan-STARRS1, 18 campaign sets |
| False tracklets? | 9 tracklets neither injected nor catalogued on 11 sets, 4 with the dipole test, for 3 of 455 injected asteroids lost (80, 12 and 6 of 589 before the star and faint tests and the FWHM fix; 89, 19 and 5 of 516 before the injection was placed right); on 12 sets kept aside, 381 of 381 kept; a classifier trained on the tracklets did no better than the filters | Pan-STARRS1, 11 campaign sets |
| A network to tell real from false? | as a test added to the search, on 64 sets it had not seen: 975 → 4 unidentified tracklets on 3 crowded DECam sets, 185 → 179 elsewhere, 69 of 69 catalogued kept, 2,389 of 2,390 synthetic on Pan-STARRS1, ZTF and Las Cumbres, but 127 of 135 on DECam (all 8 lost on the crowded sets); in place of the search's tests, worse than they are (1,516 against 1,800 found); not part of the package | 4 instruments, 94 sets |
| Can learned corrections improve positions or magnitudes? | no: gradient-boosted trees, one set left out at a time, took nothing out of the position errors (squared error 1% and 12% larger); on magnitudes 31% of the squared error but 3% of the robust deviation, all in the faintest points, whose uncertainties already say so; not built | 4 instruments, 30 sets |
| Magnitudes of moving objects? | the light a trail carries out of the aperture counted back: the growth of the error with the rate went from +0.049 to +0.013 mag on Pan-STARRS1 and from +0.136 to +0.031 on DECam (0.02 declared: not met), medians nearer 0 and scatter no wider on all four | 4 instruments, 63 sets |
| Are the uncertainties right? | positions: for 12 numbered asteroids, errors over uncertainties with deviation 1.06 (robustly 1.02), 93% within 2, no offset (−0.007″, −0.019″); on injected asteroids larger than the errors, which carry no error of the astrometric fit (1.5 times too small before the injection was fixed); magnitudes, with what lies still taken out, deviation 1.15 (robustly 1.04; 2.35 before); positions scaled by the frames' own stars, on 18 new ZTF sets 1.00 against JPL (150 points; 1.23 without the scaling) and 1.16 on injected asteroids | Pan-STARRS1, 11 campaign sets; ZTF, 18 sets |
| Raw frames reduced here as well as the observatory's? | on 13 sets: the same astrometric fits as its pixels' from the same headers, zero points as uniform (a median 0.000 mag apart), limiting magnitudes within 0.1, positions against JPL as close (0.070″ against 0.102″); 14 of its 18 catalogued asteroids, the 4 missed 2 at the threshold, 1 with a frame since fixed, 1 identified only on a second search | Las Cumbres Observatory, 3 cameras |
| Other telescopes? | half found frame by frame 0.62–0.94 mag brighter than the frames' limit (0.95 on Pan-STARRS1), catalogued as often as injected; position uncertainties, scaled by the frames' own stars, right on injected asteroids (1.09–1.24) and against JPL (0.87–1.44) on all three, where before the scaling ZTF and Las Cumbres had 1.43 on injected asteroids and ZTF 1.84 against JPL; after two new tests and whole Gaia answers, 0.3 unidentified tracklets per set on ZTF and 1.2 on Las Cumbres at version 1.8.0 (with fast tracklets whose trail is too short to test dropped), but 679 on one DECam set in the galactic bulge (110 when 210″/h was the fastest searched): too crowded for a median template, and its star residuals pass the trail test | ZTF, Las Cumbres, DECam: 15 sets |
| Crowded fields? | with a deep reference of other nights, on 6 DECam sets in the galactic bulge: 3,262 → 266 and 968 → 203 unidentified tracklets, 8 → 34 and 8 → 45 of 300 injected found; on 3 sparse sets nothing lost once the stacked search kept the set's own template; on one bulge set with few false tracklets, 8 → 46 | DECam: 9 sets, two tests |
| Fast objects? | with the speed searched set by the field and the sequence (about 1000″/h here, 210″/h before), 285 of 1,100 synthetic asteroids at 100–1000″/h found instead of 91, 54% at 100–400″/h; a trail test took the fast tracklets neither injected nor catalogued from 6 to 0 for 1 synthetic asteroid lost, and on 12 sets kept aside from 7 to 2 with none lost | Pan-STARRS1, 11 + 12 campaign sets |
| Against other tools? | linking: HelioLinC linked 46 of the 54 objects on 2 nights or more whole, `link_nights` all 54, both with no wrong linkage; with 969 false tracklets HelioLinC made 7 wrong linkages of 3 nights or more, `link_nights` none; HelioLinC 30–135 times faster. Stacking: KBMOD found 74 of 320 injected where `stack_search` found 47, with 10,723 other results against 8, in 52 h on the CPU against 102 s | HelioLinC, KBMOD on the same data |
| Rotation periods? | 6.92035 ± 0.00008 h for a published 6.920509 h, doubling the fit, on one asteroid; on eight chosen beforehand, two of the six measured within 1%, four not; on thirty chosen by a rule, the period or its half within 1% for 13 of 29 (14 at version 1.8.0), against 3 of 29 with the magnitudes shuffled | ZTF |

![Tracklets a person has to look at, by configuration](../assets/tracklets-to-vet.png)

## How sure

Most results are counts from a few dozen objects. Their 95% intervals
(Wilson's; `examples/validation_stats.jl`):

| Measured | Count | 95% interval |
|:--|:--|:--|
| catalogued asteroids predicted on the frames, found ([Pan-STARRS1](pan-starrs1.md)) | 17 of 30 | 39–73% |
| synthetic asteroids V 18–21.5 found ([Pan-STARRS1](pan-starrs1.md)) | 96 of 117 | 74–88% |
| synthetic asteroids V 21–24 found, frame by frame and with stacking ([Stacking](stacking.md)), at version 1.8.0 | 48 and 105 of 320 | 12–19% and 28–38% |
| synthetic asteroids V 22.0–22.5 found, frame by frame and with stacking ([How faint](faint.md)) | 11 and 79 of 242 | 3–8% and 27–39% |
| half the synthetic asteroids found, frame by frame and with stacking ([How faint](faint.md)) | V 21.34 and 21.95 | V 21.14–21.64 and 21.78–22.17 (sets resampled) |
| confirmed variable stars found ([A variable star](variable-star.md)) | 3 of 3 | 44–100% |
| predictions 30 days ahead within 2σ ([Orbits](orbits.md)) | 40 of 40 | 91–100% |
| objects on 3 nights or more linked whole, none wrong ([Linking](linking.md)) | 47 of 47 | 92–100% |
| unidentified tracklets already in the ITF ([ITF](itf.md)), at version 1.8.0 | 1 of 10 | 2–40% |
| catalogued asteroids, not near-Earth, below digest2's 65 ([digest2](digest2.md)), at version 1.8.0 | 31 of 32 | 84–99% |
| synthetic asteroids still found with the dipole test ([Real or false](real-bogus.md)) | 452 of 455 | 98–100% |
| the same, on 12 sets kept aside ([Sets kept aside](holdout.md)) | 381 of 381 | 99–100% |
| other tracklets left by the dipole test ([Real or false](real-bogus.md)) | 4 of 9 | 19–73% |
| half the synthetic asteroids found on 12 sets kept aside, frame by frame and with stacking ([Sets kept aside](holdout.md)) | V 21.17 and 21.88 (1.8.0) | V 21.13–21.25 and 21.53–21.95 (sets resampled) |
| points of numbered asteroids within 2 uncertainties ([Uncertainties](uncertainties.md)) | 42 of 45 | 82–98%, too narrow: 12 asteroids, not 45 independent points |
| catalogued asteroids of the archive's frames found in raw frames reduced here ([Raw frames](calibration.md)) | 14 of 18 | 55–91% |
| rotation periods within 1%, of those measured ([Eight asteroids](ztf-periods.md)) | 2 of 6 | 10–70% |
| period or its half within 1%; magnitudes shuffled ([Thirty asteroids](period-sample.md)) | 14 of 29; 2 of 29 (1.8.0) | 31–66%; 2–22% |

Synthetic asteroids added to the same few fields share those fields' stars
and seeing, so these intervals are narrower than a new field would show;
where sets were resampled whole, they are not. Every setting was chosen on
the same 11 Pan-STARRS1 sets; [Sets kept aside](holdout.md) measures again on
others.

## How the tests are run

- **Catalogued asteroids** count as recovered only if one tracklet follows
  the object's predicted position — from the observatory, at each frame's
  own time — in at least three frames. Matching a tracklet's first point
  alone counted static stars near an asteroid's path as recoveries: 7 of 9
  in an early check were stars.
- **Injected asteroids** are added to the real frames with each frame's own
  PSF, zero point, noise and exposure trailing, and counted the same way.
- **A blind test**: four image sets were analyzed before anyone looked at
  them, then checked by hand ([Pan-STARRS1](pan-starrs1.md#A-blind-test)).

The scripts are in `examples/`: `iasc_demo.jl` and `analyze_sets.jl` (image
sets), `injection_test.jl` (completeness), `real_data_demo.jl` (ZTF),
`variable_star_demo.jl` (variable stars), `moving_light_curve_demo.jl`, `ztf_periods.jl` and `rotation_period_sample.jl` (rotation periods), `stacking_test.jl` (stacking), `orbit_test.jl` (orbits).
