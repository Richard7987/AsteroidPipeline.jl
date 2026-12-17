# Other telescopes

## Summary

[`analyze_set`](@ref) was run with its defaults, nothing set for the
instrument, on 15 public image sets of three telescopes other than
Pan-STARRS1. The three differ in aperture, pixel scale and filter: ZTF
(1.2 m Schmidt, 1.01″/px), the Las Cumbres Observatory's 0.4 m and 1 m
telescopes (0.74 and 0.39″/px), and DECam on the Blanco 4 m (0.263″/px). On
each, 100 synthetic asteroids were added per set, and the catalogued
asteroids in the frames were checked against JPL.

The results:

- **Depth.** On all three, half of the synthetic asteroids are found frame
  by frame 0.6–0.9 mag brighter than the frames' 5σ limit, as on
  Pan-STARRS1 (0.95).
- **Catalogued asteroids** are found as often as synthetic ones of the same
  brightness.
- **Positions and their uncertainties** hold on synthetic asteroids on all
  three since the uncertainties are scaled by the frames' own stars (tenth
  run): the errors over them have a deviation of 1.09–1.24, with 92–93%
  within 2, where ZTF and Las Cumbres had 1.43.
- **Against JPL**, the catalogued asteroids' positions hold on all three:
  deviations 1.44 (ZTF, 23 points), 0.87 (Las Cumbres, 31) and 1.33 (DECam,
  8), where ZTF had 1.84. On 18 new ZTF sets, 1.00 on 150 points
  ([Uncertainties](uncertainties.md)).
- **False candidates.** At most 2 unidentified tracklets per set were
  expected. In the second run there were 4.5 to 1,000 per set, nearly all on
  crowded fields: stars left by the subtraction, faint noise, and fields
  whose Gaia catalogue had come back cut short. With the fixes, Las Cumbres
  has 1.2 per set and ZTF 0.3. DECam's set in z, in the galactic bulge, leaves
  679, where it left 2,998 in the second run and 110 before version 1.8.0
  searched faster speeds (section 3, "At version 1.8.0").

The test led to ten fixes in the package, among them the measurement of
the FWHM, which a fixed box had held to about 4.5 px. The first run's magnitude
uncertainties were 3–5 times too small, and the candidate photometry was
replaced. The false candidates led to two new tests in
[`analyze_set`](@ref) and to completing cut Gaia answers. Every run is
reported.

## 1. Data

The sets were chosen and downloaded by `examples/telescope_data.jl`, by
rules fixed before any of their images was looked at:

- **ZTF**: October 2023, 3 sequences at galactic latitude |b| ≥ 20° and 3 at
  |b| < 10°. Each is one quadrant of 4–5 exposures of 30 s. IRSA's survey
  limit `MAGLIM` is given for comparison.
- **Las Cumbres Observatory**: frames reduced by the archive's own pipeline
  (BANZAI), 1–14 December 2024, 3 sets from 0.4 m and 3 from 1 m telescopes.
  Each set is one target, camera, filter and night, 5 exposures spanning
  30 min or more, with the telescope tracking the stars.
- **DECam**: frames calibrated by the community pipeline (InstCal) in March
  2023. Each set is 5 exposures and one of DECam's 59 CCDs, both drawn at
  random.

All 15 sets are within 15° of the ecliptic.

## 2. Design

Declared before running, in `examples/telescope_test.jl`.

**Search.** [`analyze_set`](@ref) with its defaults (stacking on), the
instrument's MPC code (for Las Cumbres, the one nearest each set's site),
and the MPC's orbits.

**Measured on the frames as they are:**

- the 5σ limiting magnitude L;
- the catalogued asteroids predicted on the frames, found or not;
- the unidentified tracklets;
- the catalogued asteroids' points against JPL Horizons.

**Measured with 100 synthetic asteroids added per set**
([`inject_movers`](@ref), V from L − 2 to L + 0.5, 5–100″/h):

- the fraction found frame by frame and with stacking, by V − L;
- V50, the V − L at which half are found, with sets resampled for its
  interval;
- their errors over the uncertainties given.

**Expected,** if the search works as on Pan-STARRS1:

1. half found frame by frame between L − 1.2 and L − 0.6 (the median over
   the sets);
2. catalogued asteroids found as often as synthetic ones of the same
   brightness, with stacking (their 95% intervals overlap);
3. at most 2 unidentified tracklets per set, on average;
4. synthetic asteroids' position errors over `pos_err` with a deviation of
   at most 1.5, and 90% or more within 2;
5. catalogued asteroids' errors against JPL with a deviation of at most 1.5.

## 3. Changes made during the test

Each change was declared in the script's header when made, with what had
been seen. Seven of them are fixes in the package:

- **The injector read the wrong extension.** [`inject_movers`](@ref) read
  only a file's first extension. DECam's and Las Cumbres' files hold the
  image in the second, tile-compressed. It now reads such files as
  [`analyze_set`](@ref) does. This was found on the first DECam set, before
  any result.
- **The recovery count matched by frame number.**
  [`injection_recovery`](@ref) matched points by frame number. The injector
  numbers frames in the order given, the search in time order. DECam's files
  are named by checksum and so do not sort by time, so 0 of 100 were counted
  recovered although the search's tracklets lay 0.07–0.46″ from them. It now
  matches by epoch.
- **A request waited forever.** During DECam's second set a SkyBoT request
  waited 3 h for an answer that never came: HTTP.jl's idle timeout did not
  end the TLS read. SkyBoT and JPL requests now end at a deadline of their
  own and are retried.
- **A failing Gaia copy was not passed over.** One night all three copies
  of Gaia DR3 failed. ESA's archive answered 401, then its maintenance page
  behind status 200, which was cached as a catalogue; VizieR timed out and
  NOIRLab answered 502. A copy that refuses, or answers with a page, is now
  passed over for the next. The 5 sets that failed that night were run
  again.
- **No limit without candidates.** The limiting magnitude was measured
  only on frames with candidates, so a set with none got no limit, and its
  injection was skipped (ZTF f0382_c15). It is now measured on every frame.
- **Stars left by the subtraction, and faint noise.** After the second run,
  64 unidentified tracklets of its three most crowded sets (ZTF f0382_c06
  and c13, Las Cumbres TOI-3884 on 14 December) were looked at with
  `examples/false_tracklets.jl`. All had 3 points, on sets of 4–5 frames,
  and none had been found by stacking. On ZTF, most had every point within
  4″ of a Gaia star as bright as the point; on Las Cumbres, 9 of 13 were
  fainter than L + 0.5. `analyze_set` now takes out frame-by-frame
  points within their frame's FWHM of a Gaia star no more than 0.5 mag
  fainter than the point, and a tracklet left with fewer than 3
  (`star_test`). It takes out frame-by-frame tracklets fainter than L
  (`faint_test`), as it already did on 3-frame sets. Neither touches a
  tracklet found by stacking. Every set was run a third time.
- **Gaia answers cut short.** In the third run, 20 of the 24 tracklets
  left on ZTF f0382_c06 still had their 3 points on Gaia stars that
  `star_test` should have taken out. Three fields' Gaia answers held
  exactly 50,000 rows: a copy of the catalogue had cut them at its row
  limit, and said so only where a CSV answer cannot. Part of each field
  had no stars, for `star_test` as for the astrometric and photometric
  fits; c06's field has 213,605. An answer of 1000 rows or more is now
  counted and, if short, asked again in parts by magnitude. The four sets
  on those fields (ZTF f0382_c06, c13, c15 and DECam's z set) were run a
  fourth time, the other sets' third-run results kept.

One change is in the test itself:

- **Points without an uncertainty.** Points whose aperture measured no flux
  had no uncertainty and made expectations 4 and 5 NaN. They are now left
  out of both, and counted.

After the first run, the candidate photometry was replaced (section 5) and
every set was run again with the same seeds. The expectations were not
changed in any run. Each later run declared, before it, what it expected of
its change:

| Run | Expected of the change | Result |
|:--|:--|:--|
| third, against the second | fewer unidentified tracklets on every instrument | Las Cumbres 27 → 6, ZTF 51 → 25, DECam 2,999 → 130: met |
| | with stacking, at least 98% as many synthetic asteroids found on each | 244 of 245, 220 of 222, 116 of 116: met |
| fourth, against the third | fewer unidentified tracklets on ZTF f0382_c06 | 24 → 1: met |
| | on its four sets, at least 98% as many found with stacking | 7 more: met |
| fifth, against the fourth | with stacking, more found on DECam's z set | 2 → 7: met |
| | on the other sets run again, at least 98% as many | Las Cumbres TOI-3884, 12 December, 28 of 29: not met |
| | no more unidentified tracklets on any of them | z set 128 → 2,745, ZTF f0382_c06 1 → 2: not met |

**A merging radius cut to the crowding, tried and taken back.** The z set's
difference images hold 3,400–22,000 detections per frame, and the pieces
of a trail are merged within 15 px: there the groups chain into clusters of
star residuals and swallow a moving object. Of its 100 synthetic
asteroids, 61 have a signal-to-noise of 10 or more on every frame, 33 are
still detected on 3 frames or more after the sharpness cut and 15 after
the merging (`examples/injection_stages.jl`). For the fifth run the radius
was cut, frame by frame, to where a lone detection expects 0.05 chance
neighbours; the sets with a frame above that at 15 px
(`examples/merge_density.jl`: the z set, five ZTF sets, three of Las Cumbres,
two of Pan-STARRS1) were run again. The three crowded ZTF fields found 120
synthetic asteroids against 102 and Pan-STARRS1 as many, but the expectations
above were not met, and the radius is 15 px again. The results reported are
the fourth run's.

**Sixth and seventh runs: the FWHM and the synthetic asteroids'
brightness.** The FWHM had been measured in a 7×7 px box, which held it to
about 4.5 px: ZTF's frames gave 2.6–2.8 px where moments matched to each
star give 2.1–2.3 (its headers 1.9–2.1″), and Las Cumbres' and DECam's
3.3–4.1 px where they give 3.4–6.0. It sets the frames' L, a position's
Cramér–Rao bound, the radius of `star_test` and the synthetic asteroids'
width. Every set was run again once it was measured with those moments,
declared before running (expected: on each instrument, the catalogued
asteroids against JPL no further from 1, and no more unidentified
tracklets). Las Cumbres and DECam met both; ZTF had fewer unidentified
tracklets (0.2 per set) but a deviation against JPL of 1.84, where it was
1.67: with the narrower FWHM its bound is smaller, and its uncertainties,
already short, shorter. That run also showed the synthetic asteroids drawn
fainter than their magnitude on wide frames ([How faint](faint.md)), and
the seventh, declared before it, has them as bright inside the zero point's
aperture as a star of their magnitude. Expected of it: each instrument's
magnitude deviation no further from 1 than in the sixth (ZTF 1.39, Las
Cumbres 1.33, DECam 1.01), and little change on ZTF. ZTF stayed at 1.39 and
Las Cumbres came to 1.21; DECam came to 0.98, 0.02 from 1 where 1.01 was
0.01: not met, by a margin no larger than the run-to-run scatter. The rest
of the seventh run is as the sixth's. Its V50 on ZTF, −0.62 against −1.18,
is the largest change: L and the synthetic asteroids' width both follow the
FWHM, which on ZTF fell where it rose elsewhere.

**The two tests on Pan-STARRS1.** Before the third run they were measured on
the 11 reliable Pan-STARRS1 sets of [the dipole test](real-bogus.md), 100
synthetic asteroids added to each (V 20–23), without stacking
(`examples/star_test.jl`). Declared: with both tests, at least 99% as many
synthetic asteroids recovered, at most 1 fewer catalogued asteroid
identified, and no more other tracklets.

| | Synthetic recovered | Catalogued identified | Other tracklets |
|:--|--:|--:|--:|
| neither test | 583 | 24 | 11 |
| `star_test` | 583 | 24 | 11 |
| both | 583 | 24 | 3 |

All three are met. On these uncrowded fields `star_test` changes nothing;
`faint_test` takes out 8 of the 11.

Run again after the FWHM and injection fixes, declared before each run with
the same expectations: neither test 452 synthetic, 23 catalogued, 14 other;
`star_test` the same; both 452, 23 and 4. All three met again.

**At version 1.8.0.** Version 1.8.0 changed the search's defaults: the
fastest speed searched is set by the field and the sequence (about
20,000″/h on ZTF, 1,800″/h on Las Cumbres' 0.4 m frames, 2,200″/h on a
DECam CCD, where it was about 210″/h), with a test that a tracklet fast
enough to trail by 2 FWHM looks like that trail ([Fast objects](fast.md)).
Every set was run again (the eighth run), declared before running: with
stacking at least 98% as many synthetic asteroids found as in the seventh,
and no more than 1 unidentified tracklet more per set. The synthetic
asteroids found with stacking were more on every instrument (ZTF 225 → 230
of 600, Las Cumbres 252 → 270, DECam 140 → 147 of 300). ZTF met the
second (0.2 → 0.3 per set); Las Cumbres (0.8 → 3.8) and DECam (37.0 →
234.7) did not.

Las Cumbres' rise was one set, AD Leonis in H-alpha (1 → 17). Run again
with the speed held at 210″/h it had 1, and 16 of its 17 moved faster than
that. Its exposures are 16 s: at those speeds a trail is shorter than
2 FWHM, too short for the test, which then let the tracklet through. Since
then a tracklet faster than 210″/h, the fastest validated without the
test, whose trail is too short to test is dropped (`max_untrailed_speed`
of [`pipeline_config`](@ref)). Every set was run again with it (the ninth
run), declared before running, against the seventh: no more than 1
unidentified tracklet more per set, and with stacking at least 98% as many
synthetic asteroids found as in the eighth. ZTF 0.3 and Las Cumbres 1.2
met it, with as many synthetic asteroids found or more (230, 275 and 147);
DECam, 227.0, did not.

DECam's rise is its z set in the bulge: 110 → 702 → 679. Its exposures are
30 s, long enough for most of its fast tracklets to be tested, and with
the speed held at 210″/h it had 99. The test lets them through: over the
20,186 tracklets on that set that it tested and passed, the trail fitted
a median 1.26 times as significantly as a point source; over the 17 of 60 fast
synthetic asteroids found on a Pan-STARRS1 set (XY54_p10, V 18–21,
200–1000″/h; `examples/trail_test_diag.jl`), 1.21 to 2.37 times, median
1.71. The two overlap, and a margin in χ² would not separate
them: the false tracklets improve it by over 100. In a field this crowded
the residuals of stars along a line look like a trail. This is not fixed;
removing the stars better, with a deep reference, is the way left; on
new sets of the same field it left 203 unidentified tracklets where the
median left 968 ([Crowded fields: a deep
reference](deep-reference.md)).

**Tenth run: uncertainties scaled by the frames' stars.** The Gaia stars
of section 6 showed the uncertainty short where the fit's term and the
Cramér–Rao bound are alike. A candidate's uncertainty is now scaled by how
far isolated Gaia stars on the same frames, measured as a candidate is, fall
from theirs at the same share of the two terms (never less), and every set
was run again, declared before running in
`examples/position_uncertainty_test.jl`: expectations 4 and 5 met on every
instrument, none of those deviations below 0.8. All were met (table
below). Nothing else was changed; DECam had 8 catalogued points against
JPL where the ninth run had 12, and 227.3 unidentified tracklets per set
where it had 227.0, neither traced.

## 4. Results

### By set, last run

The last run is the ninth (section 3), at version 1.8.0 with fast
tracklets whose trail is too short to test dropped. V50 is relative to L
and computed frame by frame; it is shown only where the sets are counted.
Unidentified tracklets are given for the second, third, fourth or fifth,
seventh, eighth (1.8.0) and last runs.

| Set | Frames | L | ZTF's limit | Unidentified | V50 frame by frame | V50 with stacking | Time |
|:--|--:|--:|--:|--:|--:|--:|--:|
| **ZTF** f0382_c06 (\|b\| < 10°) | 5 | 18.88 | 19.14 | 34 → 24 → 1 → 1 → 2 → 2 | −1.38 | −1.27 | 542 s |
| f0382_c13 (\|b\| < 10°) | 4 | 18.72 | 18.79 | 17 → 1 → 1 → 0 → 0 → 0 | −0.73 | −0.73 | 161 s |
| f0382_c15 (\|b\| < 10°) | 4 | 18.81 | 19.20 | 0 → 0 → 0 → 0 → 0 → 0 | — | — | 142 s |
| f0468_c05 | 5 | 19.79 | 20.25 | 0 → 0 → 0 → 0 → 0 | −0.62 | −0.62 | 117 s |
| f0574_c06 | 5 | 19.40 | 19.54 | 0 → 0 → 0 → 0 → 0 | −0.53 | −0.53 | 145 s |
| f0621_c10 | 4 | 20.57 | 20.84 | 0 → 0 → 0 → 0 → 0 | −0.44 | −0.42 | 104 s |
| **Las Cumbres** AD Leonis, H-alpha | 5 | 16.93 | | 5 → 1 → 1 → 17 → 1 | — | −1.75 | 190 s |
| ASAS J064437, V | 5 | 18.71 | | 2 → 0 → 0 → 1 → 1 | −0.71 | −0.69 | 266 s |
| K2-25, r′ | 5 | 20.01 | | 0 → 0 → 0 → 0 → 0 | −0.78 | +0.05 | 78 s |
| TIC 118555069, i′ | 5 | 18.41 | | 1 → 0 → 0 → 0 → 0 | −0.78 | −0.12 | 76 s |
| TOI-3884, 12 Dec, r′ | 5 | 21.91 | | 6 → 3 → 2 → 3 → 3 | — | −1.69 | 257 s |
| TOI-3884, 14 Dec, r′ | 5 | 20.37 | | 13 → 2 → 2 → 2 → 2 | −1.32 | −1.32 | 223 s |
| **DECam** 15 Mar, r, CCD 37 | 5 | 23.65 | | 0 → 0 → 0 → 1 → 1 | −0.96 | +0.04 | 123 s |
| 18 Mar, z, CCD 9 | 5 | 19.97 | | 2,998 → 129 → 128 → 110 → 702 → 679 | — | — | 5,610 s |
| 21 Mar, r, CCD 32 | 5 | 23.57 | | 1 → 1 → 1 → 1 → 1 | −0.91 | −0.09 | 81 s |

A dash is a V50 that the fractions found do not define: half is never
reached, or is reached more than once. The z set took 5,421 s in the fourth
run, most of it in dropping tracklets that share two points with a longer
one; that check now looks only at those sharing a point.

### Expectations, by run

The first run's value is given first, then the second's, then the fourth's,
then the seventh's, the eighth's (1.8.0), the ninth's and the tenth's, the
last (scaled uncertainties).

| | ZTF | Las Cumbres | DECam |
|:--|:--|:--|:--|
| 1. V50 frame by frame, median | −0.71 (5 sets) → −1.00 → −1.18 → −0.62 → −0.62 → −0.62 → −0.62: met | −0.78 → −0.78 → −0.82 → −0.78 → −0.78 → −0.78 → −0.78: met | −0.90 → −0.90 → −0.90 → −0.94 → −0.94 → −0.94 → −0.94: met |
| 2. catalogued against synthetic | met (all seven runs) | met (all seven runs) | met (all seven runs) |
| 3. unidentified per set | 10.2 → 8.5 → 0.3 → 0.2 → 0.3 → 0.3 → 0.3: met | 4.5 → 4.5 → 1.0 → 0.8 → **3.8** → 1.2 → 1.2: met | 1,000 → 1,000 → 43.0 → 37.0 → 234.7 → 227.0 → 227.3: **not met** |
| 4. synthetic, positions: deviation, within 2 | 1.38, 91% → 1.36, 92% → 1.39, 92% → 1.46, 87% → 1.43, 88% → 1.43, 88% → 1.09, 93%: met | 1.49, 90% → 1.47, 90% → 1.47, 90% → 1.48, 88% → 1.45, 88% → 1.43, 88% → 1.19, 92%: met | 1.16, 92% → 1.19, 92% → 1.22, 92% → 1.28, 92% → 1.24, 92% → 1.24, 92% → 1.24, 92%: met |
| 5. catalogued against JPL: deviation (points) | 1.67 (23) → 1.67 (23) → 1.67 (23) → 1.84 (23) → 1.84 (23) → 1.84 (23) → 1.44 (23): met | 1.44 (27) → 1.20 (27) → 1.20 (27) → 1.06 (31) → 1.06 (31) → 1.06 (31) → 0.87 (31): met | 1.40 (8) → 1.19 (12) → 1.19 (12) → 1.14 (12) → 1.14 (12) → 1.14 (12) → 1.33 (8): met |
| synthetic, magnitudes: deviation (robust) | 4.04 (1.11) → 3.06 (0.73) → 2.79 (0.71) → 1.39 (0.78) → 1.41 (0.78) → 1.41 (0.78) → 1.41 (0.78) | 5.51 (1.17) → 1.18 (0.85) → 1.13 (0.85) → 1.21 (0.90) → 1.18 (0.89) → 1.17 (0.88) → 1.17 (0.88) | 3.05 (1.17) → 0.88 (0.84) → 0.89 (0.84) → 0.98 (0.86) → 0.98 (0.86) → 0.98 (0.86) → 0.98 (0.86) |

ZTF's third run had 4.2 unidentified tracklets per set, DECam's 43.3. On
Las Cumbres, expectation 4's deviation is within 1.5 but the fraction
within 2 falls just under 90% (it rounds to 90%).

In the first run, ZTF's V50 is the median over 5 sets because f0382_c15 had
no limit (section 3). DECam's catalogued points rose from 8 to 12 between
the first two runs: the asteroids were the same, and the cause was not
traced.

### Fraction found by V − L, last run, all sets together

| V − L | ZTF: injected | frame by frame | with stacking | Las Cumbres: injected | frame by frame | with stacking | DECam: injected | frame by frame | with stacking |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| −2.00 to −1.75 | 65 | 52% | 54% | 55 | 76% | 89% | 25 | 60% | 60% |
| −1.75 to −1.50 | 51 | 69% | 69% | 75 | 67% | 71% | 29 | 69% | 69% |
| −1.50 to −1.25 | 61 | 64% | 64% | 63 | 63% | 67% | 30 | 60% | 60% |
| −1.25 to −1.00 | 54 | 57% | 57% | 64 | 48% | 50% | 35 | 57% | 66% |
| −1.00 to −0.75 | 62 | 61% | 61% | 62 | 45% | 52% | 32 | 22% | 44% |
| −0.75 to −0.50 | 69 | 42% | 42% | 42 | 14% | 38% | 24 | 0% | 38% |
| −0.50 to −0.25 | 57 | 21% | 23% | 64 | 8% | 28% | 35 | 3% | 54% |
| −0.25 to 0.00 | 65 | 6% | 8% | 60 | 2% | 8% | 36 | 0% | 36% |
| 0.00 to +0.25 | 64 | 0% | 0% | 62 | 0% | 3% | 26 | 0% | 27% |
| +0.25 to +0.50 | 52 | 0% | 0% | 53 | 0% | 6% | 28 | 0% | 7% |

DECam's columns include the z set, where 1 of 100 was found (2 in the fourth
run, none in the second and third).

## 5. The magnitudes, and the photometry replaced

In the first run, the synthetic asteroids' magnitude errors over their
uncertainties had a deviation of 3–5.5, while the robust deviation was
1.1–1.2. A few points were far off. On DECam these were points up to 1.3 mag
too bright: a star in the aperture.

The candidate photometry was then changed in two ways:

- **What lies still under a candidate is taken out.** The same aperture is
  measured where the candidate was in the frames where its tracklet has
  moved clear of it (by twice the aperture plus the FWHM). The median of
  those, scaled by the frames' zero points, is subtracted, with its error.
- **The noise is measured, not computed.** The aperture's noise is measured
  in 400 apertures placed at random in empty places of the frame. The
  frame's pixel scatter missed the sky's correlations.

The change was declared, then checked on the 13 Pan-STARRS1 sets of
[Uncertainties](uncertainties.md) with the same synthetic asteroids
(section 2 there, fourth run), before this test was run again. There it met
all four expectations:

- magnitude deviation from 2.35 to 1.06, robust from 1.24 to 0.97;
- points beyond 5σ from 0.9% to 0.1%;
- positions 0.95 → 0.91.

On the other telescopes, the second run brought DECam to 0.88 (robust 0.84)
and Las Cumbres to 1.18 (0.85). ZTF fell only to 3.06, with a robust 0.73:
its bulk is right, but a few points remain far off. The cause has not been
found.

## 6. What it means

**What holds.** On instruments of 1.01 to 0.263″/px and apertures of 0.4 to
4 m, with nothing set for them, the search reaches the same depth relative
to the frames' limit as on Pan-STARRS1. It finds catalogued asteroids as
often as synthetic ones. Its position uncertainties, scaled by the frames'
own stars, hold on synthetic asteroids on all three (1.09–1.24); before
that scaling they were 1.4 times too small on ZTF and Las Cumbres. Against
JPL they hold on all three, on small samples (23, 31 and 8 points).

**False candidates.** In the second run the search left too many on
crowded fields: 34 and 17 on ZTF's f0382_c06 and c13, 13 on Las Cumbres'
TOI-3884 field on 14 December. They were stars left by the subtraction,
faint noise, and stars missing from Gaia answers cut short. With the two
tests and whole answers, ZTF leaves 0.2 per set and Las Cumbres 0.8, with
as many synthetic asteroids found; on Pan-STARRS1 the tests took out 10 of
14 other tracklets and none of 452 synthetic asteroids.

**DECam's z set.** It is in the galactic bulge (DECaPS, l ≈ 1.5°,
b ≈ −3.7°): five 30 s exposures in morning twilight, the sky rising from
717 to 5,946 counts, and the seeing twice as large on one frame as on the
others. It still leaves 110 unidentified tracklets and finds 1 of its 100
synthetic asteroids, even those 2 mag brighter than L. Its L, 19.97, is
measured in empty apertures, which a field this crowded has few of. Most
of its synthetic asteroids are lost where the pieces of a trail are merged,
among clusters of star residuals; a smaller merging radius found 7 but left
2,745 unidentified tracklets (section 3). The cause is the crowding, not the
seeing: the field holds 112,893 Gaia stars, against 394 on the r set of 15
March, and its difference images 3,415–22,213 detections per frame, against
30–166 there, at the same FWHM (`examples/injection_stages.jl` and
`examples/merge_density.jl`). A template that is the median of the same
five frames, aligned to the pixel and not matched in PSF, cannot take out a
field this dense. What it needs is a PSF-matched subtraction against a deep
reference image of another night ([`zogy_subtract`](@ref) exists, but
[`analyze_set`](@ref) does not use it); until then such fields are a
limitation of the search, and [`analyze_set`](@ref) is not to be trusted on
them.

**ZTF.** Even bright synthetic asteroids are found only 52–69% of the time.
Its sets span 13–22 min, so objects slower than 38–69″/h move less than four
seeings across the frames and are subtracted with the stars: `analyze_set`
warns of this on every ZTF set. Its catalogued positions are off by more
than their uncertainties (deviation 1.84, robust 1.83) on 23 points of 3
sets, with the whole Gaia catalogue as without it. The frames' fit is not
the cause: Gaia stars on the same frames, measured as a candidate is and
with the uncertainty a candidate there would get
(`examples/star_astrometry.jl`), are about right where the fit's term or
the Cramér–Rao bound dominates (0.95–1.03 and 0.71–1.06), and 1.19–1.46
times their uncertainty where the two are alike. Las Cumbres' stars are
there too, at 1.23 and 1.31. The uncertainty is short at intermediate
signal-to-noise on every instrument tried, a little more on ZTF; what was
left of ZTF's 1.84 was its few catalogued asteroids' own. With the
uncertainty scaled by those stars it is 1.44; on 18 new ZTF sets the
deviation was 1.23 without the scaling and 1.00 with it, on 150 points of
33 asteroids ([Uncertainties](uncertainties.md)). Its magnitudes' deviation is 1.39, robustly 0.78.

**Not tested here:** fields far from the ecliptic, and instruments other
than these three.
