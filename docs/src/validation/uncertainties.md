# Uncertainties of positions and magnitudes

## Summary

[`analyze_set`](@ref) gives each measured point an uncertainty in position
(`pos_err`, arcsec per axis) and in magnitude (`mag_err`), and
[`ades_psv`](@ref) reports them to the MPC as `rmsRA`, `rmsDec` and `rmsMag`.
Against JPL's ephemerides of the 12 numbered asteroids identified on 11
Pan-STARRS1 campaign sets (45 points), the position errors divided by the
uncertainties have a standard deviation of 1.06 (robustly 1.02), 67% of them
within 1 and 93% within 2, and no offset: −0.007″ in RA, −0.019″ in Dec
(1.19 before the frame's FWHM was measured right, which sets the bound on
the centroid). On
synthetic asteroids the magnitude uncertainties were about right for most
points (robust deviation 1.2) and far too small for a few, stars in the
aperture; since the photometry takes out what lies still and measures the
noise in empty apertures, their deviation is 1.06 (robust 0.97), and 1.15
(robust 1.04) with the synthetic asteroids drawn as wide as the stars; the position ones first came out 1.5 times too small with a
mean offset of 0.05″, which were the test's: placed through the same fit as
the search's, the errors are smaller than the uncertainties and the offset
is gone. A first model of the position uncertainty was 4 times too small and
was changed; every run is reported below. On ZTF the uncertainties were
short; scaled by the frames' own stars, on 18 ZTF sets not used before
they give 1.00 against JPL (150 points) and 1.16 on synthetic asteroids,
and 1.16 here (section 4).

## 1. What is given

**Magnitude.** The aperture's noise, from the sky's scatter and the source's
own photons through the header's `GAIN` (1 without one), with the zero
point's: the scatter of its Gaia stars over the square root of their number.

**Position, per axis.** Two parts in quadrature. The Cramér–Rao bound for
the centroid of a Gaussian of the frame's FWHM on that noise, what an ideal
centroid could reach. And the frame's astrometric fit: the scatter of its
Gaia stars about it, per axis. The fit is affine, so the field's distortion
stays in its residuals, and a target's position carries it as a star's does.
Where only an offset was fitted the uncertainty is unknown (`NaN`, an empty
field in the ADES report).

The two are then scaled by the frames' own stars. Isolated Gaia stars (no
neighbour within 6″) are measured as a candidate is, and their errors over
that uncertainty are grouped by the share of the two parts (the bound over
the fit's term: under 0.5, 0.5–0.8, 0.8–1.25, 1.25–2, over 2). A group's
deviation, never below 1 and only with 60 stars or more, scales a
candidate's uncertainty in it (section 4).

## 2. Synthetic asteroids

**Design**, declared before running (`examples/uncertainty_test.jl`): the 13
Pan-STARRS1 sets of IASC campaigns in `data/real/iasc`, 60 synthetic
asteroids added to each ([`inject_movers`](@ref), V 19.5–22.0, 5–100″/h),
searched by [`analyze_set`](@ref) with its defaults. Every point of a
tracklet matched to a synthetic asteroid, against its true position and
magnitude in that frame. If the uncertainties are right, the errors divided
by them have a standard deviation of 1, 68% within 1 and 95% within 2. Two
sets marked unreliable by `analyze_set` are left out.

**First run** (seeds 4000 + the set's place): the astrometric part was the
fit's error of its mean, its scatter over the square root of the number of
stars. That is far too small:

| | Points | Error, median | Uncertainty, median | Deviation (robust) | Within 1 / 2 |
|:--|--:|--:|--:|--:|--:|
| Position | 1,899 | 0.073″ | 0.018″ | 22.8 (5.5) | 17% / 32% |
| Magnitude | 1,899 | 0.042 | 0.048 | 2.89 (1.19) | 56% / 85% |

**Second run**, with the astrometric part changed to the stars' scatter, on
new seeds (5000 + the set's place) so that the model is not checked on the
data that changed it:

| | Points | Error, median | Uncertainty, median | Deviation (robust) | Within 1 / 2 |
|:--|--:|--:|--:|--:|--:|
| Position, all | 1,897 | 0.076″ | 0.072″ | 4.60 (1.51) | 49% / 71% |
| V 19.5–20.5 | 806 | 0.071″ | 0.070″ | 4.78 (1.44) | 51% / 71% |
| V 20.5–21.5 | 798 | 0.078″ | 0.074″ | 4.63 (1.52) | 49% / 71% |
| V 21.5–22.0 | 293 | 0.094″ | 0.080″ | 3.95 (1.65) | 46% / 70% |
| stacked tracklets | 92 | 0.114″ | 0.098″ | 4.06 (1.77) | 42% / 67% |
| Magnitude, all | 1,897 | 0.045 | 0.049 | 2.00 (1.23) | 54% / 84% |
| V 19.5–20.5 | 806 | 0.028 | 0.029 | 1.35 (1.17) | 49% / 81% |
| V 21.5–22.0 | 293 | 0.095 | 0.119 | 2.53 (1.21) | 58% / 89% |

The position errors had a mean of +0.051″ in RA and −0.047″ in Dec. The
synthetic asteroids are placed through each frame's own astrometric fit,
while `analyze_set` measures through the frames' fit made together, so the
offset could be the test's or the pipeline's. The deviations well above the
robust ones come from a few points far off, likely ones blended with stars.

**Third run**, after [`inject_movers`](@ref) came to fit the frames together
as `analyze_set` does (found on [the sets kept aside](holdout.md): its own
fits were up to 1″ from the joint one on 5 frames of these sets). Declared
before it: if the two fits' disagreement was the cause, a deviation closer to
1 than 1.5 and a smaller offset. Same seeds; the asteroids drawn differ, as
each one's noise depends on its frame's zero point.

| | Points | Error, median | Uncertainty, median | Deviation (robust) | Within 1 / 2 |
|:--|--:|--:|--:|--:|--:|
| Position, all | 1,968 | 0.026″ | 0.072″ | 0.95 (0.53) | 87% / 98% |
| V 19.5–20.5 | 829 | 0.019″ | 0.070″ | 0.84 (0.39) | 94% / 99% |
| V 20.5–21.5 | 827 | 0.032″ | 0.073″ | 0.97 (0.64) | 85% / 98% |
| V 21.5–22.0 | 312 | 0.047″ | 0.079″ | 1.12 (0.86) | 73% / 95% |
| stacked tracklets | 104 | 0.055″ | 0.098″ | 0.89 (0.79) | 81% / 97% |
| Magnitude, all | 1,968 | 0.044 | 0.051 | 2.35 (1.24) | 53% / 84% |

The mean error is −0.002″ in RA and +0.001″ in Dec. The offset and the
excess were the test's. The position uncertainties are now larger than the
errors on synthetic asteroids, as they should be: a synthetic asteroid is
placed through the same fit it is measured through, so it carries none of
the fit's error, which the uncertainty includes and a real asteroid carries
(section 3).

**Fourth run**, after the candidates' photometry changed, on finding
magnitudes up to 1.3 mag too bright on DECam ([Other telescopes](telescopes.md)):
a star in the aperture. What lies still under a candidate is now taken out,
measured where the candidate was in the frames its tracklet has moved clear
of, and the aperture's noise is measured in 400 empty apertures instead of
computed from the frame's pixel scatter. Declared before it: the
magnitudes' deviation and robust deviation both between 0.8 and 1.25, fewer
than 1% of points beyond 5, and the positions' deviation within 0.1 of the
third run's. Same sets and seeds, so the same asteroids.

| | Points | Error, median | Uncertainty, median | Deviation (robust) | Within 1 / 2 | Beyond 5 |
|:--|--:|--:|--:|--:|--:|--:|
| Position, all | 1,968 | 0.026″ | 0.072″ | 0.91 (0.53) | 87% / 98% | |
| Magnitude, all | 1,968 | 0.048 | 0.074 | 1.06 (0.97) | 67% / 94% | 0.1% (0.9% before) |
| V 19.5–20.5 | 829 | 0.032 | 0.040 | 1.11 (1.05) | 60% / 93% | 0.1% |
| V 20.5–21.5 | 827 | 0.061 | 0.100 | 1.00 (0.90) | 70% / 95% | 0.0% |
| V 21.5–22.0 | 312 | 0.111 | 0.174 | 0.95 (0.83) | 76% / 96% | 0.0% |
| stacked tracklets | 104 | 0.164 | 0.230 | 1.07 (0.90) | 69% / 90% | 0.0% |

All four expectations are met: the magnitude uncertainties are now the
right size, and the few points far off are gone.

**Fifth and sixth runs**, after the FWHM, which sets the Cramér–Rao bound
and the synthetic asteroids' width, was found held to about 4.5 px where
these stars are up to 6 px wide ([How faint](faint.md)). Declared before
the fifth: both deviations between 0.8 and 1.25, fewer than 1% of points
beyond 5. The positions held (1.19, robust 0.89), the magnitudes did not:
1.72 (robust 1.52), 3.9% beyond 5. The bright synthetic asteroids came out
0.02–0.26 mag fainter than drawn, set by set as the share of the drawn
Gaussian that falls outside the zero point's 5 px aperture: from 1% at a
FWHM of 4 px to 13% at 5.8. [`inject_movers`](@ref) had put the
aperture's counts into the whole Gaussian; each asteroid is now as bright
inside that aperture as a star of its magnitude. The sixth run, declared
before it with the same expectations and the positions within 0.1 of the
fifth's, same sets and seeds:

| | Points | Error, median | Uncertainty, median | Deviation (robust) | Within 1 / 2 | Beyond 5 |
|:--|--:|--:|--:|--:|--:|--:|
| Position, all | 1,749 | 0.045″ | 0.074″ | 1.20 (0.90) | 72% / 93% | |
| Magnitude, all | 1,749 | 0.044 | 0.059 | 1.15 (1.04) | 62% / 93% | 0.2% |
| V 19.5–20.5 | 929 | 0.034 | 0.041 | 1.22 (1.02) | 59% / 90% | 0.4% |
| V 20.5–21.5 | 660 | 0.061 | 0.091 | 1.00 (0.96) | 67% / 96% | 0.0% |
| V 21.5–22.0 | 160 | 0.111 | 0.168 | 1.05 (1.01) | 63% / 96% | 0.0% |
| stacked tracklets | 128 | 0.124 | 0.173 | 0.98 (1.02) | 63% / 97% | 0.0% |

All met. The synthetic asteroids' position errors are larger than in the
fourth run (a median 0.045″ against 0.026″), now that they are as wide as
the stars, and their deviation is 1.20 where it was 0.91.

**At version 1.8.0**, with its search defaults (faster speeds, the trail
test, the stacked search's new threshold), same sets, seeds and
expectations: 1,906 points, 157 more, nearly all from stacking. Positions
1.17 (robust 0.89), 72% / 93%; magnitudes 1.13 (robust 1.02), 64% / 93%,
0.2% beyond 5; by brightness 1.22, 0.99 and 0.97, and 0.93 on the 288
stacked points. All met.

## 3. Catalogued asteroids

**Design**, declared before running (`examples/known_astrometry_test.jl`):
the same 13 sets as they are, nothing added, searched by `analyze_set` with
its defaults. Every point of every tracklet identified as a catalogued
asteroid, against JPL Horizons' astrometric position of that asteroid from
F51 at the point's epoch. Horizons' own uncertainty is left out, which for a
numbered asteroid is milliarcseconds; points of unnumbered ones reported
apart. No offset means the mean errors over the sets within 2 standard
errors of 0. One set is marked unreliable; one other has no identified
asteroid.

| | Points | Objects | Error, median | Uncertainty, median | Deviation (robust) | Within 1 / 2 | Mean error RA, Dec |
|:--|--:|--:|--:|--:|--:|--:|:--|
| numbered | 45 | 12 | 0.055″ | 0.080″ | 1.19 (1.01) | 64% / 91% | −0.007″, −0.019″ |
| unnumbered | 47 | 13 | 0.057″ | 0.067″ | 1.63 (1.27) | 56% / 86% | +0.057″, −0.003″ |

One unnumbered asteroid, 2019 UA185, is left out of the table: its 3 points
are some 10° from JPL's position, whose orbit rests on 11 observations over 8 days
in 2019 (the MPC's, which identified it, is a later one). Of the rest, 2016
SX110's 4 points are 0.46″ off in RA together, the way an orbit's error
shows. Over the 11 sets' means the error is +0.043 ± 0.044″ in RA and
−0.012 ± 0.012″ in Dec: no offset.

Run again after the FWHM fix, declared before it (expected: the mean
errors still consistent with 0, the deviation no larger than 1.19). SkyBoT
failed during the run, and JPL's list of the asteroids in each field was
used instead; 2019 UA185 again left out:

| | Points | Objects | Error, median | Uncertainty, median | Deviation (robust) | Within 1 / 2 | Mean error RA, Dec |
|:--|--:|--:|--:|--:|--:|--:|:--|
| numbered | 45 | 12 | 0.055″ | 0.082″ | 1.06 (1.02) | 67% / 93% | −0.007″, −0.019″ |
| unnumbered | 47 | 13 | 0.055″ | 0.070″ | 1.37 (1.00) | 64% / 89% | +0.054″, +0.002″ |

Met: over the 11 sets' means, +0.042 ± 0.044″ in RA and −0.010 ± 0.012″ in
Dec, and the numbered asteroids' deviation is 1.06.

At version 1.8.0, same expectations: the 45 numbered points the same,
1.06 (robust 1.02); 59 unnumbered points of 16 asteroids, 1.26 (robust
0.98), 66% / 92%; over the sets' means +0.023 ± 0.022″ in RA and
−0.000 ± 0.012″ in Dec. Met. 2019 UA185 was 10° off again and is now
left out by the script.

## 4. Scaled by the frames' stars

On ZTF, catalogued asteroids against JPL had a deviation of 1.84 on 23
points, and synthetic asteroids on ZTF and Las Cumbres 1.43 ([Other
telescopes](telescopes.md)). Isolated Gaia stars on the same frames,
measured as a candidate is, had a deviation of 0.8–1.1 where the fit's
term dominates, 1.1–1.5 where it and the bound are alike, and 0.35–1.1
where the bound dominates, on every instrument. A candidate's uncertainty
is now scaled by its frames' stars at the same share of the two (section
1).

**Design**, declared before running (`examples/position_uncertainty_test.jl`),
after developing the scaling on the sets of [Other telescopes](telescopes.md):
20 ZTF sequences of November 2023 not used before, drawn at random (|b| ≥
20°, within 15° of the ecliptic), one quadrant and 5 exposures each,
searched with the defaults, with the scaling and without it, and again with
100 synthetic asteroids. Expected: (1) catalogued asteroids against JPL
with a deviation at most 1.5 and closer to 1 than without the scaling, on
40 points or more; (2) synthetic asteroids at most 1.5, 90% within 2; (3)
the other telescopes' expectations on positions met on every instrument,
none below 0.8; (4) on the Pan-STARRS1 sets of section 2, the positions'
deviation and robust deviation between 0.8 and 1.25.

| | Points | Deviation (robust) | Within 2 | Result |
|:--|--:|--:|--:|:--|
| 1. ZTF, catalogued against JPL | 150 (33 asteroids) | 1.00 (0.83); without the scaling 1.23 (0.94) | | met |
| 2. ZTF, synthetic | 2,587 | 1.16 (0.84) | 92% | met |
| 3. other telescopes, synthetic | 933, 1,182, 679 | ZTF 1.09, Las Cumbres 1.19, DECam 1.24 | 92–93% | met |
| 3. other telescopes, against JPL | 23, 31, 8 | ZTF 1.44, Las Cumbres 0.87, DECam 1.33 | | met |
| 4. Pan-STARRS1, synthetic | 1,906 | 1.16 (0.87) | 94% | met |

Two of the 20 sequences were left out because IRSA served fewer than 4
exposures; none of the 18 searched was marked unreliable. Two failed in the
first pass when Gaia's archive answered with a web page, and ran unchanged
at their first retry.

Not expected: without the scaling, the new ZTF sets gave 1.23, not 1.84;
much of that figure was its 23 points' own. On Pan-STARRS1 the scaling
changed the positions little (1.17 → 1.16), as its stars were already
near 1. DECam had 8 catalogued points against JPL where it had 12; the
scaling does not change what is identified, and the cause was not traced.

## 5. What it means

On catalogued numbered asteroids, where the truth is independent of the
pipeline, the positions have no offset at this level and their
uncertainties are the right size: the reported `rmsRA` and `rmsDec` can be
taken as they are. The sample is small, 45 points of 12 asteroids on one
telescope, and 150 points of 33 asteroids on 18 ZTF sets once the
uncertainties are scaled by the frames' stars. The offset and the larger errors first measured on synthetic asteroids were
the test's: with the frames fitted together for both, they are gone. The magnitude uncertainties, with the photometry of the fourth run, are
the right size on Pan-STARRS1, DECam and Las Cumbres; on ZTF a few points
remain far off ([Other telescopes](telescopes.md)).
