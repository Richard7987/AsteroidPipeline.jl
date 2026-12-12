# How faint, on campaign sets

## Summary

On 11 Pan-STARRS1 sets of IASC campaigns, with 100 synthetic asteroids
injected into each (V 21.0–23.5), [`analyze_set`](@ref) found half of them
down to V 21.34 frame by frame and V 21.95 with stacking (95% intervals
V 21.14–21.64 and 21.78–22.17, resampling whole sets). Between V 22.0 and
22.5, stacking found 79 of 242 where the frame-by-frame search found 11;
fainter than V 22.5, 4 of 423. Stacking lost most where it kept a track
3 FWHM clear of masked pixels, which left a third of some fields
unsearched; keeping clear by the filter's reach instead moved half
found from V 21.56 to 21.65 (sixth run), and scoring a track near a mask in
one frame on its other frames to 21.75 (seventh run), and measuring the threshold on scrambled tracks
the tests keep to 21.95 (eighth run, below). On the sets kept aside the
two found 26% and 18% more synthetic asteroids, each with more other
tracklets than declared, and the second less gain than declared. Pan-STARRS's own pipeline
reaches about V 22 and IASC's searchers find objects 0.30 mag fainter on average
(Miller et al. 2024): on these sets the pipeline stops short of the range
where they work. The frame-by-frame figures are from a fourth run, after the FWHM, which sets
the synthetic asteroids' width, was found held to about 4.5 px where the
stars are up to 6 px wide, and the synthetic asteroids drawn fainter than
their magnitude on wide frames. The third run, with asteroids sharper than
the stars, found half to V 21.72 and 21.84; the first two, with them also
placed up to 1″ off ([Sets kept aside](holdout.md)), to V 21.67 and 21.79.

## 1. Method

[`inject_movers`](@ref) adds asteroids to the set's frames as point sources
with the frames' measured FWHM, moving in straight lines and smeared along
their motion during each exposure; [`analyze_set`](@ref)
searches the result with its defaults, and [`injection_recovery`](@ref) counts
an injected asteroid as recovered when a tracklet follows it. A tracklet
counts for the frame-by-frame search if it is not in the result's `stacked`.
The magnitude where half are found is interpolated between bins of 0.25 mag.

## 2. Data

Declared before running, in `examples/faint_completeness.jl`:

| | |
|:--|:--|
| Sets | the 13 local Pan-STARRS1 sets of IASC campaigns (4 × 45 s each) |
| Injected | 100 per set, V 21.0–23.5 and 5–100″/h drawn uniformly, seed 1000 plus the set's place in the list |
| Search | [`analyze_set`](@ref) with its defaults (stacking on), observatory F51, the MPC's orbits |

Changed after the first run stopped at `XY72_p11`, before any result was seen:
a set whose injection fails, or that [`analyze_set`](@ref) marks unreliable,
is left out. That first run left out three: `XY14_p10`, the damaged set,
marked unreliable; `XY72_p11` and `XY73_p00`, where [`inject_movers`](@ref)
found no photometric zero point in one frame and stopped. Once it injected
into the other frames instead, those two sets were run again with the same
seeds: `XY72_p11` is in the results, `XY73_p00` was marked unreliable and
left out.

## 3. Results

All 11 sets together, 1,100 injected:

| V | Injected | Frame by frame | With stacking |
|:--|:--|:--|:--|
| 21.00–21.25 | 126 | 100 (79%) | 102 (81%) |
| 21.25–21.50 | 118 | 87 (74%) | 89 (75%) |
| 21.50–21.75 | 107 | 59 (55%) | 66 (62%) |
| 21.75–22.00 | 133 | 38 (29%) | 59 (44%) |
| 22.00–22.25 | 100 | 8 (8%) | 17 (17%) |
| 22.25–22.50 | 114 | 0 | 17 (15%) |
| 22.50–22.75 | 105 | 2 (2%) | 3 (3%) |
| 22.75–23.50 | 297 | 1 | 1 |
| **50% found at** | | **V 21.67** | **V 21.79** |
| 95% interval, sets resampled | | V 21.49–21.85 | V 21.59–21.95 |

Each set, with the 5σ limit [`analyze_set`](@ref) reports for it:

| Set | 5σ limit | 50% frame by frame | 50% with stacking | Stacked, not injected |
|:--|:--|:--|:--|:--|
| `XY15_p01` | 22.23 | 21.22 | 21.27 | 3 |
| `XY25_p10` | 23.12 | 22.19 | 22.19 | 0 |
| `XY26_p01` | 23.00 | 21.84 | 21.84 | 0 |
| `XY42_p11` | 22.82 | 21.95 | 22.00 | 0 |
| `XY45_p01` | 22.43 | 21.62 | 21.85 | 1 |
| `XY45_p10` | 22.39 | 21.46 | 21.93 | 1 |
| `XY45_p11` | 22.31 | 21.46 | 21.50 | 0 |
| `XY54_p10` | 22.81 | 21.78 | 21.85 | 0 |
| `XY72_p01` | 22.64 | 21.76 | 21.79 | 0 |
| `XY72_p11` | 22.59 | 21.67 | 21.67 | 0 |
| `XY73_p01` | 22.66 | 21.55 | 21.55 | 0 |

The 5 stacked tracklets not injected are among the ones stacking adds on the
same sets without injections ([Fainter objects by stacking](stacking.md)): two
catalogued asteroids and a diffuse patch on `XY15_p01`, and one candidate each
on `XY45_p01` and `XY45_p10`.

These figures are from a second run, with the dipole test
([Real or false](real-bogus.md)) in both searches. Without it the 50% points
were V 21.68 and 21.81, 4 more asteroids were found between V 21.25 and 22.0
(3 on `XY26_p01`, whose 50% point was 21.98, and 1 on `XY25_p10`), and stacking added a sixth
tracklet, barely visible, on `XY25_p10`; nothing changed fainter than V 22.0.

### Third run: the injection fixed

[`inject_movers`](@ref) had fitted each frame's astrometry on its own, and on
5 frames of these sets that fit was 0.8–1.05″ from the frames' joint fit
the search uses (and failed on one frame of `XY72_p11`), so asteroids were
placed up to 1″ from where they are measured, against a recovery radius of
1.5″. It now fits them together. Run again with the same seeds and
settings, declared before running; the asteroids drawn differ, as each
one's noise depends on its frame's zero point.

| V | Injected | Frame by frame | With stacking |
|:--|:--|:--|:--|
| 21.00–21.25 | 113 | 97 (86%) | 97 (86%) |
| 21.25–21.50 | 112 | 95 (85%) | 100 (89%) |
| 21.50–21.75 | 101 | 68 (67%) | 74 (73%) |
| 21.75–22.00 | 97 | 22 (23%) | 45 (46%) |
| 22.00–22.25 | 109 | 17 (16%) | 37 (34%) |
| 22.25–22.50 | 122 | 9 (7%) | 16 (13%) |
| 22.50–22.75 | 116 | 3 (3%) | 13 (11%) |
| 22.75–23.50 | 330 | 3 | 5 |
| **50% found at** | | **V 21.72** | **V 21.84** |
| 95% interval, sets resampled | | V 21.60–21.80 | V 21.71–22.04 |

| Set | 5σ limit | 50% frame by frame | 50% with stacking | Stacked, not injected |
|:--|:--|:--|:--|:--|
| `XY15_p01` | 22.23 | 21.22 | 21.55 | 3 |
| `XY25_p10` | 23.12 | 22.23 | 22.23 | 0 |
| `XY26_p01` | 23.00 | 22.24 | 22.24 | 0 |
| `XY42_p11` | 22.82 | 21.83 | 21.93 | 0 |
| `XY45_p01` | 22.43 | 21.62 | 21.62 | 1 |
| `XY45_p10` | 22.39 | 21.52 | 21.52 | 1 |
| `XY45_p11` | 22.31 | 21.49 | 21.53 | 0 |
| `XY54_p10` | 22.81 | 21.90 | 21.99 | 0 |
| `XY72_p01` | 22.64 | 21.73 | 21.80 | 0 |
| `XY72_p11` | 22.60 | 21.66 | 21.97 | 0 |
| `XY73_p01` | 22.66 | 21.78 | 21.88 | 0 |

The tables above it are the first two runs, with the injection as it was.

### Fourth run: the FWHM and the injection fixed

The FWHM had been measured in a 7×7 px box, which held it to about 4.5 px:
on these frames 3.8–4.1 px, where the stars are 4.7–6.0 px wide by
Gaussian-weighted moments matched to each star (4.9–5.6 px at half maximum
on the widest). It sets the frames' 5σ limit and the width of the synthetic
asteroids, so the asteroids had been drawn narrower than the stars. Run
again once it was measured with those moments, declared before running,
half were found at V 21.28 frame by frame and 21.49 with stacking. The
declared change, at most 0.4 mag brighter, was met with stacking (0.35) and
not frame by frame (0.44).

That run showed a second fault. [`inject_movers`](@ref) had put the counts
of the zero point's 5 px aperture into the whole Gaussian, which a 5 px
aperture holds 99% of at a FWHM of 4 px and 87% of at 5.8: the bright
synthetic asteroids came out 0.02–0.26 mag fainter than drawn, the most on
the widest frames ([Uncertainties](uncertainties.md)). Each is now as
bright inside that aperture as a star of its magnitude. Run again, declared
before running (expected: between the third run and the one just
described):

| V | Injected | Frame by frame | With stacking |
|:--|:--|:--|:--|
| 21.00–21.25 | 114 | 73 (64%) | 82 (72%) |
| 21.25–21.50 | 105 | 50 (48%) | 62 (59%) |
| 21.50–21.75 | 105 | 29 (28%) | 49 (47%) |
| 21.75–22.00 | 111 | 22 (20%) | 36 (32%) |
| 22.00–22.25 | 128 | 9 (7%) | 24 (19%) |
| 22.25–22.50 | 114 | 2 (2%) | 8 (7%) |
| 22.50–23.50 | 423 | 0 | 1 |
| **50% found at** | | **V 21.34** | **V 21.56** |
| 95% interval, sets resampled | | V 21.14–21.64 | V 21.26–21.88 |

Met: both 50% points lie between the two runs'. The asteroids drawn are
the same as in the run before it, but not as in the third run's, as each
one's noise depends on its frame's FWHM. `XY14_p10` is left out by the
injection, which finds no star bright and isolated enough to measure its
PSF, rather than by [`analyze_set`](@ref), which marks it unreliable.

| Set | 5σ limit | 50% frame by frame | 50% with stacking | Stacked, not injected |
|:--|:--|:--|:--|:--|
| `XY15_p01` | 21.72 | — | — | 2 |
| `XY25_p10` | 23.01 | 22.10 | 22.10 | 0 |
| `XY26_p01` | 22.84 | 21.97 | 22.12 | 0 |
| `XY42_p11` | 22.55 | 21.31 | 21.73 | 0 |
| `XY45_p01` | 22.02 | — | — | 0 |
| `XY45_p10` | 22.00 | — | 21.16 | 1 |
| `XY45_p11` | 21.88 | — | 21.18 | 0 |
| `XY54_p10` | 22.65 | 21.70 | 21.79 | 0 |
| `XY72_p01` | 22.38 | 21.47 | 21.56 | 1 |
| `XY72_p11` | 22.34 | 21.38 | 21.51 | 0 |
| `XY73_p01` | 22.42 | 21.33 | 21.45 | 0 |

A dash: fewer than half found in the brightest bin, V 21.0–21.25, so the
50% point is brighter than the range injected. The 5σ limits are 0.1–0.5
mag brighter than before, the most on the widest frames, as the limit's
aperture is the FWHM. The 50% points are 0.38 mag brighter frame by frame
and 0.28 with stacking than the third run's. Of that, the injection's
fault made 0.06–0.07 (the run before this one), and the rest is the
synthetic asteroids now as wide as the stars: the earlier runs measured
the depth for objects sharper than these frames show any.

### Where stacking loses them

`examples/stack_loss_budget.jl`, declared before running, follows each
synthetic asteroid of the fourth run through [`stack_search`](@ref)'s steps,
each counted among those that passed the one before:

| Step | All, 1,100 | Not found frame by frame, 915 |
|:--|:--|:--|
| on every frame | 1,100 | — |
| motion within what is searched | 1,099 | — |
| track clear of masked pixels by 3 FWHM | 403 | 314 |
| a 3σ peak on it in the first frame | 295 | 206 |
| and in the last | 261 | 172 |
| score along its track at the threshold | 166 | 80 |
| found | 156 | 74 |

The clearance came first and left out 696, at every magnitude. On four sets
it left 28–43% of the field unsearched, mostly near the input's blank pixels
(the gaps between the detector's cells, 11–12% of each frame's pixels).
Seeding from 3σ peaks in the first and last frames left out 142 more, but
nearly all of them fall short of the threshold anyway: had every start and
motion been searched, the same score would have reached it for 173, 7 more
than the 166 seeded. With the frames' values summed over √N in place of the
faintest frame's, 218 would reach that threshold, which was measured for
the faintest frame's score, not for the sum.

Measured again after the sixth run, with the track kept clear by the
filter's reach as [`stack_search`](@ref) now does (declared before running,
a diagnostic with nothing expected but that the steps after the clearance
lose more):

| Step | All, 1,100 | Not found frame by frame, 915 |
|:--|:--|:--|
| on every frame | 1,100 | — |
| motion within what is searched | 1,099 | — |
| track clear of masked pixels by 1.27 FWHM | 602 | 471 |
| a 3σ peak on it in the first frame | 437 | 306 |
| and in the last | 390 | 259 |
| score along its track at the threshold | 223 | 105 |
| found | 212 | 98 |

The clearance still left out 497. Of the 390 seeded, 167 fall short of the
threshold; had every start and motion been searched, 229 would reach it,
and 287 with the summed score (against a threshold measured for the other).

### Fifth and sixth runs: the clearance and shared spots

A track's values draw on a masked pixel only within the matched filter's
reach, 3σ of the PSF (1.27 FWHM), not 3 FWHM. With that clearance, declared
before running (expected: half found with stacking at least 0.1 mag fainter
than V 21.56, and no more than 4 stacked tracklets not injected), half were
found at V 21.65 with stacking, 286 in all against 262. Neither was met:
0.09 mag, and 7 not injected. The frame-by-frame search did not change.

Checked after that run: the 3 new tracklets not injected were 2020 HW140,
a catalogued asteroid; one on `XY45_p01` at V 21.75, moving as the field's
catalogued asteroids do (33″/h against 39″/h, 14° apart), its points
0.10″ off a straight line; and one on `XY25_p10` at V 22.58, 0.38″ off,
ending on a patch of extended light beside a masked star where four tracks
above the threshold met. [`stack_search`](@ref) dropped tracks through one
spot only among those its other tests had kept: three fell to the dipole
and elongation tests, and the fourth was kept. It now applies that rule
first, among all tracks above the threshold.

Run again, declared before running: half found with stacking at V 21.60 or
fainter, and no more than 2 stacked tracklets neither injected nor
catalogued. The 2 was meant as the fifth run's count less the one on
`XY25_p10`, but that count is 3 (4 less 1): the declared number was a slip
of arithmetic, made before the run, and is kept as declared.

| V | Injected | Frame by frame | With stacking |
|:--|:--|:--|:--|
| 21.00–21.25 | 114 | 73 (64%) | 85 (75%) |
| 21.25–21.50 | 105 | 50 (48%) | 69 (66%) |
| 21.50–21.75 | 105 | 29 (28%) | 54 (51%) |
| 21.75–22.00 | 111 | 22 (20%) | 43 (39%) |
| 22.00–22.25 | 128 | 9 (7%) | 28 (22%) |
| 22.25–22.50 | 114 | 2 (2%) | 7 (6%) |
| 22.50–23.50 | 423 | 0 | 0 |
| **50% found at** | | **V 21.34** | **V 21.65** |
| 95% interval, sets resampled | | V 21.14–21.64 | V 21.37–21.94 |

Half found at V 21.65: met. Stacked tracklets neither injected nor
catalogued: 3, met against the count meant and not against the 2 declared.
The synthetic asteroids found are the fifth run's, and the tracklet on
`XY25_p10` is gone. The other 3 are on `XY45_p01`, `XY45_p10` and
`XY72_p01`. The second run had one each on the first two sets, and
stacking finds candidates there without injections ([Fainter objects by
stacking](stacking.md)); whether they are the same was not checked.

| Set | 5σ limit | 50% frame by frame | 50% with stacking | Stacked, not injected | Of those, not catalogued |
|:--|:--|:--|:--|:--|:--|
| `XY15_p01` | 21.72 | — | 21.70 | 2 | 0 |
| `XY25_p10` | 23.01 | 22.10 | 22.10 | 0 | 0 |
| `XY26_p01` | 22.84 | 21.97 | 22.12 | 0 | 0 |
| `XY42_p11` | 22.55 | 21.31 | 21.58 | 0 | 0 |
| `XY45_p01` | 22.02 | — | 21.41 | 1 | 1 |
| `XY45_p10` | 22.00 | — | 21.23 | 1 | 1 |
| `XY45_p11` | 21.88 | — | 21.18 | 0 | 0 |
| `XY54_p10` | 22.65 | 21.70 | 21.98 | 0 | 0 |
| `XY72_p01` | 22.38 | 21.47 | 21.70 | 1 | 1 |
| `XY72_p11` | 22.34 | 21.38 | 21.51 | 1 | 0 |
| `XY73_p01` | 22.42 | 21.33 | 21.42 | 0 | 0 |

The most gained were 0.19 mag on `XY54_p10` and 0.14 on `XY72_p01`, two
of the four sets where the old clearance left 39–43% of the field out; on
another, `XY45_p11`, nothing changed. `XY42_p11` lost 0.15, which was not
looked into.

### Seventh run: a frame left out

Most of those the clearance still leaves out come near a mask in one frame
only. With `masked_frame` (on by default), [`stack_search`](@ref) scores
such a track, on 4 frames or more, on the others (the faintest of them
times √(N−1)) and leaves that frame out of the tracklet; these tracks are
held to a threshold of their own, measured on scrambled orders as the
other is, on tracks of their kind.

It was chosen on these 11 sets, with each set's stacked-search inputs saved
once and [`stack_search`](@ref) run on them: before it, 216 synthetic
asteroids found and 22 other tracklets. Tried first, the frames' values
summed over √N as the score: 124 and 16, since the threshold rose with it
(to 95 on `XY25_p10`), sums over scrambled orders reaching it from two
frames' residuals. Then the frame left out with one threshold for both
kinds of track: 178 and 22. With a threshold for each kind, 252 and 27.
These sets are not a test of it; the [sets kept aside](holdout.md#8.-A-frame-left-out-in-stacking)
are.

Declared before running: half found with stacking at V 21.70 or fainter,
and no more than 8 stacked tracklets neither injected nor catalogued (3 in
the sixth run, plus the 5 more other tracklets on the saved inputs).

| V | Injected | Frame by frame | With stacking |
|:--|:--|:--|:--|
| 21.00–21.25 | 114 | 73 (64%) | 87 (76%) |
| 21.25–21.50 | 105 | 50 (48%) | 70 (67%) |
| 21.50–21.75 | 105 | 29 (28%) | 60 (57%) |
| 21.75–22.00 | 111 | 22 (20%) | 47 (42%) |
| 22.00–22.25 | 128 | 9 (7%) | 30 (23%) |
| 22.25–22.50 | 114 | 2 (2%) | 8 (7%) |
| 22.50–23.50 | 423 | 0 | 0 |
| **50% found at** | | **V 21.34** | **V 21.75** |
| 95% interval, sets resampled | | V 21.14–21.64 | V 21.42–21.98 |

Half found at V 21.75: met. Stacked tracklets neither injected nor
catalogued: 4, met. 302 found with stacking, against 286 in the sixth run.

| Set | 5σ limit | 50% frame by frame | 50% with stacking | Stacked, not injected | Of those, not catalogued |
|:--|:--|:--|:--|:--|:--|
| `XY15_p01` | 21.72 | — | 21.70 | 2 | 0 |
| `XY25_p10` | 23.01 | 22.10 | 22.10 | 0 | 0 |
| `XY26_p01` | 22.84 | 21.97 | 22.12 | 0 | 0 |
| `XY42_p11` | 22.55 | 21.31 | 21.58 | 0 | 0 |
| `XY45_p01` | 22.02 | — | 21.41 | 1 | 1 |
| `XY45_p10` | 22.00 | — | 21.30 | 1 | 1 |
| `XY45_p11` | 21.88 | — | 21.18 | 0 | 0 |
| `XY54_p10` | 22.65 | 21.70 | 22.02 | 0 | 0 |
| `XY72_p01` | 22.38 | 21.47 | 22.23 | 2 | 2 |
| `XY72_p11` | 22.34 | 21.38 | 21.51 | 1 | 0 |
| `XY73_p01` | 22.42 | 21.33 | 21.42 | 0 | 0 |

`XY72_p01` gained 0.53 mag and has one tracklet more not catalogued, which
was not looked into; `XY45_p10` gained 0.07, `XY54_p10` 0.04; the rest did
not change.

### Eighth run: the threshold from what the tests keep

The threshold was 1.1 times the best score among scrambled tracks, before
the tests for bright light, dipoles and elongation that every track found
must pass. On some sets a scrambled track those tests drop set it at 17–23,
where tracks that could be found are near 8. [`stack_search`](@ref) now
takes the best among scrambled tracks the tests keep. On the 11 sets' saved
inputs, as for the seventh run, this found 354 synthetic asteroids and 31
other tracklets, against 252 and 27. Also tried there, a matched filter
weighted by the unmasked part of its kernel near masks, with tracks through
it held to a threshold of their own: 8 more found alone and 12 more with
the new threshold, for 3 more other tracklets; not kept. These sets are not
a test of the threshold; the [sets kept aside](holdout.md#9.-The-threshold-from-what-the-tests-keep)
are.

Declared before running: half found with stacking at V 21.90 or fainter,
and no more than 8 stacked tracklets neither injected nor catalogued (4 in
the seventh run, plus the 4 more other tracklets on the saved inputs).

| V | Injected | Frame by frame | With stacking |
|:--|:--|:--|:--|
| 21.00–21.25 | 114 | 73 (64%) | 89 (78%) |
| 21.25–21.50 | 105 | 50 (48%) | 78 (74%) |
| 21.50–21.75 | 105 | 29 (28%) | 77 (73%) |
| 21.75–22.00 | 111 | 22 (20%) | 61 (55%) |
| 22.00–22.25 | 128 | 9 (7%) | 50 (39%) |
| 22.25–22.50 | 114 | 2 (2%) | 29 (25%) |
| 22.50–23.50 | 423 | 0 | 4 (1%) |
| **50% found at** | | **V 21.34** | **V 21.95** |
| 95% interval, sets resampled | | V 21.14–21.64 | V 21.78–22.17 |

Half found at V 21.95: met. Stacked tracklets neither injected nor
catalogued: 5, met; 10 not injected in all. 388 found with stacking,
against 302 in the seventh run.

| Set | 5σ limit | 50% frame by frame | 50% with stacking | Stacked, not injected | Of those, not catalogued |
|:--|:--|:--|:--|:--|:--|
| `XY15_p01` | 21.72 | — | 21.70 | 2 | 0 |
| `XY25_p10` | 23.01 | 22.10 | 22.62 | 0 | 0 |
| `XY26_p01` | 22.84 | 21.97 | 22.18 | 0 | 0 |
| `XY42_p11` | 22.55 | 21.31 | 21.82 | 1 | 0 |
| `XY45_p01` | 22.02 | — | 21.52 | 1 | 1 |
| `XY45_p10` | 22.00 | — | 21.30 | 1 | 1 |
| `XY45_p11` | 21.88 | — | 21.67 | 1 | 0 |
| `XY54_p10` | 22.65 | 21.70 | 22.12 | 0 | 0 |
| `XY72_p01` | 22.38 | 21.47 | 22.23 | 2 | 2 |
| `XY72_p11` | 22.34 | 21.38 | 21.59 | 1 | 0 |
| `XY73_p01` | 22.42 | 21.33 | 21.88 | 1 | 1 |

`XY25_p10` gained 0.52 mag, `XY45_p11` 0.49 and `XY73_p01` 0.46, the sets
whose thresholds had been highest; no set lost. On the sets kept aside the
gain was smaller: 1.18 times as many found where these gave 1.40.

### Ninth to eleventh runs: faster speeds and the trail test

With the speed searched set by the field and the sequence (about 1000″/h
instead of 210″/h; [Fast objects and trails](fast.md)), the same synthetic
asteroids were found: half at V 21.34 frame by frame and 21.95 with
stacking. The stacked tracklets neither injected nor catalogued were 4.
Over all tracklets, counted from this run on, there were 15, more than the
11 declared. 6 of them went faster than 210″/h, all frame by frame and of
3 points. With the trail test (a tracklet that trails by 2 FWHM or more
must fit that trail at least as well as a point source), every set found
the same synthetic asteroids again, and the tracklets neither injected nor
catalogued were 9, none of them fast.

### After 1.8.0: what holds the threshold

The goal was half found at V 22.2 with stacking. Two changes to the
score were tried, each as a temporary change to [`stack_search`](@ref), on
these 11 sets' saved stacked-search inputs, the search otherwise as it is (before: 354 synthetic
asteroids found, 31 other tracklets):

| Score | Synthetic found | Other |
|:--|--:|--:|
| the faintest frame times √N (as it is) | 354 | 31 |
| the frames summed but the brightest, over √(N−1) | 39 | 9 |
| the same, every frame at 1σ or more | 84 | 18 |

With the summed scores the threshold rose up to 30 times (318 on
`XY15_p01` against 9.5): on scrambled orders, two or three frames'
residuals summed reach far above what the faintest frame lets through. The
best scrambled tracks that pass the tests (`examples/stack_threshold_diag.jl`)
are not stars' residuals: 1 of the 66 best lies on a Gaia star in every
frame. Many have one frame far brighter than the others (34 to 1,064σ),
which a test of the frames' spread could leave out; but over tracks
scoring 7 or more, such a test (highest less lowest at most 4 plus the
median) would have found an estimated 363 synthetic asteroids instead of
358, with 70 other tracks instead of 67: the threshold is held by tracks
of even light. None was kept. With four frames, the faintest frame's score
is what keeps the noise down; to go deeper takes more frames, or a deep
reference.

## 4. Discussion

**Against IASC.** Miller et al. (2024) give Pan-STARRS's pipeline a limit of
about V 22, from 3 detections in 4 exposures, and find the objects IASC's
searchers report 0.30 ± 0.07 mag fainter on average than those it reports.
Neither is a measured completeness, so the comparison is loose; but here two
sets, `XY25_p10` and `XY72_p01`, reach 50% at V 22.2, and between V 22.0
and 22.5 the pipeline finds one in three with stacking. The direct case is NHU0002, at V≈22.3: found on its set,
and not in the MPC's Isolated Tracklet File ([Already reported](itf.md)).

**Stacking.** In the eighth run it moves the 50% point by 0.61 mag on all sets
together, from 0.21 on `XY26_p01` and `XY72_p11` to 0.76 on `XY72_p01`, and
finds 29 at V 22.25–22.5 where the frame-by-frame search finds 2. Past
V 22.5 it finds 4 of 423, though the 5σ limits of four sets are fainter
than that. (In the seventh run, 0.41 mag and none of 423; in the sixth, 0.31 mag and none of 423; in the fourth, 0.22 mag and 1 of
423; in the third, 0.12 mag and 18 of 446.)

**The 5σ limit is not the depth.** The 50% point with stacking is 0.61–1.00
mag brighter than the limit [`analyze_set`](@ref) reports, 0.75 on the
median, on the sixth run's sets but `XY15_p01`, whose 50% point is at the
bright end of the range injected (0.70–0.97 and 0.83 in the fourth run,
0.63–0.90 and 0.81 in the third; in the seventh, 0.61–1.00 and 0.71 but
for `XY72_p01`, 0.15; in the eighth, 0.15–0.75 and 0.535): that limit is a single source's in one frame, and a tracklet
needs the object in several.

**Against the earlier test.** The injection test on the
[Pan-STARRS1 sets](pan-starrs1.md#Completeness), with an earlier version,
found 21% at V 22–22.5 frame by frame; here it was 4% (8 of 214), 11%
(26 of 231) with the injection placed right, and 5% (11 of 242) with the
asteroids as wide as the stars. The rest of the difference was not
looked into.

**What it does not cover.** Injected asteroids move in straight lines with a
constant brightness; real ones may not. Only Pan-STARRS1, only
sets of four frames. Past the clearance, the faintest were lost to the
score and its threshold rather than to the seeds ([Where
stacking loses them](#Where-stacking-loses-them)); a score summed over all
frames, tried, raised the threshold more than the synthetic asteroids'
scores. The eighth run's threshold was chosen on these sets, and gained
less on the sets kept aside, which have been seen before: the next
campaign's sets are its clean test. The
range injected starts too faint for these frames now: on four sets fewer
than half are found in its brightest bin.

## 5. Reproducing

```sh
julia --project=. examples/faint_completeness.jl
```

It reads the sets from `data/real/iasc` and keeps each set's result in
`data/real/faint_completeness11` (the earlier runs' in `data/real/faint_completeness` to `faint_completeness10`); `examples/stack_loss_budget.jl` keeps its measurements in `data/real/stack_loss_budget2` (the first run's in `stack_loss_budget`), and `examples/stack_holdout.jl` in `data/real/stack_holdout` and `stack_holdout2`; a second run only prints the tables.

## References

Miller, C., et al. (2024). PASP, 136, 024502.
