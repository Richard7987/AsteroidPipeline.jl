# Pan-STARRS1 image sets

## Summary

On ten real Pan-STARRS1 image sets, the pipeline's positions agree with an
independent reduction to 0.12–0.17″; it recovers 17 of the 30 catalogued
asteroids predicted on the frames (every miss explained; 19 since) and an
uncatalogued one confirmed by hand, finds 82% of injected asteroids down to
V≈21.5, and leaves 31 tracklets to check across the nine good sets. In a
blind test on four sets, it missed no real object, and each of its false
candidates led to a filter that now removes that kind.

## 1. Introduction

A search pipeline has to do three things well: measure positions precisely
enough for the MPC, find the moving objects that are there, and not bury a
person in false ones. This report measures all three on images of one
telescope, Pan-STARRS1, whose short image sets (four exposures of one field
over about an hour) are distributed to the public for asteroid searches by
the International Astronomical Search Collaboration (IASC).

## 2. Data

| Sets | Taken | Use |
|:--|:--|:--|
| 5 (`XY14_p10`, `XY15_p01`, `XY25_p10`, `XY26_p01`, `XY42_p11`) | 2019 | catalogued asteroids |
| 1 (`XY54_p10`) | 2025-09-16 | an independent reduction (Astrometrica) with an uncatalogued object; completeness |
| 4 (`XY72_p01`, `XY72_p11`, `XY73_p00`, `XY73_p01`) | 2026-10-04 | blind test |

Each set is four 45 s exposures of one 10′ × 10′ chip (about 2,430 × 2,430
pixels of 0.256″), about 16 minutes apart. The images have gaps between detector cells
filled with a constant, `BLANK` pixels, and header astrometry several
arcseconds off.

## 3. Methods

**Pipeline**: [`analyze_set`](@ref) with [`pipeline_config`](@ref) at the
images' pixel scale — astrometry refitted to Gaia DR3, median-differenced
images searched at 6σ, the [artifact filters](../concepts/artifacts.md), and
tracklets of three or more frames ([How it works](../concepts/pipeline.md)).

**Catalogued asteroids**: predicted by SkyBoT from the observatory (code
F51) at each frame's mid-exposure time. One counts as recovered if a single
tracklet lies within 3″ of its prediction in at least three frames.

**Astrometry**: the pipeline's report for one object compared, line by line,
with a report made independently in Astrometrica (also calibrated against
Gaia).

**Completeness**: 180 synthetic asteroids (V 18–23, 5–100″/h) and 80 fast
ones (100–1000″/h) injected into `XY54_p10`'s real frames
([Measure completeness](../guides/completeness.md)).

**Blind test**: the four 2026 sets were analyzed before being checked by
eye; every candidate was then examined in the images and against the MPC's
orbits.

## 4. Results

### Astrometry

| Frame | Pipeline (RA, Dec) | Astrometrica (RA, Dec) | Separation |
|:--|:--|:--|--:|
| 1 | 00 12 25.816 −10 43 50.18 | 00 12 25.824 −10 43 50.33 | 0.19″ |
| 2 | 00 12 25.279 −10 43 54.80 | 00 12 25.286 −10 43 54.70 | 0.14″ |
| 3 | 00 12 24.750 −10 43 59.11 | 00 12 24.753 −10 43 58.99 | 0.13″ |
| 4 | 00 12 24.206 −10 44 03.48 | 00 12 24.215 −10 44 03.43 | 0.14″ |

These are from each frame fitted on its own; with the frames fitted together
([`refine_wcs_set`](@ref), below) they agree to 0.12–0.17″.

![Pipeline minus Astrometrica, four frames](../assets/astrometry-vs-astrometrica.png)

The header astrometry alone was 6.8″ off; refitted to Gaia stars it has
0.07–0.08″ residuals. Getting the time right mattered as much: the headers'
`MJD-OBS` is in TAI (37 s after the UTC `DATE-OBS`), and MPC reports need
the middle of the exposure, not its start (22.5 s later). Magnitudes
differed by 0.1–0.9 mag, at signal-to-noise 4–8 per frame.

### Catalogued asteroids

| Configuration | Sets | Tracklets to check | Objects recovered |
|:--|--:|--:|:--|
| raw frames, 8σ, header astrometry | 6 | 5,548 | 3 of 6 |
| difference images, refitted astrometry | 6 | 157 | 6 of 6 |
| + artifact filters | 10 | 125 | 14 catalogued + 1 uncatalogued |
| + line test scaled to the astrometry ([`pipeline_config`](@ref)) | 9 good + 1 damaged | 107 + 84 | 17 catalogued + 1 uncatalogued |
| the same, with the changes since | 9 good + 1 damaged | 98 + 36 | 19 catalogued + 1 uncatalogued |
| + dipole test ([Real or false](real-bogus.md)) | 9 good + 1 damaged | 31 + 22 | 19 catalogued + 1 uncatalogued |

The last two rows are a later run of `examples/iasc_demo.jl`, without and
with the dipole test: the two more catalogued asteroids are 4311 T-1 and
2019 UA185, both below; the test removed 67 tracklets on the three crowded
fields (`XY25_p10`, `XY26_p01`, `XY42_p11`) and none elsewhere.

The six objects of the first two rows are the detectable ones in those sets:
2009 SG135, 2015 XJ232, 2019 PK5, 2019 NB9 (a Jupiter Trojan), 2018 LT and
the uncatalogued one. The artifact filters cost no catalogued asteroid
(14 recovered with or without them) and removed 8 false tracklets.

**A bright asteroid missed — and why.** (13014) Hasslacher, V 17.4, crossed
`XY72_p01` and was never reported, though it is one of the brightest objects
in the set. It was detected in three frames (the fourth puts it in a cell
gap) and linked — then dropped by the straight-line test: its three points
lay 1.5 px from a line, and partial tracklets had to be within 1 px. The
asteroid wasn't off: the frames' astrometry was. That field has few Gaia
stars (9–14 matched per frame) and its solutions have 0.08–0.23″ residuals,
so no line could be checked to 1 px (0.26″). The test now allows three times
the frames' astrometric residual, at most 2 px. Hasslacher and 2017 DY33
(V 21.7) are found; across the nine good sets four more tracklets appear,
two of them these asteroids. On the damaged set, which [`analyze_set`](@ref)
doesn't search, the count rises from 22 to 84.

Of the 13 catalogued objects still missed, 5 are in the damaged set, 7 are
fainter than V≈21 (the depth of these images), and one, 4311 T-1, crosses a
cell gap in one frame and a star in the next (found since, with the frames'
astrometry fitted together — below). Two more that a first count
placed in the field are 30–90 px off the chip once the astrometry is
corrected.

### The frames' astrometry fitted together

Eight sets taken on 2026-10-12 and 10-14 (`XY75_p01`, `XY75_p10`, `XY02_p00`,
`XY04_p01`, `XY04_p10`, `XY04_p11`, `XY05_p00`, `XY05_p01`) gave 60
candidates on first analysis, none of them real. Two causes, each confirmed
directly:

- **Headers far off.** On `XY04_p11` and `XY05_p00` the header astrometry
  was 128 px (32″) off, beyond the 60 px [`refine_wcs`](@ref) searched: every
  frame kept its header solution, and a known asteroid, (273964) 2007 KS7,
  was reported as new, 32″ from where it was.
- **Frames out of step.** Elsewhere each frame was refitted, but on the
  6–13 Gaia stars its single offset matched, of ~250 in the field; the
  frames' solutions then disagreed by up to 9 px (2.3″), where their headers
  agreed with each other to 0.1–0.35 px (measured on the 120–800 stars
  detected in both). Every star seemed to move ~3″/h, and dozens passed as
  candidates.

[`refine_wcs_set`](@ref) fits the frames together: a frame that fails is
retried with a 300 px search; stars are matched again from each fit until no
more match (70–250 per frame); frames left with few stars start again from
the best one's solution; and the matched stars of every frame are pooled
through the headers' relative alignment into one fit per frame — kept only
if no frame's stars need an offset of their own. On those eight sets the
residuals are 0.10–0.13″ (from 38–250 stars), the 60 candidates are gone,
and 2007 KS7 is identified. On `XY54_p10` the unknown object's positions
agree with Astrometrica's to 0.12–0.17″.

Aligned correctly, one more cause showed: a faint object's four detections
can span more than the 2.5× flux ratio allowed — 2019 UA185 (V ≈ 21,
`XY72_p01`) had fluxes 121, 114, 47 and 95, one frame at signal-to-noise ~5.
Such a tracklet is now kept without its one discordant point, if the rest
passes every test, the straight-line one included.

On the 21 sets (all above but `XY73_p00`, damaged; 20 searched), analyzed
with [`analyze_set`](@ref), a catalogued object counting as found when a
tracklet is identified as it:

| | Tracklets | Not identified | Catalogued found |
|:--|--:|--:|--:|
| before (0.2.2) | 176 | 150 | 24 |
| fitted together, flux test per point | 119 | 91 | 28 |
| the same, with the changes since, no stacking | 107 | 79 | 28 |
| + dipole test | 40 | 12 | 28 |

The last two rows are a later run, the frame-by-frame search alone: the 67
tracklets the dipole test removed are all on the three crowded fields, and
none is an identified asteroid.

Found now and not before: 4311 T-1, 2013 AK16, 2008 SV214, 2007 KS7 and
2026 SE8. Lost: 2020 HW140 (V 21.9), detected in three frames at 4–6σ
before and in two now — its fourth position borders a masked cell gap. The
injection test below, repeated, recovers more: 113 of 180 main-belt objects
(from 108) and 27 of 80 fast ones (from 22). With the dipole test it recovers
the same 113 and 27, bin by bin.

### Completeness

![Fraction of injected asteroids recovered](../assets/completeness.png)

| Magnitude | 18–21.5 | 21.5–22 | 22–22.5 | 22.5–23 |
|:--|--:|--:|--:|--:|
| recovered | 82% (96/117) | 72% | 21% | 0% |

| Rate (″/h) | 5–10 | 10–100 | 100–400 | 400–1000 |
|:--|--:|--:|--:|--:|
| recovered | 50% | 66% | 57% | 20% |

The two fastest bins were measured with the speed limit raised by hand to
1100″/h in `examples/injection_test.jl`; with the defaults of the time,
about 210″/h, almost nothing faster was found. The limit now follows the
field and the sequence ([Fast objects and trails](fast.md)).

### A blind test

| Set | Checked by hand | The pipeline's candidates were |
|:--|:--|:--|
| `XY72_p01` | nothing new | 2019 UA185 (a known object SkyBoT misplaced); a hot pixel |
| `XY72_p11` | nothing new | a ghost of a bright star |
| `XY73_p00` | images badly damaged | 26 tracklets of detector defects |
| `XY73_p01` | nothing new | a diffraction spike |

No real object was missed. Each false candidate was traced to its cause and
measured against the real objects; four changes followed:

| False candidate | What separated it | Change |
|:--|:--|:--|
| 2019 UA185 | SkyBoT's orbit was outdated; the MPC's file of that day put it within 4″ | identification against the MPC's orbit file ([`read_mpcorb`](@ref)) |
| hot pixel | 0 px of movement on the detector, against ≥32 px for real objects | `detector_artifact_radius` |
| ghost, spike | 1.72σ and 2.44σ of background excess, against −0.07 to 0.12σ | `max_background_excess` |
| damaged set | 137–1126 sources per reference star, against 0.6–5.4 | [`set_quality`](@ref) |

![Set quality on the ten sets](../assets/set-quality.png)

Re-run with the changes, the four sets gave no false candidate.

## 5. Discussion

The positions are as good as an established manual reduction's, which is
what the MPC needs. Completeness falls off between V 21.5 and 22.5, the
depth of a single 45 s exposure; going deeper needs a reference built from
other nights ([Deep references](../guides/difference-imaging.md)). Slow
(≤10″/h) and fast (≥100″/h) objects are found less often, for the reasons in
[Limitations](../concepts/limitations.md).

The blind test is the most informative result: on images no one had looked
at, every false candidate had a physical cause that a measurable property
separated from real objects. The filters built from them are specific to
those causes, not tuned to these sets: they removed no catalogued asteroid
in any of the ten sets, and 2 of 180 injected ones. They are, however, measured on one telescope; on another,
check them with [an injection test](../guides/completeness.md) and a few
known objects.

Ten sets are few. The numbers here describe these images; the methods —
catalogued objects followed frame by frame, injection, a blind test — are
what to repeat on others.
