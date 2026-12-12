# Other tools on the same data

## Summary

Two steps of the search were run against open tools built for them, on the
same data and scored the same way: linking tracklets across nights against
HelioLinC, and the stacked search for faint objects against KBMOD.
Astrometrica and Tycho Tracker, the programs IASC's searchers use, find
moving objects through their own interfaces and were not tried.

**Linking.** On the 323 real tracklets of [Linking across nights](linking.md),
HelioLinC linked 46 of the 54 objects on 2 nights or more whole, with no
wrong linkage, in 3 s; [`link_nights`](@ref) linked all 54, with none wrong,
in 124 s. With 969 false tracklets added, HelioLinC made 7 wrong linkages of
3 nights or more, where `link_nights` made none; on 2 nights it made 5 wrong
ones where `link_nights` made 167. HelioLinC was 30 to 135 times faster.

**Stacking.** On the four Pan-STARRS1 fields of
[Fainter objects by stacking](stacking.md), with 320 synthetic asteroids at
V 21–24 and the same difference images, KBMOD found 74 where
[`stack_search`](@ref) found 47, and it found more in every half magnitude
to V 23.5. It also returned 10,723 other results where `stack_search`
returned 8, and it took 52 hours on the CPU where `stack_search` took 102 s.

## 1. Linking: HelioLinC

**Design**, declared before running (`examples/linking_heliolinc.jl`): the C++
heliolinc2 of LSST's data management (commit `1ba7752`, 2024), built with its
Makefile, its programs run as its README runs them: `make_tracklets`, then
`heliolinc`, then `link_refine`. It is given every point of every tracklet as
a detection. Its defaults are kept but for three, set from what a survey knows
of its own cadence: the longest interval between two points of a tracklet,
the longest real tracklet's span rounded up to the hour (8 h; its default of
1.5 h is shorter than most of these tracklets); 2 nights at least, as
`link_nights` is asked here; and the window's middle as its reference time.
Its distance hypotheses are the main-belt grid of its tests, as in its
README. A linkage is right if all its points are of one real object; an
object is linked whole if one right linkage holds a point of each of its
tracklets. `link_nights` was run again on the same data with the package as
it is now.

| | `link_nights` | HelioLinC |
|:--|--:|--:|
| **Real tracklets only** (323 of 73 objects) | | |
| linkages of 3 nights or more: right, wrong | 47, 0 | 47, 0 |
| linkages of 2 nights: right, wrong | 7, 0 | 3, 0 |
| objects on 2 nights or more (54) linked whole | 54 | 46 |
| linked in part | 0 | 4 |
| not linked | 0 | 4 |
| time | 124 s | 3 s |
| **With 969 false tracklets** | | |
| linkages of 3 nights or more: right, wrong | 47, 0 | 46, 7 |
| linkages of 2 nights: right, wrong | 7, 167 | 2, 5 |
| objects linked whole | 54 | 42 |
| linked in part | 0 | 5 |
| not linked | 0 | 7 |
| time | 540 s | 4 s |

HelioLinC's 4 objects not linked on the real tracklets are all on 2 nights;
its 4 linked in part are on 6 to 10 nights, each linkage missing some of the
object's tracklets. Why was not traced.

**What it means.** On these data `link_nights` is the more complete and the
cleaner of the two on 3 nights or more, and far slower: it fits an orbit to
every pair that passes its motion test, where HelioLinC clusters state
vectors. At the scale of a campaign's nights (hundreds of tracklets) both
are fast enough; at a survey's, HelioLinC is built for it (its README
reports it run on a month of a major survey's detections), and
`link_nights`, at 540 s for 1,292 tracklets, is not. Neither was tuned to these data; HelioLinC's main-belt grid
is its tests', and other grids may link the 2-night objects it missed.

## 2. Stacking: KBMOD

**Design**, declared before running (`examples/stacking_kbmod.jl`,
`examples/kbmod_search.py`): KBMOD of the DiRAC institute (commit `60b8c82`,
2026), built without CUDA and searched on the CPU with its `SearchRunner`.
The four fields of [Fainter objects by stacking](stacking.md) get 80
synthetic asteroids each (V 21–24, 5–100″/h). [`analyze_set`](@ref) is run
on each, and the frames, astrometric fits and epochs it hands its stacked
search are kept; [`stack_search`](@ref) is run on them as `analyze_set` runs
it. KBMOD gets `stack_difference`'s differences of the same frames, moved
onto the first frame's pixels, with a Gaussian PSF of each frame's FWHM. Its
defaults are kept but for two: a result must be on every frame, as
`stack_search` requires, and the CPU. Its trajectories cover what
`stack_search` searches: twice the FWHM over the sequence to 100″/h, every
direction, neighbouring trajectories at most half a FWHM apart at the end
(78,000 to 184,000 per field). Both searches are scored by
[`injection_recovery`](@ref), as every other validation is.

One change was declared after the first run and before any result: on the
first field, KBMOD searched for 13 hours and then sat for 6 at the 5 GB
memory cap, holding its 8 results a pixel for 5.9 million pixels. Each field
was then searched in 32 strips of starting rows over the whole images, and
the strips' results were put together; a trajectory found from two strips
may be counted twice.

| Field | `stack_search` found, other, time | KBMOD found, other, time |
|:--|--:|--:|
| XY54_p10 | 13, 1, 23 s | 22, 2,124, 14.2 h |
| XY72_p01 | 14, 6, 25 s | 14, 1,356, 11.2 h |
| XY45_p01 | 6, 0, 14 s | 13, 1,174, 6.9 h |
| XY26_p01 | 14, 1, 40 s | 25, 6,069, 19.5 h |
| **all** (320 synthetic) | **47, 8, 102 s** | **74, 10,723, 51.7 h** |

Two runs of KBMOD shared the computer's 8 threads, 4 each.

At version 1.8.0 the `stack_search` side was run again (`prepare` into a
new folder, the same sets and seeds): 101 found, 14 other, 55 s (31, 27,
14 and 29 by field). KBMOD was not run again, and its 74 are not a
comparison with these: since its run the FWHM is measured with moments
matched to each star, which makes the synthetic asteroids wider and the
differences it would be given different, and the stacked search's
threshold is measured on the scrambled tracks its tests keep.

Looked at after the results, by magnitude (80 synthetic asteroids per
field):

| V | synthetic | `stack_search` | KBMOD |
|:--|--:|--:|--:|
| 21.0–21.5 | 41 | 15 | 21 |
| 21.5–22.0 | 52 | 19 | 28 |
| 22.0–22.5 | 54 | 12 | 17 |
| 22.5–23.0 | 56 | 1 | 7 |
| 23.0–23.5 | 55 | 0 | 1 |
| 23.5–24.0 | 62 | 0 | 0 |

and among KBMOD's 10,797 results, 519 lie on a synthetic asteroid in 3
frames or more (the 74 found and their duplicates; the other 445 are counted
above among the other results). The likelihoods of these 519 have a
median of 19.2, the others' 12.4. No threshold separates them: at a
likelihood of 20, 246 on synthetic asteroids are kept against 1,403
others; at 50, 18 against 285.

**What it means.** KBMOD's exhaustive search of every pixel with every
trajectory finds more than `stack_search`, which seeds its motions from
peaks of 3σ in the first and last frames: half again as many, and more
in every half magnitude to V 23.5. Its results are not vetted: it has none
of the tests `stack_search` puts its candidates through (a threshold
measured with the frames out of time order, bright stars and their spikes,
the dipole test), and its 10,723 other results, 2,700 a field, are
what a searcher would have to look at. On 4 frames of a sky survey its CPU
search took 1,800 times as long; it is built for a GPU, which was not
tried. What KBMOD finds that `stack_search` misses is where
`stack_search` can go deeper: seeding its motions from more than two
frames, or a KBMOD-like grid kept to the motions that seeding leaves out.

## Reproducing

```sh
# HelioLinC: build heliolinc2 (github.com/lsst-dm/heliolinc2) with its Makefile
HELIOLINC=<its checkout> julia --project=. examples/linking_heliolinc.jl
julia --project=. examples/linking_test.jl
# KBMOD: install kbmod (github.com/dirac-institute/kbmod) in a Python environment
julia --project=. examples/stacking_kbmod.jl prepare <dir>
python examples/kbmod_search.py <dir>
julia --project=. examples/stacking_kbmod.jl score <dir>
```
