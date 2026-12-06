# Fast objects and trails

## Summary

On 11 Pan-STARRS1 sets of IASC campaigns with 100 synthetic asteroids added
to each at 100–1000″/h, [`analyze_set`](@ref) found 91 of 1,100: 85 at
100–200″/h, 6 at 200–300″/h, none faster. Followed stage by stage, the
others were detected and kept in enough frames and lost at linking, to a
speed limit of about 210″/h. That limit now follows the field and the
sequence: an object is searched for at any speed at which it stays on the
frames long enough to be linked, about 1000″/h on these sets. Found: 285.

Faster tracklets can be put together by chance too: on the campaign sets'
depth test 6 more tracklets neither injected nor catalogued appeared, all
faster than 210″/h, all of 3 points. A test of their shape followed. An
object that moves 2 FWHM or more in an exposure trails, and its trail must
fit the differences at least as well as a point source does. With it the 6
were gone and 284 of the fast synthetic asteroids were still found. On [12
sets kept aside](holdout.md), all four criteria declared before the run
were met: 270 fast and 347 faint synthetic asteroids found with the test and
without it, and the tracklets faster than 210″/h neither injected nor
catalogued went from 7 to 2.

Grouping a trail's pieces at scales set from each set's FWHM and exposure,
instead of 15 and 60 px, was tried on four telescopes and not kept: on one
crowded DECam set the tracklets neither injected nor catalogued went from
1,489 to 3,907.

## 1. Method

**Injection.** [`inject_movers`](@ref) adds 100 synthetic asteroids to each
set, V 18.0 to 21.0 (bright, so that what is lost is lost to the motion and
not to depth) and 100 to 1000″/h, drawn uniformly, each a trail as long as
its motion during the exposure. Each set's seed is fixed.

**Where they are lost.** For each synthetic asteroid and frame, on the
frame's own grid, the script counts a detection of the difference image's
search within its trail. It then counts one within the linking radius of
its mid-exposure position after a trail's pieces are grouped, and one
there after the tests for detector-fixed peaks, bright light and dipoles.
Last, it checks whether [`run_pipeline`](@ref)'s tracklets and
[`analyze_set`](@ref)'s candidates contain it
([`injection_recovery`](@ref)). Each stage counts only where at least the
set's `min_frames` frames pass it.

**The speed limit.** [`pipeline_config`](@ref) used a fixed limit of 5050
pixels a day, about 210″/h at Pan-STARRS1's scale. Given the frames' size and
epochs, it now takes the speed at which an object crosses the field's
shorter side within the shortest stretch of the sequence that holds
`min_frames` frames. Faster, the object is not in enough frames to be
linked. On a 4-frame IASC set, 620″ across and 3 frames within about 0.6 h,
that is about 1000″/h.

**The trail test.** For each tracklet, its speed on the first frame's grid
and each frame's exposure time give the trail's length and, through each
frame's WCS, its direction. If the length is 2 FWHM or more, two models are
fitted to each frame's normalized difference: a point source at the
detection, and a trail of that length and direction, a Gaussian of the
measured FWHM drawn along a segment. The trail's centre is searched along
its own line, since a trail's detection may sit anywhere on it. The two
matched-filter significances are summed over the tracklet's frames. A
tracklet is kept if the trail's is at least the point source's. Nothing in
the test is set for one telescope: it uses the frames' FWHM, exposure times
and the tracklet's own motion.

## 2. Data

The 11 sets of [How faint, on campaign sets](faint.md) for the diagnosis
and for choosing the test: XY15\_p01, XY25\_p10, XY26\_p01, XY42\_p11,
XY45\_p01, XY45\_p10, XY45\_p11, XY54\_p10, XY72\_p01, XY72\_p11 and XY73\_p01.
XY14\_p10 and XY73\_p00, always left out there, were dropped after the
first run started, before any result: the first spent 30 minutes in the
injection's PSF measurement. The [12 sets kept aside](holdout.md) for the
test's validation.

## 3. Results

### Where they were lost

| ″/h | injected | detected | grouped | kept | linked | found |
|:--|--:|--:|--:|--:|--:|--:|
| 100–200 | 112 | 91 | 90 | 90 | 85 | 85 |
| 200–300 | 124 | 78 | 78 | 78 | 6 | 6 |
| 300–400 | 142 | 75 | 73 | 73 | 0 | 0 |
| 400–1000 | 722 | 130 | 112 | 110 | 0 | 0 |

Every synthetic asteroid kept in enough frames but not found was lost at
linking, and none past 300″/h was linked. On XY15\_p01 alone, raising the
limit to 1200″/h found 24 instead of 8, with 1 tracklet not injected (25 in
all). Also leaving out the test of constant brightness found 28 but gave 40
tracklets, so that test stays.

### With the speed limit from the field

| ″/h | injected | kept | found before | found after |
|:--|--:|--:|--:|--:|
| 100–200 | 112 | 90 | 85 | 85 |
| 200–300 | 124 | 78 | 6 | 64 |
| 300–400 | 142 | 73 | 0 | 57 |
| 400–500 | 109 | 33 | 0 | 29 |
| 500–600 | 115 | 27 | 0 | 21 |
| 600–700 | 135 | 26 | 0 | 17 |
| 700–800 | 109 | 12 | 0 | 7 |
| 800–1000 | 254 | 12 | 0 | 5 |

Found: 285 of 1,100, declared at least 2.5 times the 91 (met); at
100–400″/h, 206 of 378 (54%), declared at least 45% (met). Past 400″/h
most are not detected in enough frames: they leave the field, or trail so
far that their light is spread below the threshold.

The [depth test](faint.md), run again with the new limit (5 to 100″/h,
V 21 to 23.5), found the same synthetic asteroids: half found at V 21.34
frame by frame and 21.95 with stacking, as declared. Its stacked tracklets
neither injected nor catalogued were 4, within the 8 declared. Over all
tracklets, counted for the first time, there were 15, against at most 11
declared: not met. Run again keeping each one's speed, 6 of the 15 went
faster than 210″/h (338–761″/h), all frame by frame, all of 3 points, V
21.4–22.1. The other 9 went 31–129″/h.

### The trail test, on the sets it was chosen on

| | without | with | declared |
|:--|--:|--:|:--|
| fast synthetic asteroids found | 285 | 284 | at least 257 (met) |
| depth test: V50 frame by frame, with stacking | 21.34, 21.95 | 21.34, 21.95 | 21.34 ± 0.02, at least 21.93 (met) |
| fast tracklets neither injected nor catalogued | 6 | 0 | at most 2 (met) |
| all tracklets neither injected nor catalogued | 15 | 9 | at most 11 (met) |

Every set found the same synthetic asteroids in the depth test with and
without it. On XY72\_p01 one tracklet of 50″/h found frame by frame before
is now found by the stacked search, 11″ away.

### The trail test, on the sets kept aside

Each of the 12 sets got both injections, the fast one above and the depth
test's, each searched with the test off and on. Declared before the run:

| | without | with | declared | |
|:--|--:|--:|:--|:--|
| fast synthetic asteroids found | 270 | 270 | at least 0.95 times | met |
| faint synthetic asteroids found | 347 | 347 | no fewer, less 2 | met |
| tracklets faster than 210″/h neither injected nor catalogued | 7 | 2 | at most a third, rounded up (3) | met |
| all tracklets neither injected nor catalogued | 28 | 23 | no more | met |

No set found a synthetic asteroid fewer with the test. The run was stopped
twice by restarts of the computer and resumed from each set's saved result.

### A filter matched to trails

On the 11 sets' difference images with the fast synthetic asteroids, a
filter matched to segments of a Gaussian of the frame's FWHM, 2 to 8 FWHM
long at every angle, against the difference search, at its threshold set
to leave as many peaks on empty sky (5,674 over the 44 frames). Counted:
synthetic asteroids detected on 3 frames or more.

| trail / FWHM | injected | difference search | filter | both |
|:--|--:|--:|--:|--:|
| under 4 | 396 | 239 | 252 | 260 |
| 4 or more | 704 | 135 | 152 | 165 |

Declared before the run: at 4 FWHM or longer, at least 1.5 times as many
for the filter to be built in. It found 1.13 times as many: not met, and
the search is unchanged. Both together left 10,239 peaks on empty sky.
Looked at after the result: of the 704, 169 lie inside the frame and off
its masks on 3 frames or more, of which the search detects 120, the
filter 135 and both 146.

### The grouping of a trail's pieces, scaled to each set

The detection step groups pieces within 15 px of one another and makes a
group no wider than 60 px one detection, both set for Pan-STARRS1. Tried:
the radius 3 FWHM and the widest group a trail at the fastest speed
searched over the exposure, plus 2 FWHM; that is 16 to 225 px on the other
telescopes' sets, and about 1,830 px on two Las Cumbres sets of 200 s
exposures. On the 11 sets above and the 15 of [other
telescopes](telescopes.md), each with 100 fast and 100 faint synthetic
asteroids (there V L − 3 to L − 1 and L − 2 to L + 0.5, L the set's limit),
declared before
the run: at least 0.98 times as many found of each, and at most 2 more
tracklets neither injected nor catalogued, on every instrument.

| | fast, fixed → scaled | faint | neither injected nor catalogued | |
|:--|--:|--:|--:|:--|
| Pan-STARRS1, 11 sets | 283 → 280 | 400 → 401 | 27 → 27 | met |
| Las Cumbres, 6 | 140 → 141 | 264 → 265 | 87 → 89 | met |
| ZTF, 6 | 509 → 517 | 229 → 236 | 41 → 33 | met |
| DECam, 3 | 19 → 22 | 146 → 150 | 1,502 → 3,920 | not met |

All of DECam's rise is one set in the galactic bulge, 1,489 to 3,907,
already too crowded for a median template. Where the widest group grows
past 60 px, 145 fast synthetic asteroids were found fixed and 148 scaled,
the 3 more on that set: wider groups did not find the long trails. The
grouping stays at 15 and 60 px. Two slow steps came to light on the long
exposures and are fixed: the trail test's fit, whose cost grew as the
fourth power of the trail's length, and the linking's search for the
nearest detection, slow where ZTF's speed limit lets almost every pair of
detections seed.

## 4. Discussion

The fast objects were not lost to detection, as had been assumed, but to a
fixed limit on the speed searched. The completeness quoted before for fast
objects (57% at 100–400″/h and 20% at 400–1000″/h on [Pan-STARRS1
sets](pan-starrs1.md#Completeness)) was measured with that limit raised by
hand in the test script; with the defaults, almost nothing faster than
210″/h was found.

By trail length, the objects found are 11 of 11 kept at under 1 FWHM, 79 of
87 at 1–2, 112 of 138 at 2–4, 74 of 100 at 4–8 and 8 of 15 at 8–16. Most of
the longer trails are never detected in enough frames, 116 of 509 at 4–8
FWHM and 19 of 195 at 8–16, but not for want of a better search: of the
704 at 4 FWHM or longer, 169 lie inside the frame on 3 frames or more, and
the difference search detects 120 of those. The others cross Pan-STARRS1's
field faster than the sequence lasts. A filter matched to trails detects
135 of the 169, and grouping the pieces at scales set from the FWHM and
the exposure found no more.

**What it does not cover.** Synthetic trails are straight segments of
constant brightness; real fast objects, near-Earth ones above all, may
curve over a sequence or vary. Only Pan-STARRS1, only 4-frame sets of 45 s
exposures. The test was chosen on the 11 sets after the 6 tracklets it
removes were seen; the sets kept aside, seen before for other tests, are
its only independent check.

## 5. Reproducing

```sh
julia --project=. examples/trail_loss_budget.jl
julia --project=. examples/faint_completeness.jl
julia --project=. examples/trail_holdout.jl
julia --project=. examples/cluster_scale_test.jl ps1   # also ztf, lco, decam; at commit 7f08df2
julia --project=. examples/trail_filter_test.jl
```

`trail_loss_budget.jl` reads the sets from `data/real/iasc` and keeps each
set's counts in `data/real/trail_loss_budget4` (earlier runs in
`trail_loss_budget` to `trail_loss_budget3`); `faint_completeness.jl` in
`data/real/faint_completeness11` (runs 9 and 10 in `faint_completeness9` and
`faint_completeness10`); `trail_holdout.jl` reads `data/real/holdout` and
keeps its counts in `data/real/trail_holdout`; `cluster_scale_test.jl`,
which runs only at the commit that held the scaled grouping, in
`data/real/cluster_scale`; `trail_filter_test.jl` reads
`data/real/trail_cap` and keeps its counts in `data/real/trail_filter`.
