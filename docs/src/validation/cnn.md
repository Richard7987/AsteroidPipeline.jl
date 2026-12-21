# Real or false: a network on the pixels

## Summary

A small convolutional network read the pixels around each point of a
tracklet, in the normalized difference and in the frame, and was trained on
the tracklets of 30 sets of four instruments, labelled by synthetic
asteroids and catalogued ones. On 64 other sets it had never seen, as a test
added to the search, it took the unidentified tracklets of three crowded
DECam sets in the galactic bulge from 975 to 4 and lost no catalogued
asteroid (69 of 69); on Pan-STARRS1, ZTF and Las Cumbres it kept 2,389 of
the 2,390 synthetic asteroids found. It lost all 8 synthetic asteroids
found on two of the bulge sets, so on DECam it kept 127 of 135 (94%), short
of the 98% expected. In place of the search's own tests it did worse than
they do: 1,516 synthetic asteroids found against 1,800, with more false
tracklets. Trained without an instrument, it met what was expected on
Pan-STARRS1 and Las Cumbres, not on ZTF (96%) or DECam. One of the three
expectations was met. The network is not part of the package.

## 1. Method

**Stamps.** [`tracklet_stamps`](@ref) cuts, around each point of a
tracklet, two 21 × 21 images: the frame's normalized difference
([`stack_difference`](@ref)) through asinh, and the frame scaled by its
robust scatter. Both are resampled to 3 px per FWHM, so a stamp covers
about 7 FWHM on any instrument.

**Labels.** As in [Real or false](real-bogus.md): 100 synthetic asteroids
per set ([`inject_movers`](@ref)), searched twice, with
[`analyze_set`](@ref)'s defaults (the production search) and with the tests
that decide what is real relaxed. A tracklet is synthetic if
[`injection_recovery`](@ref) matches it to an injected asteroid, catalogued
if it is one [`analyze_set`](@ref) identified, false otherwise.

**Network.** Three 3 × 3 convolutions (16, 32 and 64 channels) with max
pooling, a global mean and one output, in Lux. Every point of every
tracklet not found by stacking is a training example; the loss is
weighted to balance real and false. Each batch is rotated, flipped, and
given a contrast of 0.5 to 2 times and added noise, as another instrument
would. Five networks with different seeds are averaged; a tracklet's score
is the mean of its points'. Tracklets found by stacking are never scored.

**Thresholds,** from the training sets only: as a test added to the
search, the score that keeps 99% of the production search's real
tracklets; in place of the search's tests, the one at which the relaxed
search leaves as many false tracklets as the production search frame by
frame.

## 2. Data

Declared before any stamp was made, in `examples/cnn_dataset.jl`; the
network and thresholds were fixed in `examples/cnn_train.jl` on the
training sets alone, before any test set was scored.

| Group | Training | Test |
|:--|:--|:--|
| Pan-STARRS1 | 11 of the 13 sets of [Real or false](real-bogus.md) (2 left out) | the 12 [kept aside](holdout.md) |
| ZTF | 6 sets of [Other telescopes](telescopes.md) | the 18 sets of [Uncertainties](uncertainties.md), section 4 |
| Las Cumbres | 6 sets of [Other telescopes](telescopes.md) | 29 sets of the archive's reduced frames (2 of 31 failed: no PSF star, no zero point) |
| DECam | 3 sets of [Other telescopes](telescopes.md), and bulge-a/b/c and a sparse field of [Crowded fields](deep-reference.md) | bulge-d/e/f (crowded) and two sparse sets |

63,737 points for training, 13.6% of them real. On the crowded training
sets the production search found 9 synthetic asteroids against about 4,000
false tracklets. The relaxed search was not run where the production
search took over an hour (the bulge fields).

Expected, on the test sets:

1. As a test added to the production search: (a) at least 98% of the
   synthetic asteroids it finds still found, on each instrument; (b) at
   least 97% of the catalogued ones; (c) on the crowded sets, at most half
   of its unidentified tracklets left; (d) elsewhere, no more than it.
2. In place of the search's tests: at least 5% more synthetic asteroids
   than the production search frame by frame, with no more than 0.5 more
   unidentified tracklets per set.
3. Trained without an instrument, 1a and 1c (1d without crowded sets) on
   that instrument: met on at least 3 of the 4.

Two things were declared during the run: the relaxed search was skipped
where the production search ran for over an hour, after one ran 5 hours
without finishing; and the counts of the first 4 Pan-STARRS1 test sets
were seen by mistake in a progress log, before any network scored them.
Development, on the training sets alone, tried a noise-and-contrast
augmentation (kept), masked holes (no help), and the difference alone,
which kept more ZTF synthetic asteroids and left ten times more false
tracklets on the crowded fields (not kept).

## 3. Results

### As a test added to the search

| Instrument | Sets | Synthetic found | still found | Unidentified | left |
|:--|--:|--:|--:|--:|--:|
| Pan-STARRS1 | 12 | 632 | 632 | 21 | 21 |
| ZTF | 18 | 669 | 668 | 44 | 40 |
| Las Cumbres | 29 | 1,089 | 1,089 | 118 | 116 |
| DECam, sparse | 2 | 126 | 126 | 2 | 2 |
| DECam, bulge-d | 1 | 4 | 0 | 538 | 1 |
| DECam, bulge-e | 1 | 4 | 0 | 424 | 1 |
| DECam, bulge-f | 1 | 1 | 1 | 13 | 2 |

The threshold was −1.44. Catalogued asteroids: 69 identified, 69 kept.

| | Expected | Measured | |
|:--|:--|:--|:--|
| 1a | ≥ 98% on each instrument | Pan-STARRS1 100%, ZTF 99.9%, Las Cumbres 100%, DECam 94.1% | not met |
| 1b | ≥ 97% | 69 of 69 | met |
| 1c | ≤ half of 975 | 4 | met |
| 1d | ≤ 185 | 179 | met |

### In place of the search's tests

Over the 60 sets with a relaxed search, at a threshold of 3.21: 1,516
synthetic asteroids found against the production search's 1,800 frame by
frame (−15.8%), and 3.62 unidentified tracklets per set against 2.82. Not
met.

### Without the instrument in training

| Left out | Synthetic | Unidentified | |
|:--|:--|:--|:--|
| Pan-STARRS1 | 632 → 632 | 21 → 21 | met |
| ZTF | 669 → 644 (96.3%) | 44 → 40 | not met |
| Las Cumbres | 1,089 → 1,089 | 118 → 117 | met |
| DECam (and the crowded training sets) | 135 → 127 | crowded 975 → 7 | not met |

2 of 4, 3 expected: not met.

## 4. Discussion

**Crowded fields.** The network learned what a star badly subtracted looks
like, and removed 99.6% of the false tracklets on the bulge sets, but it
saw 9 real ones there in training and lost all 8 in the test: in a field
that dense, a real point near a star's residual looks like the residual.
More synthetic asteroids on crowded fields, where few are found, would be
the way to teach it; that is a new test, not a change to this one. On the same three sets a
[deep reference](deep-reference.md) took the unidentified tracklets from 968
to 203 and the synthetic asteroids found from 8 to 45.

**Elsewhere.** On sparse fields the search's own tests leave few false
tracklets, and the network removed 6 of 185. In place of those tests it
passed fewer real tracklets at the same number of false ones: what it
reads in the pixels does not replace them.

**Other instruments.** Without ZTF in training, 25 of 669 synthetic
asteroids were lost; development had shown the ZTF losses concentrated on
crowded ZTF fields and varying with the seed (189 to 205 of 244 kept with
one network).

**What wasn't measured.** Real tracklets are almost all synthetic. An
uncatalogued real asteroid counts as false. One architecture, one stamp
size, and one augmentation were tested; Pan-STARRS1, ZTF, Las Cumbres and
DECam are the only instruments.

## 5. Reproduce

With an environment that has AsteroidPipeline, Lux, Optimisers, Zygote and
TypedTables:

```bash
julia --project=. examples/cnn_dataset.jl <group>     # each training and test group
julia --project=<env> examples/cnn_train.jl all       # and ps1, ztf, lco, decam
julia --project=<env> examples/cnn_test.jl
```
