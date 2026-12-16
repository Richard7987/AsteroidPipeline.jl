# Crowded fields: a deep reference

A set's own median, the default template, leaves most of the stars of a
crowded field: on DECam's z set in the galactic bulge, 679 tracklets were
left unidentified and 1 of 100 synthetic asteroids found
([Other telescopes](telescopes.md)). [`analyze_set`](@ref)'s
`reference_frames` takes frames of the same field and band from other
nights; [`deep_reference`](@ref) refits each to Gaia, resamples it onto the
set's grid and takes the median, and each frame is differenced against it
by ZOGY ([Deep references and ZOGY](../guides/difference-imaging.md)).

Two tests, each declared in its script before it was run, on sets from
NOIRLab's Astro Data Archive that had not been used to develop the change.

## Design

Each test: three bulge sets (5 z frames of 30 s or more, one DECam CCD
each) and sparse sets of a high-latitude r field. References: the same
field, band and CCD, the first 2 exposures of 30 s or more on each of the 6
other nights nearest in time (12 frames). Each set searched with
[`analyze_set`](@ref)'s defaults (MPC code W84, the MPC's orbits), without
and with the reference, and again with 100 synthetic asteroids injected
(V uniform from L − 2 to L + 0.5, L the set's limit without the reference,
5–100″/h).

Expected:

1. over the three bulge sets, unidentified tracklets with the reference at
   most half of those without;
2. over the three bulge sets, synthetic asteroids found with the reference
   at least twice those without, and no fewer in any bulge set;
3. on the sparse set(s), synthetic asteroids found with the reference at
   least those without less 2, and unidentified tracklets at most those
   without plus 1.

## First test: both searches against the reference

`examples/deep_reference_test.jl`. Both the frame-by-frame and the stacked
search worked on the ZOGY differences against the reference.

| Set | L | Unidentified | Synthetic found | Minutes |
|:--|--:|--:|--:|--:|
| bulge-a | 20.53 | 946 → 93 | 6 → 9 | 127 → 35 |
| bulge-b | 20.02 | 2,311 → 169 | 1 → 14 | 65 → 52 |
| bulge-c | 19.86 | 5 → 4 | 1 → 11 | 5 → 24 |
| sparse | 23.57 | 1 → 0 | 72 → 51 | 2 → 16 |

1 and 2 were met (3,262 → 266 unidentified, 8 → 34 found); 3 was not. On
the sparse set the stacked search found 1 synthetic asteroid on the ZOGY
significance images, against 27 without the reference: those images are
already matched-filtered, and the stacked search filters again. By
magnitude, the losses were all fainter than V 22.6:

| V | Injected | Found without | Found with |
|:--|--:|--:|--:|
| 21.57–22.57 | 50 | 45 | 44 |
| 22.57–23.07 | 16 | 15 | 7 |
| 23.07–23.57 | 14 | 11 | 0 |
| 23.57–24.07 | 20 | 1 | 0 |

Gaia's services failed for a day during this test; each set was retried
until its search started, and bulge-c's Gaia stars were fetched into the
cache by splitting the queries ESA timed out (it may lack up to 0.7% of the
stars fainter than G 16.5).

## The change, and a second test

After the first test, the stacked search keeps the set's own template; only
the frame-by-frame search differences against the reference. The expected
results were kept, with 3 now required on each of two sparse sets, and the
test was run on new sets (`examples/deep_reference_test2.jl`: two more CCDs
of the same bulge sequence, a third CCD on 2023-03-09, and two more CCDs of
the sparse sequence).

| Set | L | Unidentified | Synthetic found | Minutes |
|:--|--:|--:|--:|--:|
| bulge-d | 20.08 | 543 → 75 | 2 → 17 | 84 → 31 |
| bulge-e | 20.17 | 417 → 82 | 5 → 16 | 79 → 34 |
| bulge-f | 20.20 | 8 → 46 | 1 → 12 | 15 → 31 |
| sparse-b | 23.62 | 1 → 1 | 72 → 72 | 2 → 15 |
| sparse-c | 23.56 | 1 → 1 | 70 → 72 | 2 → 14 |

All three were met: 968 → 203 unidentified and 8 → 45 found over the bulge
sets, and nothing lost on the sparse ones. Not expected: on bulge-f, the
bulge set with the fewest unidentified tracklets without the reference,
they rose from 8 to 46. bulge-e's first attempt stopped when the Gaia
archive, VizieR and Data Lab all failed; the second ran through.

## What this shows, and what it does not

- In the bulge, the reference left about a fifth of the unidentified
  tracklets (203 of 968, and 266 of 3,262 in the first test) and found
  5.6 times as many synthetic asteroids (45 against 8), but still only 15
  of 100 per set, against 70–72 on the sparse field.
- Where the set's own template already did well, the reference can add
  false tracklets (bulge-f, 8 → 46).
- On the sparse sets as many synthetic asteroids were found with the
  reference as without, but the search took about 15 minutes instead of 2.
- Six sets in one bulge field and three sparse sets of one field, all DECam;
  no other instrument was tried.
