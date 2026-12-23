# Magnitudes of trailed asteroids

## Summary

Synthetic asteroids were measured fainter the faster they moved: on the
training sets of [Learned corrections](corrections.md), by the fastest
quarter of rates, +0.04 mag on Pan-STARRS1, +0.07 on Las Cumbres
Observatory and +0.11 on DECam, against about 0 for the slowest. The
photometric aperture is 5 px, near one FWHM on these cameras, and a trail
carries light out of it; a real asteroid's trail does the same. Each
point's flux is now divided by the share of a point source's light that
the trail keeps in the aperture. On 64 sets not looked at for this, the
growth with the rate went from +0.049 to +0.013 mag on Pan-STARRS1 and from
+0.136 to +0.031 on DECam, short of the 0.02 declared beforehand; no
instrument's median or scatter got worse. The correction is kept, with the
declared test not met on DECam.

## 1. Method

The share is that of a Gaussian of the frame's FWHM, smeared along the
tracklet's motion (a line fitted through its points) over the exposure,
measured in the aperture and divided by the same for a point source. It is
1 without an exposure time in the header, for a tracklet of one point, or
for a trail shorter than 0.1 px.

The test groups of the [network on the pixels](cnn.md), with the same 100
synthetic asteroids per set: 12 Pan-STARRS1 sets, 18 ZTF, 31 Las Cumbres
and DECam's two sparse sets (its three bulge sets were left out: the search
runs for hours there and finds few). Every tracklet matched to a synthetic
asteroid was measured twice on the same frames, astrometric fit and stars,
with the correction and without. Declared beforehand, by instrument, on
points with signal-to-noise 10 or more, the rates cut in quarters:

1. where without the correction the fastest quarter's median error exceeds
   the slowest's by more than 0.03 mag, with it at most 0.02;
2. the median error no farther from 0 than without by more than 0.005;
3. on all points, the robust deviation no more than 1.02 times that
   without.

The synthetic asteroids are drawn with the Gaussian the correction
assumes. A real PSF's wings hold more of a trail outside the aperture, so
on a real asteroid the correction may be a little short.

## 2. Results

Points with signal-to-noise 10 or more; trend is the fastest quarter's
median error minus the slowest's, in magnitudes, without → with the
correction.

| Instrument | Points | Trend | Median error | Robust deviation (all points) |
|---|---|---|---|---|
| Pan-STARRS1 | 1,140 | +0.049 → +0.013 | +0.025 → +0.007 | 0.107 → 0.107 |
| Las Cumbres | 1,452 | −0.032 → −0.028 | +0.037 → +0.017 | 0.125 → 0.111 |
| DECam | 155 | +0.136 → +0.031 | +0.066 → +0.007 | 0.145 → 0.133 |
| ZTF | 827 | −0.037 → −0.037 | −0.016 → −0.016 | 0.130 → 0.130 |

Expectations 2 and 3 are met on every instrument, and 1 on all but DECam,
whose slowest quarter is left at −0.014 and fastest at +0.017, about 39
points in each. The magnitudes of catalogued asteroids changed by 0.011 mag
or less.

## 3. Discussion

The bias grew with the rate where the FWHM is near the aperture and the
exposures are long enough to trail (Pan-STARRS1, DECam); ZTF's trails stay
well inside, and the correction leaves it as it was. On the Las Cumbres
test sets the bias does not grow with the rate as it did on the training
sets, but the correction still brings the median 0.02 mag nearer to 0 and
narrows the scatter. DECam's remaining 0.03 rests on 155 points, too few to
tell it from the scatter of a quarter's median. The bias of the faintest
points (about +0.08 mag below signal-to-noise 5) is not from the trail and
is left.

Script: `examples/trail_photometry_test.jl`.
