# Learned corrections of positions and magnitudes

## Summary

Can what is known when a point is measured (its signal-to-noise, the FWHM,
where it lies on the frame, the stars near it, the tracklet's rate) predict
the error left in its position and magnitude, so that a learned correction
could take part of it out? Gradient-boosted trees were trained on 5,522
points of synthetic asteroids on 30 sets of four instruments, one set left
out at a time. On positions they took nothing out: the squared error along
the motion grew by 1%, and across it by 12%. On magnitudes they took out
31% of the squared error but 3% of the robust deviation: what they learned
is the large errors of the faintest points, whose uncertainties already
say they are large. The share of at least 10% of both, declared beforehand,
was not reached. No correction is built.

## 1. Method

Declared before running, in `examples/measurement_residuals.jl`.

**Points.** The training sets of [A network on the pixels](cnn.md), with
its 100 synthetic asteroids per set ([`inject_movers`](@ref)), searched with
[`analyze_set`](@ref)'s defaults. Every point of a tracklet matched to an
injected asteroid, against that asteroid's true position and magnitude in
the same frame: the error along the tracklet's motion and across it, and
measured minus true magnitude. The catalogued asteroids identified, against
JPL Horizons, are too few to learn from (181 points) and were reported only.

**Features,** none naming the instrument: signal-to-noise; magnitude above
the set's limit; position uncertainty over the FWHM; the FWHM; the rate in
FWHM per hour; distance to the frame's edge and to its centre; the frame's
place in the sequence; the tracklet's number of points and whether stacking
found it; the nearest Gaia star's distance and magnitude difference, the
number of stars within 5 FWHM and their summed flux within 3 FWHM.

**Screen,** in `examples/measurement_screen.jl`: one tree ensemble per
error (EvoTrees; depth 4, learning rate 0.05, rounds by early stopping on a
fifth of the training sets), trained without the set it predicts.

Expected, to go on to a declared test on the test sets: at least 10% of the
squared error and of the robust (1.4826 MAD) deviation taken out, in
position or in magnitude, over all points and on at least two instruments.

One change during the run, before any result was looked at: the frames are
put in time order before injecting, as [`analyze_set`](@ref) orders them;
in file-name order the four crowded sets drew other synthetic asteroids.

## 2. Results

Errors before any correction (arcsec; magnitudes, measured minus true):

| Instrument | Points | Mean along, across | Mean magnitude | Robust deviation along, across, magnitude |
|:--|--:|:--|:--|:--|
| Pan-STARRS1 | 2,380 | −0.001, −0.000 | +0.034 | 0.100, 0.086, 0.112 |
| ZTF | 994 | −0.007, +0.007 | +0.006 | 0.238, 0.187, 0.131 |
| Las Cumbres | 1,113 | −0.002, +0.002 | +0.054 | 0.182, 0.137, 0.133 |
| DECam | 1,035 | −0.004, +0.003 | +0.073 | 0.120, 0.081, 0.143 |

Share taken out, one set left out at a time (squared error; robust
deviation). Negative is worse than no correction:

| | Along | Across | Magnitude |
|:--|:--|:--|:--|
| All 5,522 points | −1%; −5% | −12%; −3% | 31%; 3% |
| Pan-STARRS1 | −2%; −4% | −1%; 1% | 31%; −0% |
| ZTF | 16%; 4% | −20%; −15% | 29%; 2% |
| Las Cumbres | −21%; −23% | −4%; −7% | 23%; 4% |
| DECam | −14%; −6% | −3%; −2% | 40%; 9% |
| Catalogued against JPL (181 points), trained on every injected point | −0%; −3% | 0%; 6% | — |

Looked at afterwards, not declared: the 2% of points with the largest
magnitude errors hold 39% of the squared error; their median signal-to-noise
is 1.9 against 7.9 for all points, and they are measured a median 0.70 mag
too faint. The trees took out 64% of their squared error and 6% of the
rest's.

## 3. Discussion

Positions carry no error the trees could tell from the features: the means
are within 0.01″ of zero and the robust deviations are about the size of
the uncertainties ([Uncertainties](uncertainties.md)); what a set's own
points teach does not carry to another set. On magnitudes, the gain is the
faint tail, where the reported uncertainty is already large; the core of
the distribution is left as it was. A small offset remains on three
instruments (0.03–0.07 mag too faint), not removed by the trees either,
since it differs from set to set; most of it grew with the rate and is now
counted back ([Magnitudes of trailed asteroids](trail-photometry.md)). The synthetic asteroids are drawn with
each frame's own PSF fit, which a real asteroid does not share; with no
gain on them, the catalogued points were not needed to settle it.
