# Use it from Python

The `asteroidpipeline` package on PyPI holds the terminal app and, with the
`api` extra, a Python interface to the library: the same Julia code, run in
the Python process through [juliacall](https://juliapy.github.io/PythonCall.jl/stable/juliacall/).

```sh
pip install "asteroidpipeline[api]"
```

The first `import` downloads Julia if there is none (any Julia 1.11 or newer
on the `PATH` is used instead) and installs the library carried inside the
package; that takes several minutes, once. Julia runs with as many threads as
the machine has, unless `PYTHON_JULIACALL_THREADS` is set.

## One set

```python
import asteroidpipeline as ap

r = ap.analyze_set("set.zip", observatory="F51")
r.candidates        # pandas DataFrame: id, frame, x, y, ra, dec, epoch, mag, mag_err, pos_err
r.known             # {tracklet id: known object's name}
r.unknown_ids       # the tracklets no known object explains
print(r.report)     # the MPC report
```

`analyze_set` takes what [`analyze_set`](@ref) takes: a `.zip`, a folder of
FITS files or a list of their paths, and its keywords as they are
(`mpcorb`, `itf`, `digest2`, `offline`, `stack`, ...). Without `workdir`,
the working files go to a new temporary folder. The result has `name`,
`reliable`, `candidates`, `known`, `stacked`, `unknown_ids`, `limiting_mag`,
`report`, `report_kind`, `warnings`, `frames_used`, `dropped`, and `julia`,
the whole Julia result.

The MPC's orbits take ~10 s to read; to reuse them across sets, read them
once in Julia and pass them on:

```python
m = ap.julia_module()
orbits = m.read_mpcorb(m.download_mpcorb())
for path in ["XY15_p01.zip", "XY25_p10.zip"]:
    r = ap.analyze_set(path, observatory="F51", mpcorb=orbits)
```

## Reports

```python
open("XY15_p01.psv", "w").write(ap.ades_psv(r, "F51"))   # its unknown tracklets, Gaia3 catalogues
ap.ades_psv(r, "F51", ids=[3, 7])                       # these tracklets
c = ap.check_mpc_report(open("report.txt").read(), "F51", epochs=[2460500.51, 2460500.53])
c.ok, c.issues, c.cleaned
```

[`ades_psv`](@ref) also takes a DataFrame of points (`id`, `ra`, `dec`,
`epoch`, and `mag`, `mag_err`, `pos_err` if there are any).
[`check_mpc_report`](@ref) returns `ok`, the `issues` (each a dict of
`code`, `line` and `detail`) and the `cleaned` report.

## Nights and orbits

```python
nights = [ap.analyze_set(p, observatory="F51") for p in ["night1.zip", "night2.zip", "night3.zip"]]
for link in ap.link_nights(nights, "F51"):
    link.tracklets          # [(night, id), ...], night counted from 0
    link.orbit.elements     # {"a": ..., "e": ..., "i": ..., ...}

o = ap.fit_orbit(ra, dec, epochs, "F51")            # degrees, JD UTC
ap.orbit_ephemeris(o, [2460530.5], "F51")           # DataFrame: ra, dec, delta, r, sigma
f = ap.find_orb_fit(nights[0], "F51", ids=[3])      # with Find_Orb installed
```

A night may also be a DataFrame with `id`, `ra`, `dec` and `epoch`; the
tracklets of several sets of one night need ids that differ. [`link_nights`](@ref),
[`fit_orbit`](@ref) and [`orbit_ephemeris`](@ref) ask JPL Horizons for the
observer's positions. An `Orbit` has `epoch`, `state`, `covariance`,
`elements`, `sigma_elements`, `residuals` (a DataFrame), `used`, `rms` and
`arc_days`; [`find_orb_fit`](@ref) returns `elements`, `sigma_elements`,
`rms`, `n_used`, `n_obs`, `perturbers` and `ephemeris`, when asked for
with `ephemeris=dict(start=jd, step=days, n=count)`. Each result keeps
the Julia one as `julia`.

## The rest of the library

`julia_module()` is the Julia module itself: every function in the
reference pages is called on it with Python arguments, and
`to_pandas` turns any table one returns into a DataFrame.

```python
m = ap.julia_module()
cfg = m.pipeline_config(0.25)              # settings for a 0.25"/px camera
stars = ap.to_pandas(m.gaia_reference_stars(150.0, 2.0, 0.2, epoch_jd=2460500.5))
```
