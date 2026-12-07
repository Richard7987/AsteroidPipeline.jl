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

## The rest of the library

`julia_module()` is the Julia module itself: every function in the
reference pages is called on it with Python arguments, and
`to_pandas` turns any table one returns into a DataFrame.

```python
m = ap.julia_module()
cfg = m.pipeline_config(0.25)              # settings for a 0.25"/px camera
stars = ap.to_pandas(m.gaia_reference_stars(150.0, 2.0, 0.2, epoch_jd=2460500.5))
```
