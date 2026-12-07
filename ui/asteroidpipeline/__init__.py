"""AsteroidPipeline.jl from Python.

    pip install "asteroidpipeline[api]"

    import asteroidpipeline as ap
    result = ap.analyze_set("XY15_p01.zip", observatory="F51")
    result.candidates          # a pandas DataFrame, one row per point
    print(result.report)       # the MPC report

The analysis is the Julia library, run in this process through juliacall. The
first import downloads Julia if there is none and installs the library (the
copy inside this package, or the repository's in a checkout); that takes
several minutes once. Julia starts with as many threads as the machine has
unless PYTHON_JULIACALL_THREADS says otherwise.

Every function of the library is reachable through `julia_module()`, e.g.
`ap.julia_module().pipeline_config(0.25)`; `to_pandas` turns a table it
returns into a DataFrame.
"""

from __future__ import annotations

import os
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

__all__ = ["SetResult", "analyze_set", "julia_module", "to_pandas"]

_JL = None


def _julia():
    global _JL
    if _JL is None:
        os.environ.setdefault("PYTHON_JULIACALL_THREADS", "auto")
        # Julia's own signal handling is needed with more than one thread
        os.environ.setdefault("PYTHON_JULIACALL_HANDLE_SIGNALS", "yes")
        try:
            from juliacall import Main as jl
        except ImportError:
            raise ImportError('The Python API needs juliacall and pandas: pip install "asteroidpipeline[api]"') from None
        jl.seval("using AsteroidPipeline, PythonCall")
        _JL = jl
    return _JL


def julia_module():
    """The AsteroidPipeline Julia module, for any function this module doesn't wrap."""
    return _julia().AsteroidPipeline


def to_pandas(table):
    """A Julia table (any Tables.jl table, e.g. a TypedTables.Table) as a pandas DataFrame."""
    return _julia().PythonCall.pytable(table)


@dataclass
class SetResult:
    """`analyze_set`'s result; `julia` holds the full Julia named tuple."""

    name: str
    reliable: bool
    candidates: Any          # pandas.DataFrame: id, frame, x, y, ra, dec, epoch, mag, mag_err, pos_err
    known: dict[int, str]    # tracklet id -> known object's name
    stacked: set[int]        # tracklets found only by the stacked search
    unknown_ids: list[int]
    limiting_mag: float
    report: str
    report_kind: str         # "blank", "candidates" or "unreliable"
    warnings: list[str]
    frames_used: list[int]
    dropped: list[int]
    julia: Any


def analyze_set(source, *, observatory: str, workdir=None, **kwargs) -> SetResult:
    """Analyze one image set: a .zip, a folder of FITS frames, or a list of FITS paths.

    `observatory` is the MPC code. Other keywords go to the Julia function as
    they are (`mpcorb`, `itf`, `digest2`, `offline`, `stack`, ...); see
    https://richard7987.github.io/AsteroidPipeline.jl/stable/ for them.
    """
    jl = _julia()
    if isinstance(source, (str, os.PathLike)):
        src = str(source)
    else:
        src = jl.seval("x -> String[string(p) for p in x]")([str(p) for p in source])
    work = str(workdir) if workdir is not None else tempfile.mkdtemp(prefix="asteroidpipeline-")
    kw = {k: str(v) if isinstance(v, Path) else v for k, v in kwargs.items()}
    r = jl.AsteroidPipeline.analyze_set(src, workdir=work, observatory=observatory, **kw)
    plain = jl.seval("""r -> (
        known = Dict{Int,String}(Int(k) => String(v) for (k, v) in r.known),
        stacked = Int.(collect(r.stacked)), unknown_ids = Int.(r.unknown_ids),
        warnings = String.(r.warnings), frames_used = Int.(r.frames_used), dropped = Int.(r.dropped),
        report_kind = String(r.report_kind), limiting_mag = Float64(r.limiting_mag))""")(r)
    return SetResult(
        name=str(r.name),
        reliable=bool(r.reliable),
        candidates=to_pandas(r.candidates),
        known={int(k): str(v) for k, v in plain.known.items()},
        stacked={int(i) for i in plain.stacked},
        unknown_ids=[int(i) for i in plain.unknown_ids],
        limiting_mag=float(plain.limiting_mag),
        report=str(r.report),
        report_kind=str(plain.report_kind),
        warnings=[str(w) for w in plain.warnings],
        frames_used=[int(i) for i in plain.frames_used],
        dropped=[int(i) for i in plain.dropped],
        julia=r,
    )
