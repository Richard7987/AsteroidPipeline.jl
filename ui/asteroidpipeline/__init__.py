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

__all__ = ["FindOrbFit", "Linkage", "Orbit", "ReportCheck", "SetResult", "ades_psv", "analyze_set", "check_mpc_report",
           "find_orb_fit", "fit_orbit", "julia_module", "link_nights", "orbit_ephemeris", "to_pandas"]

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


def _table(points):
    """A pandas DataFrame (or a SetResult's candidates) as a Julia table."""
    df = points.candidates if isinstance(points, SetResult) else points
    cols = {str(c): df[c].to_numpy() for c in df.columns}
    return _julia().seval("d -> AsteroidPipeline.Table(; (Symbol(k) => collect(v) for (k, v) in d)...)")(cols)


def _floats(x):
    return _julia().seval("x -> Float64[v for v in x]")(list(x))


def _codes(observatory):
    if isinstance(observatory, str):
        return observatory
    return _julia().seval("x -> String[string(v) for v in x]")([str(c) for c in observatory])


def _reported(result, ids):
    df = result.candidates
    return df[df["id"].isin(result.unknown_ids if ids is None else list(ids))]


def ades_psv(points, station: str, *, ids=None, **kwargs) -> str:
    """The ADES PSV report of `points`: a SetResult or a DataFrame of candidate points.

    From a SetResult only the tracklets `ids` are reported, by default its
    unknown ones, with `astCat` and `photCat` "Gaia3" unless given (the
    pipeline's catalogue). Other keywords go to the Julia function
    (`mode`, `trksub_prefix`, `band`, `designations`, ...).
    """
    if isinstance(points, SetResult):
        kwargs.setdefault("astCat", "Gaia3")
        kwargs.setdefault("photCat", "Gaia3")
        points = _reported(points, ids)
    return str(_julia().AsteroidPipeline.ades_psv(_table(points), station, **kwargs))


@dataclass
class ReportCheck:
    """`check_mpc_report`'s result."""

    ok: bool
    issues: list[dict]       # code, line, detail
    cleaned: str


def check_mpc_report(text: str, observatory: str, *, epochs=None, **kwargs) -> ReportCheck:
    """Check an MPC 80-column report before sending it: format, lines from other
    sets (by `epochs`, JD UTC), known objects, a missing end line, ...

    Other keywords go to the Julia function (`field`, `known`,
    `epoch_tolerance`, `position_tolerance`).
    """
    if epochs is not None:
        kwargs["epochs"] = _floats(epochs)
    r = _julia().AsteroidPipeline.check_mpc_report(text, observatory=observatory, **kwargs)
    issues = _julia().seval("r -> [(String(i.code), i.line, i.detail) for i in r.issues]")(r)
    return ReportCheck(ok=bool(r.ok), issues=[{"code": str(c), "line": int(n), "detail": str(d)} for c, n, d in issues],
                       cleaned=str(r.cleaned))


_ELEMENTS = ("a", "e", "i", "node", "peri", "M", "q")


def _elements(nt):
    return {k: float(getattr(nt, k)) for k in _ELEMENTS}


@dataclass
class Orbit:
    """A `fit_orbit` orbit; `julia` is the Julia result, which `orbit_ephemeris` takes."""

    epoch: float             # JD TT of the state
    state: list[float]       # heliocentric position (AU) and velocity (AU/day), ICRF equatorial
    covariance: list[list[float]]
    elements: dict[str, float]          # a, e, i, node, peri, M, q: heliocentric ecliptic J2000, degrees
    sigma_elements: dict[str, float]
    residuals: Any           # pandas.DataFrame: ra (times cos dec), dec, arcsec
    used: list[bool]
    rms: float
    arc_days: float
    julia: Any


def _orbit(r) -> Orbit:
    plain = _julia().seval("r -> (state = Float64.(r.state), covariance = [Float64.(collect(row)) for row in eachrow(r.covariance)], used = Bool.(r.used))")(r)
    return Orbit(epoch=float(r.epoch), state=[float(v) for v in plain.state],
                 covariance=[[float(v) for v in row] for row in plain.covariance],
                 elements=_elements(r.elements), sigma_elements=_elements(r.sigma_elements),
                 residuals=to_pandas(r.residuals), used=[bool(u) for u in plain.used],
                 rms=float(r.rms), arc_days=float(r.arc_days), julia=r)


def fit_orbit(ra, dec, epochs, observatory, *, sigma=0.5, outlier_sigma: float = 3.0) -> Orbit:
    """A preliminary two-body orbit from `ra`, `dec` (degrees) at `epochs` (JD UTC),
    seen from the MPC site `observatory` (one code, or one per observation).

    The observers' positions come from JPL Horizons (a live request).
    """
    s = sigma if isinstance(sigma, (int, float)) else _floats(sigma)
    r = _julia().AsteroidPipeline.fit_orbit(_floats(ra), _floats(dec), _floats(epochs), _codes(observatory),
                                            sigma=s, outlier_sigma=outlier_sigma)
    return _orbit(r)


def orbit_ephemeris(orbit, epochs, observatory: str):
    """Where `orbit` (an Orbit) puts the object from the MPC site `observatory` at
    `epochs` (JD UTC): a DataFrame of ra, dec (degrees), delta, r (AU) and
    sigma (arcsec, 1σ). A live request to JPL Horizons.
    """
    o = orbit.julia if isinstance(orbit, Orbit) else orbit
    return to_pandas(_julia().AsteroidPipeline.orbit_ephemeris(o, _floats(epochs), observatory))


@dataclass
class FindOrbFit:
    """`find_orb_fit`'s result."""

    epoch: float             # JD TT
    elements: dict[str, float]
    sigma_elements: dict[str, float]
    rms: float
    n_used: int
    n_obs: int
    perturbers: str
    ephemeris: Any           # pandas.DataFrame: jd, ra, dec, sigma_pos (empty without `ephemeris`)
    julia: Any


def find_orb_fit(observations, station: str | None = None, *, ids=None, ephemeris=None, **kwargs) -> FindOrbFit:
    """An orbit from Find_Orb (which integrates the planets), if its `fo` is installed.

    `observations` is a list of MPC 80-column lines, or a SetResult or a
    DataFrame of one object's points with `station`, its MPC code (from a
    SetResult, the tracklets `ids`). `ephemeris` asks for positions too:
    a dict with start (JD UTC), step (days) and n. Other keywords go to
    the Julia function (`fo_path`, `perturbers`, `ephemeris_code`, ...).
    """
    jl = _julia()
    if ephemeris is not None:
        kwargs["ephemeris"] = jl.seval("(s, d, n) -> (start=Float64(s), step=Float64(d), n=Int(n))")(
            ephemeris["start"], ephemeris["step"], ephemeris["n"])
    if isinstance(observations, list):
        r = jl.AsteroidPipeline.find_orb_fit(jl.seval("x -> String[string(v) for v in x]")(observations), **kwargs)
    else:
        if station is None:
            raise ValueError("points need the station's MPC code")
        if isinstance(observations, SetResult):
            if ids is None:
                raise ValueError("from a SetResult, say which tracklets are the object: ids=[...]")
            observations = _reported(observations, ids)
        r = jl.AsteroidPipeline.find_orb_fit(_table(observations), station, **kwargs)
    return FindOrbFit(epoch=float(r.epoch), elements=_elements(r.elements), sigma_elements=_elements(r.sigma_elements),
                      rms=float(r.rms), n_used=int(r.n_used), n_obs=int(r.n_obs), perturbers=str(r.perturbers),
                      ephemeris=to_pandas(r.ephemeris), julia=r)


@dataclass
class Linkage:
    """One object `link_nights` found: tracklets as (night, id), night counted from 0."""

    tracklets: list[tuple[int, int]]
    orbit: Orbit
    dropped: list[tuple[int, int, float]]   # (night, id, epoch) of the points left out


def link_nights(nights, observatory, **kwargs) -> list[Linkage]:
    """Link tracklets of different nights into objects, by orbit.

    `nights[k]` is night k's points: a SetResult, or a DataFrame with id,
    ra, dec (degrees) and epoch (JD UTC); tracklet ids must not repeat
    within a night. `observatory` is one MPC code or one per night.
    Keywords: `sigma`, `max_days`, `outlier_sigma`, `min_nights` (3).
    The observers' positions come from JPL Horizons (a live request).
    """
    jl = _julia()
    tables = jl.seval("x -> Any[t for t in x]")([_table(n) for n in nights])
    links = jl.AsteroidPipeline.link_nights(tables, _codes(observatory), **kwargs)
    plain = jl.seval("""ls -> [([(Int(t.night) - 1, Int(t.id)) for t in l.tracklets],
                               [(Int(d.night) - 1, Int(d.id), Float64(d.epoch)) for d in l.dropped]) for l in ls]""")(links)
    out = []
    for link, (tracklets, dropped) in zip(links, plain):
        out.append(Linkage(tracklets=[(int(n), int(i)) for n, i in tracklets], orbit=_orbit(link.orbit),
                           dropped=[(int(n), int(i), float(e)) for n, i, e in dropped]))
    return out
