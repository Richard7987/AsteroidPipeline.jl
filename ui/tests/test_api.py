"""The Python API's packaging; the analysis itself is tested by the Julia suite."""

import json
import os
import posixpath
import tomllib
from pathlib import Path

import pytest

import asteroidpipeline

ROOT = Path(__file__).resolve().parents[2]
API = ROOT / "ui" / "asteroidpipeline"
UUID = tomllib.loads((ROOT / "Project.toml").read_text())["uuid"]


def test_import_needs_no_julia():
    assert callable(asteroidpipeline.analyze_set)
    assert asteroidpipeline._JL is None


def test_checkout_points_at_the_repository():
    spec = json.loads((API / "juliapkg.json").read_text())["packages"]["AsteroidPipeline"]
    assert spec["uuid"] == UUID and spec["dev"]
    assert (API / spec["path"]).resolve() == ROOT


def test_wheel_points_at_the_bundled_library():
    spec = json.loads((API / "juliapkg.wheel.json").read_text())["packages"]["AsteroidPipeline"]
    assert spec["uuid"] == UUID and spec["dev"]
    build = tomllib.loads((ROOT / "pyproject.toml").read_text())["tool"]["hatch"]["build"]["targets"]["wheel"]
    included = build["force-include"]
    assert included["ui/asteroidpipeline/juliapkg.wheel.json"] == "asteroidpipeline/juliapkg.json"
    bundled = posixpath.normpath(posixpath.join("asteroidpipeline", spec["path"]))
    assert included["Project.toml"] == bundled + "/Project.toml"
    assert included["src"] == bundled + "/src"


@pytest.mark.skipif(not os.environ.get("ASTEROIDPIPELINE_API_TESTS"), reason="starts Julia; set ASTEROIDPIPELINE_API_TESTS=1")
def test_calls_the_library():
    m = asteroidpipeline.julia_module()
    assert m.pipeline_config(0.25).threshold == 6.0
    jl = asteroidpipeline._julia()
    df = asteroidpipeline.to_pandas(jl.seval("AsteroidPipeline.Table(id=[1, 1], ra=[10.0, 10.1])"))
    assert list(df.columns) == ["id", "ra"] and df["ra"].tolist() == [10.0, 10.1]


needs_julia = pytest.mark.skipif(not os.environ.get("ASTEROIDPIPELINE_API_TESTS"),
                                 reason="starts Julia; set ASTEROIDPIPELINE_API_TESTS=1")


def _set_result():
    import pandas as pd
    points = pd.DataFrame({"id": [1, 1, 2, 2], "frame": [1, 2, 1, 2], "x": [10, 12, 50, 50], "y": [10, 11, 60, 61],
                           "ra": [150.0, 150.001, 150.02, 150.02], "dec": [2.0, 2.0005, 2.01, 2.0101],
                           "epoch": [2460500.5, 2460500.52, 2460500.5, 2460500.52], "mag": [20.1, 20.2, 19.0, 19.1],
                           "mag_err": [0.1, 0.1, 0.05, 0.05], "pos_err": [0.2, 0.2, 0.1, 0.1]})
    return asteroidpipeline.SetResult(name="s", reliable=True, candidates=points, known={2: "(433) Eros"}, stacked=set(),
                                      unknown_ids=[1], limiting_mag=21.0, report="", report_kind="candidates",
                                      warnings=[], frames_used=[1, 2], dropped=[], julia=None)


@needs_julia
def test_ades_from_a_set_reports_its_unknown_tracklets():
    r = _set_result()
    psv = asteroidpipeline.ades_psv(r, "F51")
    lines = psv.strip().split("\n")
    assert "astCat" in lines[0] and "photCat" in lines[0]
    assert len(lines) == 3 and all("|F51|" in l for l in lines[1:])
    assert len(asteroidpipeline.ades_psv(r.candidates, "F51").strip().split("\n")) == 5


@needs_julia
def test_report_check():
    c = asteroidpipeline.check_mpc_report("", "F51")
    assert not c.ok and c.issues[0]["code"] == "empty" and "F51" in c.cleaned


@needs_julia
def test_orbit_and_linkage_conversions():
    jl = asteroidpipeline._julia()
    el = "(a=2.5, e=0.1, i=5.0, node=80.0, peri=70.0, M=10.0, q=2.25)"
    o = asteroidpipeline._orbit(jl.seval(f"""(epoch=2.4605e6, state=[1.0, 2, 3, 0.01, 0.02, 0.0], covariance=[i == j ? 1e-8 : 0.0 for i in 1:6, j in 1:6],
        elements={el}, sigma_elements={el}, residuals=AsteroidPipeline.Table(ra=[0.1, -0.1, 0.0], dec=[0.0, 0.1, -0.1]),
        used=[true, true, false], rms=0.1, arc_days=10.0)"""))
    assert o.state[1] == 2.0 and o.covariance[2][2] == 1e-8 and o.covariance[0][1] == 0.0
    assert o.elements["a"] == 2.5 and o.used == [True, True, False] and list(o.residuals["dec"]) == [0.0, 0.1, -0.1]
    assert asteroidpipeline.link_nights([_set_result().candidates[:0]] * 2, "F51") == []
