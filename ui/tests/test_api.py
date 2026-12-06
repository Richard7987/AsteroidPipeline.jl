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
