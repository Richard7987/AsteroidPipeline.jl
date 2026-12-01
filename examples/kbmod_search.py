"""KBMOD's search on the sets examples/stacking_kbmod.jl prepares (its header
declares the design). Writes kbmod.json next to each set's inputs.

    python examples/kbmod_search.py <dir> [set ...]
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from astropy.io import fits
from kbmod.configuration import SearchConfiguration
from kbmod.core.image_stack_py import ImageStackPy
from kbmod.core.psf import PSF
from kbmod.run_search import SearchRunner
from kbmod.trajectory_generator import KBMODV1Search

STRIPS = 32   # starting rows searched in turn, so that 8 results a pixel fit in memory

names = set(sys.argv[2:])
for folder in sorted(p for p in Path(sys.argv[1]).iterdir() if (p / "meta.json").exists()):
    if names and folder.name not in names:
        continue
    meta = json.loads((folder / "meta.json").read_text())
    sci = fits.getdata(folder / "sci.fits").astype(np.float32)
    times = np.array(meta["mjd"])
    stack = ImageStackPy(
        times,
        list(sci),
        [np.ones_like(s) for s in sci],
        psfs=[PSF.make_gaussian_kernel(f / (2 * math.sqrt(2 * math.log(2)))) for f in meta["fwhm"]],
    )
    days = times[-1] - times[0]
    step = np.median(meta["fwhm"]) / 2 / days            # pixels/day that move the end half a FWHM
    vmin, vmax = meta["min_speed"], meta["max_speed"]
    n_v = math.ceil((vmax - vmin) / step) + 1
    n_a = math.ceil(2 * math.pi * vmax / step)
    height, width = sci.shape[1:]
    edges = np.linspace(0, height, STRIPS + 1).round().astype(int)
    rows, t0 = [], time.time()
    for lo, hi in zip(edges[:-1], edges[1:]):
        config = SearchConfiguration()
        config.set("num_obs", len(times))
        config.set("cpu_only", True)
        config.set("x_pixel_bounds", [0, int(width)])
        config.set("y_pixel_bounds", [int(lo), int(hi)])
        gen = KBMODV1Search(n_v, vmin, vmax, n_a, -math.pi, math.pi)
        results = SearchRunner().run_search(config, stack, trj_generator=gen)
        rows += [
            {"x": float(r["x"]), "y": float(r["y"]), "vx": float(r["vx"]), "vy": float(r["vy"]),
             "likelihood": float(r["likelihood"])}
            for r in results.table
        ]
        print(f"{folder.name}: rows {lo}-{hi}, {len(rows)} results, {time.time() - t0:.0f} s", flush=True)
    seconds = time.time() - t0
    (folder / "kbmod.json").write_text(json.dumps(
        {"results": rows, "seconds": seconds, "trajectories": n_v * n_a, "speeds": n_v, "angles": n_a,
         "strips": STRIPS}))
    print(f"{folder.name}: {len(rows)} results from {n_v * n_a} trajectories in {seconds:.0f} s", flush=True)
