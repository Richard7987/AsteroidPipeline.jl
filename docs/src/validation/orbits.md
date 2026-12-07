# Preliminary orbits

## Summary

[`fit_orbit`](@ref) fitted 40 short arcs of real MPC astrometry of 15 known
asteroids, cut as a new discovery would have them: 3 nights, 10 days and
30 days. Against JPL's orbits for the same objects, the semi-major axis was
off by a median 4.5% from 3 nights, 0.5% from 10 days and 0.03% from
30 days, and the position predicted 30 days later by a median 37″, 15″ and
1.2″. The predicted position fell within the fit's own 1σ in 37 of the 40
arcs and within 2σ in all. [Find\_Orb](@ref "Against Find_Orb"), which
integrates the planets, predicted as well from the same arcs.

## 1. Method

Gauss's method on the first, middle and last observation gives a first
orbit per root of its eighth-degree equation; systematic ranging (Virtanen,
Muinonen & Bowell 2001) gives others: a grid of distances at the first and
last observation, joined by Lambert's problem, of which the five fitting
best are kept. Each is refined by least squares on the heliocentric state at
the middle epoch, the observers' positions from JPL Horizons, light time
included, and the best kept. Observations off by more than 3σ are left out
one at a time.

The motion is two-body around the Sun: no planet perturbs it. The
uncertainties come from the fit's covariance, propagated linearly.

## 2. Data

Declared before running, in `examples/orbit_test.jl`:

| | |
|:--|:--|
| Objects | the numbered asteroids 1000, 2000, …, 10000, chosen by number only; the near-Earth asteroids (433) Eros, (1036) Ganymed, (1627) Ivar; the Jupiter trojans (588) Achilles, (624) Hektor |
| Observations | the MPC's CCD observations of each from 2024-01-01 on, every station, 0.5″ each |
| Arcs | from the first night: the first 3 nights; everything within 10 days; within 30 days |
| Compared | osculating a, e, i against JPL Horizons' at the same epoch; the position 30 days after the arc, from the geocentre, against Horizons' ephemeris |

Five arcs had fewer than 3 nights and were not fitted. For (10000), the
3-night and 10-day arcs are the same observations, counted twice.

## 3. Results

| Arc | Arcs fitted | Median rms | a off, median (max) | +30 d off, median (max) | Beyond 2σ |
|:--|:--|:--|:--|:--|:--|
| 3 nights | 15 | 0.10″ | 4.5% (18%) | 37″ (908″) | 0 |
| 10 days | 11 | 0.14″ | 0.5% (2.7%) | 15″ (100″) | 0 |
| 30 days | 14 | 0.17″ | 0.03% (13%) | 1.2″ (34″) | 0 |

Every arc, object by object:

| Object | 3 nights: a (JPL) | 10 days: a | 30 days: a | +30 d off / σ, the three arcs |
|:--|:--|:--|:--|:--|
| (1000) | 3.29 ± 0.30 (3.170) | 3.166 ± 0.007 | 3.1706 ± 0.0007 | 344″/431″, 16″/27″, 0.3″/2.9″ |
| (2000) | 2.382 ± 0.017 (2.379) | 2.3791 ± 0.0019 | 2.37940 ± 0.00010 | 27″/83″, 1.5″/11″, 0.1″/1.2″ |
| (3000) | 2.04 ± 0.09 (2.351) | 2.35 ± 0.05 | 2.3516 ± 0.0012 | 908″/1373″, 8.3″/104″, 4.4″/6.1″ |
| (4000) | 2.1 ± 0.6 (2.589) | — | 2.3 ± 0.4 | 37″/70″, —, 34″/60″ |
| (5000) | 2.26 ± 0.20 (2.537) | — | 2.45 ± 0.19 | 52″/35″, —, 22″/36″ |
| (6000) | 2.5 ± 0.4 (2.603) | 2.62 ± 0.16 | 2.601 ± 0.007 | 25″/94″, 4.8″/38″, 1.3″/4.3″ |
| (7000) | 2.47 ± 0.05 (2.464) | — | 2.473 ± 0.020 | 1.9″/18″, —, 2.4″/8.5″ |
| (8000) | 2.96 ± 0.14 (3.065) | — | — | 19″/17″, —, — |
| (9000) | 2.12 ± 0.11 (2.230) | 2.17 ± 0.06 | 2.2299 ± 0.0019 | 147″/177″, 100″/94″, 1.2″/10″ |
| (10000) | 2.57 ± 0.08 (2.586) | same arc | 2.5854 ± 0.0006 | 36″/243″, same, 1.5″/6.5″ |
| (433) Eros | 1.36 ± 0.19 (1.458) | 1.46 ± 0.07 | 1.4569 ± 0.0018 | 33″/266″, 12″/105″, 4.8″/6.0″ |
| (1036) Ganymed | 2.53 ± 0.13 (2.666) | 2.60 ± 0.08 | 2.668 ± 0.007 | 44″/42″, 24″/28″, 0.8″/5.0″ |
| (1627) Ivar | 1.8 ± 0.5 (1.864) | 1.82 ± 0.19 | 1.863 ± 0.005 | 40″/305″, 35″/125″, 0.4″/5.3″ |
| (588) Achilles | 5.5 ± 1.4 (5.211) | 5.18 ± 0.16 | 5.212 ± 0.004 | 20″/328″, 15″/76″, 0.8″/4.1″ |
| (624) Hektor | 5.3 ± 1.6 (5.273) | 5.28 ± 0.06 | 5.2729 ± 0.0016 | 164″/502″, 3.8″/41″, 0.8″/2.1″ |

## 4. Discussion

**The uncertainties.** 37 of 40 predictions fell within 1σ, more than the 68%
a Gaussian would give: with 0.5″ per observation against residuals of
0.1–0.2″, the stated uncertainty is conservative for these data. Pass the
observations' own uncertainties as `sigma` when they are known.

**(4000)'s 30-day arc** is 20 observations on 5 nights from two ATLAS
stations; its fit has a = 2.3 ± 0.4 AU, JPL's 2.589, within 1σ. JPL's orbit
fits those 20 observations no better: rms 0.47″, against 0.44″ for the orbit
found. The data allow both, and the stated uncertainty says so.

**Run again** on 2026-12-06, the same arcs: the tables above are this run's.
The first run, before a change to how first orbits are started
(2026-11-10), found the same orbits within a few per cent but, on some
arcs, a narrower uncertainty: (4000)'s 30-day arc had a = 2.26 ± 0.03 AU and
its prediction 34″ off for a σ of 8″, the one arc beyond 2σ then.

**What it is for.** A first orbit: is the object a near-Earth asteroid, a
trojan, a main-belt one; where to look for it in the coming nights; whether
two nights' tracklets can be the same object. Not an orbit for impact
monitoring or precise ephemerides, which need planetary perturbations and the
MPC's or JPL's processing of every observation.

**What wasn't tested.** Arcs of the pipeline's own measurements (no set here
has an object observed on several nights), comets, and objects passing
within a few hundredths of an AU of the Earth.

## Against Find_Orb

[`find_orb_fit`](@ref) fits the same 40 arcs with Bill Gray's Find\_Orb, which
integrates the planets: JPL's DE440, the planets and the Moon, its own
weights and star-catalogue debiasing (`examples/find_orb_test.jl`). Declared
before the run, for `fit_orbit` to serve as a first orbit: on each arc length,
its median position error 30 days on at most twice Find\_Orb's; within its own
2σ on at least 36 of the 40 arcs.

| Arc | a off, median: fit_orbit, Find_Orb | +30 d off, median | Within 2σ |
|:--|:--|:--|:--|
| 3 nights | 4.5%, 4.5% | 37″, 36″ | 15, 14 of 15 |
| 10 days | 0.54%, 0.47% | 15″, 14″ | 11, 11 of 11 |
| 30 days | 0.03%, 0.03% | 1.3″, 1.2″ | 14, 14 of 14 |

Both met. On arcs of days to weeks the orbit is limited by the arc, not by
the planets: the two programs miss by nearly the same amount, arc by arc.
Find\_Orb states smaller uncertainties; its one prediction beyond 2σ is
(1000)'s 3-night arc, 345″ off for a σ of 88″, where `fit_orbit`'s is 431″.

## 5. Reproducing

```sh
julia --project=. examples/orbit_test.jl
julia --project=. examples/find_orb_test.jl <path of fo> <Find_Orb's home>
```

It fetches the observations from the MPC into `data/real/orbits` and asks JPL
Horizons for the observers' positions and the comparison orbits. `find_orb_test.jl`
needs Find\_Orb built (see [Follow-up tools](../guides/follow-up.md)) and
keeps each arc's result in `data/real/find_orb_test`.
