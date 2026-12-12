#=
What the dipole test (run_pipeline's max_negative) changes on campaign
sets with synthetic asteroids added:

    julia --project=. examples/dipole_test.jl

Declared before running:

Sets and injections as in real_bogus_dataset.jl (same seeds), without the
two sets analyze_set marks unreliable. Each set is searched three times by
analyze_set, no stacking: without the test, and with max_negative at 8
and at 6 (the detection threshold: a negative as deep as what counts as a
source). Counted each time: injected asteroids recovered
(injection_recovery), catalogued asteroids identified, and the other
tracklets, which are false but for the few uncatalogued asteroids.

Each set's counts are cached in data/real/dipole_test2, the first run's in
data/real/dipole_test.

Run again after inject_movers came to fit the frames together, as analyze_set
does (2026-11-19). On the sets kept aside (docs/src/validation/holdout.md) its
frame-by-frame fits were found up to 33" off, and on these sets 0.8-1.05"
from the joint fit on 5 frames and missing on 1 (XY72_p11): synthetic
asteroids were placed there up to 1" from where the search measures them.
Same sets, seeds and settings; nothing else changed.

The counts on the validation page are from a run made before pipeline_config
set max_negative, when the first search was analyze_set with its defaults.
The configuration is now built here, from the header's pixel scale, so that
the test can be switched off.
Run again after the FWHM came to be measured with Gaussian-weighted second
moments matched to each star (2026-11-28). The 7x7 px box it was measured
in held it to about 4.5 px at most: 3.6 px for a star 4 px wide, 4.5 for
one 10 px wide. It sets the photometry's aperture and the frames' limit, a
position's Cramér–Rao bound and the width of the synthetic asteroids.
On these frames it gave 3.8-4.1 px where the stars are 4.7-6.0 px wide.
Same sets, seeds and settings. Expected: the criteria above met again;
fewer synthetic asteroids found with the test and without it. Cache
data/real/dipole_test3.

Run again after inject_movers came to draw each synthetic asteroid as bright
inside the zero point's 5 px aperture as a star of its magnitude
(2026-11-28). It had put the zero point's counts into the whole Gaussian, of
which a 5 px aperture holds 99% at a FWHM of 4 px and 87% at 5.8: since the
FWHM fix, bright synthetic asteroids came out 0.02-0.26 mag fainter than
drawn, the most on the widest frames (uncertainty_test5). The paragraph
above is wrong in one point: the photometry's aperture is 5 px, not the
FWHM. Same sets, seeds and settings. Expected: the criteria above met again;
more synthetic asteroids found than in the third run (423, 423, 420) and no
more than in the second (589, 587, 583). Cache data/real/dipole_test4.

Run again at version 1.8.0 (2026-12-09), unchanged, into a cache of its own
(dipole_test5): since the run reported, the search's defaults changed (the speed
searched is set by the field and the sequence, with a test of the trail a
fast tracklet must leave; the stacked search scores a track near a mask on
the other frames, and its threshold is measured on the scrambled tracks
that pass its tests; the FWHM, the trail test and the linking were made
faster with the same results). The expectations are not changed.

Run again with max_untrailed_speed (2026-12-11), into dipole_test6: a
tracklet faster than 210"/h whose trail is too short to test is dropped.
Declared before running: with the test at 6, at most 1% fewer synthetic
asteroids and no more catalogued lost or other tracklets than at 1.8.0
(452, 23, 4).
Result: the same on every set. This test calls pipeline_config without
image_size and epochs, so it searches up to 210"/h and does not measure
the faster speeds either. Found after running.
=#
using AsteroidPipeline, FITSIO, Printf, Random, Serialization

const SETS = ["XY14_p10", "XY15_p01", "XY25_p10", "XY26_p01", "XY42_p11", "XY45_p01", "XY45_p10",
              "XY45_p11", "XY54_p10", "XY72_p01", "XY72_p11", "XY73_p00", "XY73_p01"]
const LEFT_OUT = ("XY14_p10", "XY73_p00")
const LIMITS = (Inf, 8.0, 6.0)
const DATA = joinpath(@__DIR__, "..", "data", "real", "iasc")
const CACHE = joinpath(@__DIR__, "..", "data", "real", "dipole_test6")

orbits = read_mpcorb(download_mpcorb())
mkpath(CACHE)
total = Dict(l => zeros(Int, 3) for l in LIMITS)
for (k, name) in enumerate(SETS)
    name in LEFT_OUT && continue
    cache = joinpath(CACHE, name * ".jls")
    counts = if isfile(cache)
        deserialize(cache)
    else
        paths = sort(filter(f -> endswith(lowercase(f), ".fits"), readdir(joinpath(DATA, name); join=true)))
        work = mktempdir()
        injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(20.0, 23.0),
                                        speed_range=(5.0, 100.0), rng=Xoshiro(2000 + k))
        scale = FITS(injected[1]) do f
            AsteroidPipeline._pixel_scale_arcsec(load_wcs(read_header(f[1], String)), reverse(size(f[1])))
        end
        config = pipeline_config(scale; n_frames=length(injected))
        out = Dict{Float64,Vector{Int}}()
        for limit in LIMITS
            r = analyze_set(injected; workdir=mkpath(joinpath(work, "run$limit")), extract_to=work, observatory="F51",
                            mpcorb=orbits, name=name, stack=false, config=merge(config, (max_negative=limit,)))
            rec = injection_recovery(r.candidates, truth)
            ids = unique(r.candidates.id)
            mine = Set(rec.tracklet[rec.recovered])
            out[limit] = [count(rec.recovered), length(r.known), count(id -> !(id in mine) && !haskey(r.known, id), ids)]
        end
        serialize(cache, out)
        out
    end
    for l in LIMITS
        total[l] .+= counts[l]
    end
    @printf("%s: %s\n", name, join((@sprintf("%g: %d injected, %d known, %d other", l, counts[l]...) for l in LIMITS), " | "))
    flush(stdout)
end
@printf("all: %s\n", join((@sprintf("%g: %d injected, %d known, %d other", l, total[l]...) for l in LIMITS), " | "))
