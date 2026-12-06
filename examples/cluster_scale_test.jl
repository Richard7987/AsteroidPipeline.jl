#=
The grouping of a trail's pieces scaled to each set, against the fixed
15 and 60 px, on Pan-STARRS1 and on the other telescopes:

    julia --project=. examples/cluster_scale_test.jl <ps1|ztf|lco|decam> [set ...]

Named sets are measured alone, the others read from their cache.

Declared before running (2026-12-05):

run_pipeline's difference search groups detections within 15 px of one
another and makes a group no wider than 60 px one detection: a fast
object's trail breaks into pieces. Both were fixed for Pan-STARRS1, where
60 px is a trail at about 1000"/h in 45 s. Measured on each set's first
frame, a trail at the fastest speed searched (pipeline_config's max_speed)
is 11 px long on one Las Cumbres set and 1,818 px on another, 138-219 px on
ZTF, 67-80 px on DECam. Changed: the widest group is the trail at
max_speed over the frame's exposure plus 2 FWHM, and the grouping radius 3
FWHM (a trail's pieces are a few FWHM apart); 15 and 60 px where the
exposure, the speed limit or the FWHM is not known.

Sets: the 11 Pan-STARRS1 sets of faint_completeness.jl, in
data/real/iasc; the 15 of telescope_test.jl, in data/real/telescopes. Each
set gets two injections of 100 synthetic asteroids: fast, 100 to 1000"/h,
seed 7000 plus the set's place; faint, 5 to 100"/h, seed 8000 plus the
place. On Pan-STARRS1, V 18.0 to 21.0 and 21.0 to 23.5 as in
trail_holdout.jl; on the others, V L - 3 to L - 1 and L - 2 to L + 0.5, L
the limit telescope_test.jl's seventh run measured. Each injected set goes
through analyze_set with its defaults (MPC code as in that run; F51 on
Pan-STARRS1) twice, with the fixed and the scaled grouping. A set
analyze_set marks unreliable, or whose injection fails, is left out.

Counted: synthetic asteroids found (injection_recovery), and tracklets
neither injected nor matched to a known object by analyze_set.

Expected, met if all hold, both injections summed over each instrument's
sets:
1. fast synthetic asteroids found, scaled, at least 0.98 times fixed; and
   more, Las Cumbres and DECam together, on the sets whose widest group
   passes 60 px on the first frame: ASAS_064437 (64 px), K2-25 (147),
   TIC118555069 (77), both TOI-3884 (about 1,830) and the three DECam
   sets (75-91);
2. faint synthetic asteroids found, scaled, at least 0.98 times fixed;
3. tracklets neither injected nor catalogued, scaled, at most 2 more than
   fixed.

Each set's counts are cached in data/real/cluster_scale/<instrument>.

Changed during the run, after the 11 Pan-STARRS1 sets and 4 of Las Cumbres,
with those results seen: the first TOI-3884 set had not finished in 3.7 h.
The trail test (run_pipeline, already in main) fitted a trail in time
growing as the fourth power of its length, and the fastest tracklets of
200 s exposures trail over 1,000 px. It now does the same fit in time
linear in the length (significances within 2%, the same decision on 12
synthetic cases). The comparison is between the two groupings with the
same trail test, so the 15 results kept stand; the rest run with the new
one.

Changed again, after Las Cumbres, with its results seen: the first ZTF set
had not been linked in over an hour. ZTF's speed limit set from the field
(near 20,000"/h) lets almost every pair of detections seed, and each
looked up the nearest detection by scanning the whole frame. The lookup now
reads a grid (the same tracklets on 43 random cases, 30-80 times faster).
ZTF and DECam run with it; DECam's first set ran before.

Result (all 26 sets kept): not met. Pan-STARRS1: fast 283 fixed, 280 scaled;
faint 400, 401; unknown 27, 27 (met). Las Cumbres: 140, 141; 264, 265; 87,
89 (met). ZTF: 509, 517; 229, 236; 41, 33 (met). DECam: 19, 22; 146, 150;
1,502, 3,920 (criterion 3 not met), all from 2023-03-18_z in the galactic
bulge, 1,489 to 3,907. 1b: on the sets past 60 px, 145 fixed and 148
scaled, the 3 more all on 2023-03-18_z. The grouping stays fixed.
The scaled grouping is run_pipeline at commit 7f08df2, reverted after it;
this script runs only there.
=#
using AsteroidPipeline, Printf, Random, Serialization, Statistics
const P = AsteroidPipeline

const INSTRUMENT = ARGS[1]
const ONLY = ARGS[2:end]
const PS1 = ["XY15_p01", "XY25_p10", "XY26_p01", "XY42_p11", "XY45_p01", "XY45_p10", "XY45_p11", "XY54_p10",
             "XY72_p01", "XY72_p11", "XY73_p01"]
const DATA = INSTRUMENT == "ps1" ? joinpath(@__DIR__, "..", "data", "real", "iasc") :
             joinpath(@__DIR__, "..", "data", "real", "telescopes", INSTRUMENT)
const RUN7 = joinpath(@__DIR__, "..", "data", "real", "telescope_test7", INSTRUMENT)
const CACHE = joinpath(@__DIR__, "..", "data", "real", "cluster_scale", INSTRUMENT)
const FIXED = Ref(false)

@eval P _cluster_scales(fwhm::Float64, max_speed::Float64, exptime::Float64) =
    Main.FIXED[] ? (_CLUSTER_RADIUS, _MAX_TRAIL_EXTENT) :
    invoke(_cluster_scales, Tuple{Any,Any,Any}, fwhm, max_speed, exptime)

fits_in(dir) = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(dir; join=true)))

function injections(name)
    INSTRUMENT == "ps1" && return ((18.0, 21.0), (21.0, 23.5), "F51")
    r = deserialize(joinpath(RUN7, name * ".jls"))
    L = r.limit
    return ((L - 3, L - 1), (L - 2, L + 0.5), r.code)
end

function measure(k, name, orbits)
    paths = fits_in(joinpath(DATA, name))
    fast, faint, code = injections(name)
    out = Dict{Symbol,Any}(:name => name, :code => code)
    for (kind, mags, speeds, seed) in ((:fast, fast, (100.0, 1000.0), 7000), (:faint, faint, (5.0, 100.0), 8000))
        src = mktempdir()
        injected, truth = inject_movers(paths, mkpath(joinpath(src, "injected")); n=100, mag_range=mags,
                                        speed_range=speeds, rng=Xoshiro(seed + k))
        for fixed in (true, false)
            work = mktempdir()
            FIXED[] = fixed
            r = analyze_set(injected; workdir=work, extract_to=work, observatory=code, mpcorb=orbits, name=name)
            r.reliable || return (name=name, failed="marked unreliable by analyze_set")
            rec = injection_recovery(r.candidates, truth)
            real = Set(rec.tracklet[rec.recovered])
            unknown = count(id -> !(id in real) && !haskey(r.known, id), unique(r.candidates.id))
            out[Symbol(kind, fixed ? "_fixed" : "_scaled")] = (found=count(rec.recovered), unknown=unknown)
            rm(work; recursive=true, force=true)
        end
        rm(src; recursive=true, force=true)
    end
    return (; out...)
end

sets = INSTRUMENT == "ps1" ? PS1 : sort(filter(d -> isdir(joinpath(DATA, d)), readdir(DATA)))
mkpath(CACHE)
orbits = nothing
measured = map(enumerate(sets)) do (k, name)
    cache = joinpath(CACHE, name * ".jls")
    isfile(cache) && return deserialize(cache)
    isempty(ONLY) || name in ONLY || return nothing
    global orbits
    orbits === nothing && (orbits = read_mpcorb(download_mpcorb()))
    result = try
        measure(k, name, orbits)
    catch e
        return (name=name, failed=first(sprint(showerror, e), 300))   # not cached: run again
    end
    serialize(cache, result)
    result
end
filter!(!isnothing, measured)
for r in measured
    haskey(r, :failed) && println(r.name, ": left out, ", r.failed)
end
kept = filter(r -> !haskey(r, :failed), measured)
println("\n$INSTRUMENT: $(length(kept)) of $(length(sets)) sets")
println("set                                    fast fixed scaled | faint fixed scaled | unknown fixed scaled")
for r in kept
    @printf("%-38s %10d %6d | %11d %6d | %13d %6d\n", r.name, r.fast_fixed.found, r.fast_scaled.found,
            r.faint_fixed.found, r.faint_scaled.found, r.fast_fixed.unknown + r.faint_fixed.unknown,
            r.fast_scaled.unknown + r.faint_scaled.unknown)
end
total(key, f) = sum(f(getproperty(r, key)) for r in kept; init=0)
ff, fs = total(:fast_fixed, x -> x.found), total(:fast_scaled, x -> x.found)
wf, ws = total(:faint_fixed, x -> x.found), total(:faint_scaled, x -> x.found)
uf = total(:fast_fixed, x -> x.unknown) + total(:faint_fixed, x -> x.unknown)
us = total(:fast_scaled, x -> x.unknown) + total(:faint_scaled, x -> x.unknown)
@printf("all %d %d | %d %d | %d %d\n", ff, fs, wf, ws, uf, us)
@printf("1. fast found scaled/fixed %.3f (at least 0.98): %s\n", fs / ff, fs >= 0.98ff ? "met" : "not met")
@printf("2. faint found scaled/fixed %.3f (at least 0.98): %s\n", ws / wf, ws >= 0.98wf ? "met" : "not met")
@printf("3. unknown %d scaled, %d fixed (at most %d): %s\n", us, uf, uf + 2, us <= uf + 2 ? "met" : "not met")
const WIDER = ["ASAS_064437_2252.1_fa03_2024-12-12_V", "K2-25_sq35_2024-12-06_rp", "TIC118555069_sq33_2024-12-08_ip",
               "TOI-3884_fa16_2024-12-12_rp", "TOI-3884_fa16_2024-12-14_rp", "2023-03-15_r_1492_ccd37",
               "2023-03-18_z_2709_ccd9", "2023-03-21_r_1492_ccd32"]
wider = filter(r -> r.name in WIDER, kept)
isempty(wider) || @printf("1b. fast found on the sets past 60 px: %d fixed, %d scaled (this instrument)\n",
                          sum(r.fast_fixed.found for r in wider), sum(r.fast_scaled.found for r in wider))
