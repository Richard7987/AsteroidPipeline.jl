#=
Where analyze_set loses fast synthetic asteroids, stage by stage:

    julia --project=. examples/trail_loss_budget.jl

Declared before running (2026-12-03), a diagnostic with nothing expected:
it says where fast objects are lost, before any change for them is chosen.

Sets: the 11 of faint_completeness.jl (data/real/iasc), the 12 kept aside
not touched. Each set: 100 synthetic asteroids, V 18.0 to 21.0 (bright, so
that what is lost is lost to trailing, not to depth), 100 to 1000"/h, seed
5000 plus the set's place in the list; analyze_set with its defaults.

For each synthetic asteroid and frame, on the frame's own grid, counted
among those that passed the stage before:
1. a detection of the difference image's search (detect_sources, before
   grouping) within its trail, as long as the trail plus 2 FWHM;
2. after grouping a trail's pieces (_merge_clusters), one within the
   linking radius of its mid-exposure position;
3. after the tests for detector-fixed peaks, bright light and dipoles,
   still one there;
and, per asteroid, frames passing stage 3 in at least analyze_set's
min_frames, and found (injection_recovery). Reported by speed, in bins of
100"/h, and by trail length in FWHM.

Changed after starting, before any result: XY14_p10 and XY73_p00, left out
of every faint run (no PSF measurable; marked unreliable), are not listed;
the first spent 30 minutes in inject_movers' PSF measurement. The seeds stay
5000 plus the place in the first list, 2 to 11 and 13.

Run again (2026-12-03, after the first run's first five sets were seen: of
the synthetic asteroids at 200–400″/h kept in 3 frames or more, 2 of 62
were found) with two stages more, per asteroid: found among run_pipeline's
tracklets (linked), before analyze_set's tests for Gaia stars and faint
candidates, whose warnings are kept. Same sets and seeds; counts cached in
data/real/trail_loss_budget2.

Result of the first run: found 91 of 1,100. By trail length, found 11 of
11 kept at under 1 FWHM, 70 of 87 at 1–2, 10 of 138 at 2–4 and none of
115 longer. The cause: pipeline_config's speed limit, about 210″/h; on
XY15_p01 alone, raising it to 1200″/h found 24 against 8, with 1 tracklet
not injected (25 in all); leaving out the flux-ratio test as well found
28 with 40 tracklets.

Run a third time (2026-12-04) after pipeline_config's speed limit came to
follow the field and the sequence (the field's shorter side crossed within
the shortest stretch of min_frames frames; about 1000″/h on these sets).
Same sets and seeds; cache data/real/trail_loss_budget3. Expected: found
at least 2.5 times the first run's 91; at 100–400″/h, at least 45% of
those injected.

Result of the third run: found 285 (3.1 times; met); at 100–400″/h, 206
of 378 (54%; met).

Run a fourth time (2026-12-04) with run_pipeline's trail test (a tracklet
that trails by 2 FWHM or more must fit that trail at least as well as a
point source), chosen after examples/faint_completeness.jl's run 10 found
6 fast tracklets neither injected nor catalogued. Same sets and seeds;
cache data/real/trail_loss_budget4. Expected: found at least 257 (0.9
times the third run's 285).

Result: found 284 (met); the one lost went 300–400″/h.

Each set's difference images and masks are saved (Float32) in
data/real/trail_cap for trying detection methods on later; counts are
cached in data/real/trail_loss_budget.
=#
using AsteroidPipeline, FITSIO, Printf, Random, Serialization, Statistics, TypedTables
const P = AsteroidPipeline

const SETS = ["XY15_p01", "XY25_p10", "XY26_p01", "XY42_p11", "XY45_p01", "XY45_p10",
              "XY45_p11", "XY54_p10", "XY72_p01", "XY72_p11", "XY73_p01"]
const DATA = joinpath(@__DIR__, "..", "data", "real", "iasc")
const CACHE = joinpath(@__DIR__, "..", "data", "real", "trail_loss_budget4")
const SAVED = joinpath(@__DIR__, "..", "data", "real", "trail_cap")
const RAW = Any[]        # (image, mask, detections) of each difference image's search
const MERGED = Any[]     # each frame's detections after grouping
const KEPT = Ref{Any}(nothing)
const LINKED = Ref{Any}(nothing)

@eval P function detect_sources(image::Matrix{Float64}; kw...)
    d = invoke(detect_sources, Tuple{AbstractMatrix{<:Real}}, image; kw...)
    haskey(kw, :aperture_radius) && haskey(kw, :min_sharpness) && push!(Main.RAW, (image=Float32.(image), mask=kw[:mask], detections=d))
    return d
end
@eval P function _merge_clusters(detections, radius::Float64, max_extent::Float64)
    d = invoke(_merge_clusters, Tuple{Any,Real,Real}, detections, radius, max_extent)
    push!(Main.MERGED, d)
    return d
end
@eval P function run_pipeline(fits_paths::Vector{String}; kw...)
    t = invoke(run_pipeline, Tuple{AbstractVector{<:AbstractString}}, fits_paths; kw...)
    Main.LINKED[] === nothing && (Main.LINKED[] = t)
    return t
end
@eval P function _to_common_grid(detections_per_frame::Vector, wcs_per_frame::Vector)
    Main.KEPT[] === nothing && (Main.KEPT[] = (detections=deepcopy(detections_per_frame), wcs=copy(wcs_per_frame)))
    return invoke(_to_common_grid, Tuple{Any,Any}, detections_per_frame, wcs_per_frame)
end

near(dets, x, y, r) = any(d -> hypot(d.xcen - x, d.ycen - y) <= r, dets)

function measure(k, name, orbits)
    paths = sort(filter(f -> endswith(lowercase(f), ".fits"), readdir(joinpath(DATA, name); join=true)))
    work = mktempdir()
    injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(18.0, 21.0),
                                    speed_range=(100.0, 1000.0), rng=Xoshiro(5000 + k + (k == 11) + 1))
    empty!(RAW); empty!(MERGED); KEPT[] = nothing; LINKED[] = nothing
    r = analyze_set(injected; workdir=work, extract_to=work, observatory="F51", mpcorb=orbits, name=name)
    r.reliable || return (name=name, failed="marked unreliable by analyze_set")
    n = length(paths)
    length(RAW) == n && length(MERGED) == n && KEPT[] !== nothing || return (name=name, failed="stages not captured: $(length(RAW)) searches, $(length(MERGED)) groupings")
    wcs = KEPT[].wcs
    scale = P._pixel_scale_arcsec(wcs[1], size(RAW[1].image))
    first_image = FITS(f -> permutedims(Float64.(read(f[1]))), paths[1], "r")
    fwhm = P._measure_fwhm(first_image, fill_value_mask(first_image))
    link = 2.0 / scale
    need = max(3, cld(n, 2))
    pixels = [Tuple(P.world_to_pix(wcs[p.frame], [p.ra, p.dec])) for p in truth]
    isfile(joinpath(SAVED, name * ".jls")) || serialize(joinpath(mkpath(SAVED), name * ".jls"),
              (images=[c.image for c in RAW], masks=[c.mask for c in RAW], truth=truth, pixels=pixels, fwhm=fwhm, scale=scale))
    exptime = FITS(f -> Float64(read_header(f[1])["EXPTIME"]), paths[1], "r")
    found = injection_recovery(r.candidates, truth)
    linked = injection_recovery(LINKED[], truth)
    rows = map(sort(unique(truth.object))) do obj
        t = filter(x -> x.object == obj, collect(truth))
        trail = t[1].speed * exptime / 3600 / scale                  # pixels
        stages = map(t) do p
            x, y = P.world_to_pix(wcs[p.frame], [p.ra, p.dec])
            (near(RAW[p.frame].detections, x, y, trail / 2 + 2fwhm), near(MERGED[p.frame], x, y, link),
             near(KEPT[].detections[p.frame], x, y, link))
        end
        s1 = count(s -> s[1], stages)
        s2 = count(s -> s[1] && s[2], stages)
        s3 = count(s -> all(s), stages)
        (speed=t[1].speed, mag=t[1].mag, trail_fwhm=trail / fwhm, frames=length(t), detected=s1, grouped=s2, kept=s3,
         linked=linked.recovered[findfirst(==(obj), linked.object)], found=found.recovered[findfirst(==(obj), found.object)])
    end
    @printf("%s: fwhm %.1f px, link %.1f px, found %d of %d\n", name, fwhm, link, count(r -> r.found, rows), length(rows))
    flush(stdout)
    return (name=name, min_frames=need, rows=rows, warnings=r.warnings)
end

mkpath(CACHE)
orbits = read_mpcorb(download_mpcorb())
measured = map(enumerate(SETS)) do (k, name)
    cache = joinpath(CACHE, name * ".jls")
    isfile(cache) && return deserialize(cache)
    result = try
        measure(k, name, orbits)
    catch e
        return (name=name, failed=first(sprint(showerror, e), 300))   # not cached: run again
    end
    serialize(cache, result)
    result
end
for r in measured
    haskey(r, :failed) && println(r.name, ": left out, ", r.failed)
end
kept = filter(r -> !haskey(r, :failed), measured)
rows = [merge(x, (need=r.min_frames,)) for r in kept for x in r.rows]

function table(label, key, edges)
    println("\n", label, "          all  detected  grouped  kept  linked  found")
    for (lo, hi) in zip(edges[1:end-1], edges[2:end])
        sel = filter(x -> lo <= key(x) < hi, rows)
        isempty(sel) && continue
        @printf("%6.0f-%-6.0f  %5d  %8d  %7d  %4d  %6d  %5d\n", lo, hi, length(sel),
                count(x -> x.detected >= x.need, sel), count(x -> x.grouped >= x.need, sel),
                count(x -> x.kept >= x.need, sel), count(x -> x.linked, sel), count(x -> x.found, sel))
    end
end
println("Synthetic asteroids, counted where at least min_frames frames pass each stage")
table("speed \"/h", x -> x.speed, 100:100:1000)
table("trail/FWHM", x -> x.trail_fwhm, [0, 1, 2, 4, 8, 16, 32])
println("\nanalyze_set's warnings on candidates left out")
for r in kept, w in r.warnings
    occursin("left out", w) && println(r.name, ": ", w)
end
