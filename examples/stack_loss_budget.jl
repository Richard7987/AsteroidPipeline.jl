#=
Where stack_search loses faint asteroids, stage by stage, on the campaign
sets of the faint validation (docs/src/validation/faint.md):

    julia --project=. examples/stack_loss_budget.jl

A diagnostic: it decides what B3 of the plan changes, and changes nothing.

Declared before running (2026-12-01):

Sets and injection. The 13 sets of faint_completeness.jl, with its
injection (100 synthetic asteroids, V 21.0-23.5, 5-100"/h, seed 1000 plus
the set's place in its list); those analyze_set marks unreliable or whose
injection fails are left out, as there (11 kept in its fourth run).

Inputs. analyze_set with its defaults (F51, the MPC's orbits) on each
injected set; the frames, fits and epochs it hands its stacked search are
kept, with the tracklets its frame-by-frame search found. stack_search is
run on them as analyze_set runs it, and its own first steps are repeated
outside it (differences, matched-filter maps, masks, offsets, the motions
searched) to follow each synthetic asteroid through them.

Stages, for each synthetic asteroid on every frame, in this order, each
counted among those that passed the one before:
 1. its motion over the sequence is within what stack_search searches;
 2. its track is clear of masked pixels and edges (3 FWHM), as required;
 3. seeded: a peak of 3 sigma or more within 1.5 px of it in the first map;
 4. and in the last map;
 5. its score along its true track (the faintest frame's map value within
    a pixel, times sqrt N) reaches the set's threshold;
 6. stack_search found it (injection_recovery).
Apart from the chain: how many reach the threshold at stage 5 whatever
stages 3-4 gave (what the same score would find from every start and
motion), and how many reach it with the sum of the frames' values over
sqrt N in place of the faintest frame's (no threshold was measured for
that score: indicative only). Each, by 0.25 mag and overall, and among the
synthetic asteroids the frame-by-frame search did not find.

Each set's measurements are cached in data/real/stack_loss_budget.

Measured on stack_search as it was (2026-12-01): the clearance in stage 2 is
3 FWHM, as there; stack_search now keeps 1.27 FWHM clear (faint.md, fifth
and sixth runs), so stage 6 of a run without the cache counts what it finds now.

Run again with stack_search as it is now (2026-12-02): stage 2 keeps the
track 3 sigma of the PSF (1.27 FWHM) clear, as stack_search does, and each
synthetic asteroid's values on every frame are kept for the score of B3's
next step. Same sets, seeds and settings; a diagnostic, with nothing
expected but that the stages after the clearance now lose more than they
did. Cache data/real/stack_loss_budget2.
=#
using AsteroidPipeline, FITSIO, Printf, Random, Serialization, Statistics, TypedTables, WCS
const P = AsteroidPipeline

const SETS = ["XY14_p10", "XY15_p01", "XY25_p10", "XY26_p01", "XY42_p11", "XY45_p01", "XY45_p10",
              "XY45_p11", "XY54_p10", "XY72_p01", "XY72_p11", "XY73_p00", "XY73_p01"]
const DATA = joinpath(@__DIR__, "..", "data", "real", "iasc")
const CACHE = joinpath(@__DIR__, "..", "data", "real", "stack_loss_budget2")
const EDGES = 21.0:0.25:23.5
const CAPTURED = Ref{Any}(nothing)

# analyze_set's stacked search, keeping what it is given instead of searching
@eval P function _stacked_tracklets(paths, wcss, epochs, found, radius, max_negative)
    Main.CAPTURED[] = (paths=collect(paths), wcss=collect(wcss), epochs=collect(epochs), found=found,
                       max_negative=max_negative)
    return Table(id=eltype(found.id)[], frame=eltype(found.frame)[], x=eltype(found.x)[], y=eltype(found.y)[],
                 ra=Float64[], dec=Float64[], epoch=Float64[])
end

near_peak(peaks, x, y) = any(p -> hypot(p[1] - x, p[2] - y) <= 1.5, peaks)

function measure(k, name, orbits)
    paths = sort(filter(f -> endswith(lowercase(f), ".fits"), readdir(joinpath(DATA, name); join=true)))
    work = mktempdir()
    injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(21.0, 23.5),
                                    speed_range=(5.0, 100.0), rng=Xoshiro(1000 + k))
    CAPTURED[] = nothing
    r = analyze_set(injected; workdir=work, extract_to=work, observatory="F51", mpcorb=orbits, name=name)
    r.reliable || return (name=name, failed="marked unreliable by analyze_set")
    c = CAPTURED[]
    c === nothing && return (name=name, failed="no stacked search")
    images = [FITS(f -> permutedims(Float64.(read(f[1]))), p, "r") for p in c.paths]
    masks = [fill_value_mask(img) for img in images]
    wcss, epochs, n = c.wcss, c.epochs, length(images)
    found = stack_search(images, wcss, epochs; masks, max_negative=c.max_negative)

    differences, dmasks = stack_difference(images, wcss; masks)
    fwhm = median(P._source_radius(img, m, 5.0) for (img, m) in zip(images, masks))
    maps = [P._matched_filter(d, m, fwhm) for (d, m) in zip(differences, dmasks)]
    dmasks = P._mask_detector_fixed(maps, dmasks, fwhm, 3.0, epochs)
    n1, n2 = size(images[1])
    centre = [n2 / 2, n1 / 2]
    sky = pix_to_world(wcss[1], centre)
    offsets = [Tuple(round.(Int, world_to_pix(w, sky) .- centre)) for w in wcss]
    span = maximum(epochs) - minimum(epochs)
    τ = (epochs .- mean(epochs)) ./ span
    dmin, dmax = 2fwhm, 100.0 * span * 24 / P._pixel_scale_arcsec(wcss[1], size(images[1]))
    first_peaks = [(x - offsets[1][1], y - offsets[1][2]) for (x, y) in P._local_peaks(maps[1], dmasks[1], 3.0)]
    last_peaks = [(x - offsets[n][1], y - offsets[n][2]) for (x, y) in P._local_peaks(maps[n], dmasks[n], 3.0)]

    rec_stack = injection_recovery(found.tracklets, truth)
    rec_frame = injection_recovery(c.found, truth)
    rows = map(eachindex(rec_stack.object)) do i
        obj = rec_stack.object[i]
        t = filter(p -> p.object == obj, collect(truth))
        at = [findfirst(p -> abs(p.epoch - e) < 1e-5, t) for e in epochs]
        base = (mag=rec_stack.mag[i], frame_found=rec_frame.recovered[i], stack_found=rec_stack.recovered[i])
        any(isnothing, at) && return merge(base, (on_frames=false, motion=false, clear=false, seed_first=false,
                                                  seed_last=false, values=Float32[], min_score=NaN, sum_score=NaN))
        # true position on frame 1's grid, each frame
        grid = [world_to_pix(wcss[f], [t[at[f]].ra, t[at[f]].dec]) .- offsets[f] for f in 1:n]
        dx, dy = (grid[n] .- grid[1]) ./ (τ[n] - τ[1])
        track = (x=grid[1][1] - dx * τ[1], y=grid[1][2] - dy * τ[1], dx=dx, dy=dy, score=0.0)
        values = [P._best_near(maps[f], dmasks[f], P._track_pixel(track, f, offsets, τ)...) for f in 1:n]
        merge(base, (on_frames=true, motion=dmin <= hypot(dx, dy) <= dmax,
                     clear=all(f -> P._clear_at(dmasks[f], P._track_pixel(track, f, offsets, τ)..., ceil(Int, 3fwhm / (2sqrt(2log(2))))), 1:n), values=values,
                     seed_first=near_peak(first_peaks, grid[1]...), seed_last=near_peak(last_peaks, grid[n]...),
                     min_score=minimum(values) * sqrt(n), sum_score=sum(values) / sqrt(n)))
    end
    @printf("%s: threshold %.1f, FWHM %.2f px, %d frames; stack_search found %d\n", name, found.threshold, fwhm, n,
            count(rec_stack.recovered))
    flush(stdout)
    return (name=name, threshold=found.threshold, rows=rows)
end

function table(label, rows)
    stages = [("on every frame", r -> r.on_frames), ("motion searched", r -> r.motion), ("track clear", r -> r.clear),
              ("seed, first frame", r -> r.seed_first), ("seed, last frame", r -> r.seed_last),
              ("score >= threshold", r -> r.min_score >= r.threshold), ("found", r -> r.stack_found)]
    println("\n", label, " (", length(rows), ")")
    @printf("%-20s", "V")
    for lo in EDGES[1:end-1]; @printf("%7.2f", lo); end
    println("    all")
    alive = trues(length(rows))
    for (name, f) in stages
        alive .&= f.(rows)
        @printf("%-20s", name)
        for lo in EDGES[1:end-1]
            @printf("%7d", count(alive .& [lo <= r.mag < lo + 0.25 for r in rows]))
        end
        @printf("%7d\n", count(alive))
    end
    for (name, f) in [("min score, any seed", r -> r.on_frames && r.motion && r.clear && r.min_score >= r.threshold),
                      ("sum score, any seed", r -> r.on_frames && r.motion && r.clear && r.sum_score >= r.threshold)]
        ok = f.(rows)
        @printf("%-20s", name)
        for lo in EDGES[1:end-1]
            @printf("%7d", count(ok .& [lo <= r.mag < lo + 0.25 for r in rows]))
        end
        @printf("%7d\n", count(ok))
    end
end

mkpath(CACHE)
orbits = read_mpcorb(download_mpcorb())
measured = map(enumerate(SETS)) do (k, name)
    cache = joinpath(CACHE, name * ".jls")
    isfile(cache) && return deserialize(cache)
    result = try
        measure(k, name, orbits)
    catch e
        return (name=name, failed=first(sprint(showerror, e), 200))   # not cached: run again
    end
    serialize(cache, result)
    result
end
for r in measured
    haskey(r, :failed) && println(r.name, ": left out, ", r.failed)
end
kept = filter(r -> !haskey(r, :failed), measured)
rows = [merge(row, (threshold=r.threshold,)) for r in kept for row in r.rows]
table("All synthetic asteroids", rows)
table("Not found frame by frame", filter(r -> !r.frame_found, rows))
