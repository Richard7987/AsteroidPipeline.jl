#=
stack_search against KBMOD on the same difference images: the four
Pan-STARRS1 fields of the stacking validation (docs/src/validation/stacking.md).

    julia --project=. examples/stacking_kbmod.jl prepare <dir>
    <KBMOD's python> examples/kbmod_search.py <dir>
    julia --project=. examples/stacking_kbmod.jl score <dir>

Declared before running (2026-11-29):

Sets and injection. XY54_p10, XY72_p01, XY45_p01 and XY26_p01, 80
synthetic asteroids each (V 21-24, 5-100"/h), seeds 101, 201, 202 and 203
in that order, with inject_movers as it is now.

Inputs, the same for both. analyze_set is run with its defaults on each
injected set, and the frames, astrometric fits and epochs it hands to its
stacked search are kept. stack_search is run on them as analyze_set runs
it. KBMOD is given stack_difference's normalized differences of the same
frames (variance 1), each moved onto the first frame's pixel grid by the
whole-pixel offset stack_difference aligns it by, its masked pixels as
NaN, a Gaussian PSF of each frame's FWHM, and the frames' epochs.

KBMOD. dirac-institute/kbmod, commit 60b8c82 (2026-11-02), built without
CUDA and searched on the CPU with its SearchRunner. Its configuration's
defaults are kept (likelihood at least 10, sigma-G filter, clustering)
but for two: num_obs, the fewest frames a result must be in, is the number
of frames (its default, 10, is more than these sets have), as stack_search
requires every frame; and cpu_only. Its trajectories (KBMODV1Search) cover
what stack_search searches: speeds from twice the FWHM over the sequence
to 100"/h, every direction, in steps that place the end of two neighbouring
trajectories at most half a FWHM apart over the sequence.

Measured on each set and over the four: synthetic asteroids found
(injection_recovery, as for every other validation), results not matched
to a synthetic asteroid, and each search's time. A KBMOD result is a
tracklet of one point per frame, where its trajectory puts the object.

Changed after the first run (2026-11-30), before any result: on XY26_p01
KBMOD's search ran 13 h and then held its 8 results a pixel for 5.9
million pixels at the 5 GB memory cap for 6 h without finishing. It was
stopped, and each set is now searched in 32 strips of starting rows over
the whole images (its x_pixel_bounds and y_pixel_bounds), their results
put together. A trajectory found from two strips may be counted twice.

Run again at version 1.8.0 (2026-12-09), unchanged: since the run reported,
the search's defaults changed (the speed searched is set by the field and the
sequence, with a test of the trail a fast tracklet must leave; the stacked
search scores a track near a mask on the other frames, and its threshold is
measured on the scrambled tracks that pass its tests), and the FWHM is
measured with Gaussian-weighted moments (2026-11-28). The expectations are
not changed.
Only prepare was run again, and stack_search scored on its inputs; KBMOD
was not (52 h). Result: stack_search 101 found, 14 other, 55 s.
=#
using AsteroidPipeline, FITSIO, JSON, Printf, Random, Serialization, Statistics, TypedTables, WCS
const P = AsteroidPipeline

const SETS = [("XY54_p10", 101), ("XY72_p01", 201), ("XY45_p01", 202), ("XY26_p01", 203)]
const DATA = joinpath(@__DIR__, "..", "data", "real", "iasc")
const CAPTURED = Ref{Any}(nothing)

# analyze_set's stacked search, keeping what it is given instead of searching
@eval P function _stacked_tracklets(paths, wcss, epochs, found, radius, max_negative)
    Main.CAPTURED[] = (images=[FITS(f -> permutedims(Float64.(read(f[1]))), p, "r") for p in paths],
                       wcss=collect(wcss), epochs=collect(epochs), max_negative=max_negative)
    return Table(id=eltype(found.id)[], frame=eltype(found.frame)[], x=eltype(found.x)[], y=eltype(found.y)[],
                 ra=Float64[], dec=Float64[], epoch=Float64[])
end

function prepare(dir)
    orbits = read_mpcorb(download_mpcorb())
    for (name, seed) in SETS
        out = mkpath(joinpath(dir, name))
        work = mktempdir()
        paths = sort(filter(f -> endswith(lowercase(f), ".fits"), readdir(joinpath(DATA, name); join=true)))
        injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=80, mag_range=(21.0, 24.0),
                                        speed_range=(5.0, 100.0), rng=Xoshiro(seed))
        CAPTURED[] = nothing
        analyze_set(injected; workdir=work, extract_to=work, observatory="F51", mpcorb=orbits, name=name)
        c = CAPTURED[]
        c === nothing && error("$name: analyze_set did not reach its stacked search")
        masks = [fill_value_mask(img) for img in c.images]
        t = @elapsed found = stack_search(c.images, c.wcss, c.epochs; masks, max_negative=c.max_negative).tracklets
        diffs, dmasks = stack_difference(c.images, c.wcss; masks)
        n1, n2 = size(c.images[1])
        centre = [n2 / 2, n1 / 2]
        sky = pix_to_world(c.wcss[1], centre)
        shifts = [round.(Int, world_to_pix(w, sky) .- centre) for w in c.wcss]
        sci = fill(NaN32, n1, n2, length(diffs))
        for (k, (d, m)) in enumerate(zip(diffs, dmasks))
            dx, dy = shifts[k]
            for j in 1:n2, i in 1:n1
                ii, jj = i + dy, j + dx
                (1 <= ii <= size(d, 1) && 1 <= jj <= size(d, 2) && !m[ii, jj] && isfinite(d[ii, jj])) || continue
                sci[i, j, k] = d[ii, jj]
            end
        end
        FITS(joinpath(out, "sci.fits"), "w") do f
            write(f, permutedims(sci, (2, 1, 3)))
        end
        fwhm = [P._measure_fwhm(img, m) for (img, m) in zip(c.images, masks)]
        hours = (maximum(c.epochs) - minimum(c.epochs)) * 24
        scale = P._pixel_scale_arcsec(c.wcss[1], (n1, n2))
        write(joinpath(out, "meta.json"), JSON.json(Dict("mjd" => c.epochs .- 2400000.5, "fwhm" => fwhm,
              "min_speed" => 2 * median(fwhm) / hours * 24, "max_speed" => 100 / scale * 24,
              "hours" => hours)))
        for w in c.wcss, p in ([1.0, 1.0], [n2 / 2, n1 / 2], [Float64(n2), Float64(n1)])
            maximum(abs, pix_to_world(only(WCS.from_header(WCS.to_header(w))), p) .- pix_to_world(w, p)) < 1e-8 ||
                error("$name: the WCS does not survive its header")
        end
        serialize(joinpath(out, "inputs.jls"), (truth=truth, wcss=WCS.to_header.(c.wcss),   # wcslib pointers do not serialize
                                                epochs=c.epochs, shifts=shifts,
                                                stack_search=found, stack_seconds=t))
        @printf("%s: stack_search %d tracklets in %.0f s; FWHM %.2f px, %.0f min\n", name, length(unique(found.id)), t,
                median(fwhm), hours * 60)
        flush(stdout)
    end
end

function score(dir)
    totals = zeros(Int, 4)
    for (name, _) in SETS
        inp = deserialize(joinpath(dir, name, "inputs.jls"))
        wcss = [only(WCS.from_header(h)) for h in inp.wcss]
        k = JSON.parsefile(joinpath(dir, name, "kbmod.json"))
        rows = (id=Int[], frame=Int[], ra=Float64[], dec=Float64[], epoch=Float64[])
        for (id, r) in enumerate(k["results"]), (f, e) in enumerate(inp.epochs)
            dt = e - inp.epochs[1]
            x = r["x"] + r["vx"] * dt + 1 + inp.shifts[f][1]       # KBMOD's pixels from 0, on the first frame's grid
            y = r["y"] + r["vy"] * dt + 1 + inp.shifts[f][2]
            ra, dec = pix_to_world(wcss[f], [x, y])
            push!(rows.id, id); push!(rows.frame, f); push!(rows.ra, ra); push!(rows.dec, dec); push!(rows.epoch, e)
        end
        kb = Table(rows)
        rec_s = injection_recovery(inp.stack_search, inp.truth)
        rec_k = injection_recovery(kb, inp.truth)
        other(rec, t) = length(setdiff(Set(t.id), Set(rec.tracklet[rec.recovered])))
        n = (count(rec_s.recovered), other(rec_s, inp.stack_search), count(rec_k.recovered), other(rec_k, kb))
        totals .+= n
        @printf("%s: stack_search %d found, %d other, %.0f s | KBMOD %d found, %d other, %.0f s (%d trajectories)\n",
                name, n[1], n[2], inp.stack_seconds, n[3], n[4], k["seconds"], k["trajectories"])
    end
    @printf("all: stack_search %d found, %d other | KBMOD %d found, %d other\n", totals...)
end

length(ARGS) == 2 && ARGS[1] in ("prepare", "score") || error("usage: stacking_kbmod.jl prepare|score <dir>")
ARGS[1] == "prepare" ? prepare(abspath(ARGS[2])) : score(abspath(ARGS[2]))
