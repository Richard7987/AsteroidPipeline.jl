#=
A look at unidentified tracklets in the frames, for the ones digest2 scored
65 or more at version 1.8.0 (docs/src/validation/digest2.md: XY04_p11,
XY05_p01, XY55_p11):

    julia --project=. examples/candidate_review.jl <out dir> <digest2> <set .zip or folder> ...

Declared before running, 2026-12-22. analyze_set with its defaults, F51,
the MPC's orbits and Isolated Tracklet File downloaded today (so an object
designated since October is identified), and digest2. For every
unidentified tracklet: its scores, its points' signal-to-noise, and a PNG
of each point's stamps (tracklet_stamps: the normalized difference above,
the frame below; 21 × 21 px at 3 px per FWHM, scaled up 8 times), and of
the mean of the frames along its motion. Judged real only if a source of
the stars' width is seen at every point, moving with the tracklet, in the
difference and in the frame; otherwise false (noise, a star's residual, an
artefact), with the reason.

Run with digest2 0.19 (1.0.0, used at 1.8.0, was not at hand); its scores
only mark the tracklets. The first run stopped on printing the nearby check
(a script error, nothing judged yet) and was run again.

Results (2026-12-22): the same three tracklets (NEO 100, 99, 70), none in
the ITF nor identified; none real. XY04_p11: on a detector column beside a
saturated star's bleed. XY05_p01: two points on stars (S/N 2.5, 0.5), the
third in a cell gap. XY55_p11: no source at any point (S/N 0.3-3.9).
=#
using AsteroidPipeline, FITSIO, Printf, Statistics, TypedTables
const P = AsteroidPipeline

length(ARGS) >= 3 || error("usage: candidate_review.jl <out dir> <digest2> <set> ...")
out = mkpath(ARGS[1])
digest2 = ARGS[2]
orbits = read_mpcorb(download_mpcorb())
itf = download_itf()

function png(path, m)
    lo, hi = quantile(vec(m), 0.01), quantile(vec(m), 0.995)
    g = clamp.(round.(Int, 255 .* (m .- lo) ./ max(hi - lo, eps())), 0, 255)
    pgm = path * ".pgm"
    open(pgm, "w") do io
        write(io, "P2\n$(size(g, 2)) $(size(g, 1))\n255\n")
        for i in axes(g, 1)
            println(io, join(g[i, :], ' '))
        end
    end
    run(`magick $pgm -filter point -resize 800% $path`)
    rm(pgm)
end

for source in ARGS[3:end]
    work = mktempdir()
    r = analyze_set(abspath(source); workdir=work, extract_to=work, observatory="F51", mpcorb=orbits, itf, digest2)
    name = r.name
    println("\n", name, ": ", length(r.known), " identified, ", length(r.unknown_ids), " unidentified, limit ", round(r.limiting_mag; digits=2))
    used = r.frames_used
    pos = Dict(u => j for (j, u) in enumerate(used))
    frames = [plain_frame(p; outdir=mkpath(joinpath(work, "plainframes"))) for p in r.paths[used]]
    images = [FITS(f -> permutedims(Float64.(read(f[1]))), p) for p in frames]
    wcs = r.wcs[used]
    for id in r.unknown_ids
        pts = sort(filter(c -> c.id == id, collect(r.candidates)); by=c -> c.epoch)
        s = get(r.digest2, id, nothing)
        a, b = first(pts), last(pts)
        rate = P._angular_distance_arcsec(a.ra, a.dec, b.ra, b.dec) / ((b.epoch - a.epoch) * 24)
        @printf("  %d: %d points, %.1f\"/h, %s, V %s, S/N %s, NEO %s\n", id, length(pts), rate,
                id in r.stacked ? "stacked" : "frame by frame",
                join([@sprintf("%.2f", c.mag) for c in pts], " "), join([@sprintf("%.1f", 1.0857 / c.mag_err) for c in pts], " "),
                s === nothing ? "-" : @sprintf("%.0f (Int %.0f)", s.neo_score, s.int_score))
        haskey(r.itf, id) && println("     in the ITF: ", join(unique(m.trksub for m in r.itf[id]), ", "))
        haskey(r.nearby, id) && println("     nearby check: ", r.nearby[id].verdict, " ", join(unique(m.name for m in r.nearby[id].objects), ", "))
        st = tracklet_stamps(images, wcs, Table(frame=[pos[c.frame] for c in pts], x=[c.x for c in pts], y=[c.y for c in pts]))
        panel = hcat([vcat(st[:, :, 1, k], fill(NaN, 1, 21), st[:, :, 2, k]) for k in axes(st, 4)]...)
        panel[isnan.(panel)] .= median(filter(isfinite, panel))
        png(joinpath(out, "$(name)_$(id).png"), panel)
        mean_along = mean(st[:, :, 2, k] for k in axes(st, 4))
        png(joinpath(out, "$(name)_$(id)_mean.png"), mean_along)
    end
end
