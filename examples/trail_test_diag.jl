#=
Why the trail test lets DECam's z set in the galactic bulge through
(telescope_test.jl, ninth run): records, for every tracklet the test sees,
its speed and how significantly a trail and a point source fit its light.
The test's decision is not changed.

    julia --project=. examples/trail_test_diag.jl inject <set folder> <out.csv>
    julia --project=. examples/trail_test_diag.jl plain <set folder> <out.csv> <MPC code>

inject: 60 synthetic asteroids, V 18-21, 200-1000"/h, seed 4242, searched
with pipeline_config at Pan-STARRS1's scale; plain: analyze_set as it is.
Written after the ninth run, to look for a margin; no expectation declared.
Result (2026-12-12): on XY54_p10, 17 of 60 found, all tested, trail over
point 1.21-2.37, median 1.71; on the z set, 20,186 tested and passed, median
1.26, a quarter above 1.66. They overlap: no margin separates them.
Columns: speed (px/day), tested, trail and point significance, trail
length (px), injected.
=#
using AsteroidPipeline, FITSIO, Dates, Random, Statistics, Printf, WCS
const P = AsteroidPipeline
const REC = Any[]
@eval P function _trail_consistent(tracklet, timestamps, first_wcs, trail; min_length::Real=2.0, max_untrailed_speed::Real=Inf)
    ts = [timestamps[p.frame] for p in tracklet]
    _, vx = _linfit(ts, [p.x for p in tracklet])
    _, vy = _linfit(ts, [p.y for p in tracklet])
    lengths = [hypot(vx, vy) * trail.exptimes[p.frame] / 86400 for p in tracklet]
    sky0 = pix_to_world(first_wcs, [tracklet[1].x, tracklet[1].y])
    if median(lengths) < min_length * trail.fwhm
        push!(Main.REC, (speed=hypot(vx, vy), tested=false, st=NaN, sp=NaN, frame=tracklet[1].frame, ra=sky0[1], dec=sky0[2], len=median(lengths)))
        return hypot(vx, vy) <= max_untrailed_speed
    end
    σ = trail.fwhm / (2 * sqrt(2 * log(2)))
    point = zeros(2); trailed = zeros(2)
    for (p, len) in zip(tracklet, lengths)
        k = p.frame
        w = trail.wcss[k]
        sky = pix_to_world(first_wcs, [p.x p.x + vx / 1000; p.y p.y + vy / 1000])
        own = world_to_pix(w, sky)
        x, y = own[1, 1], own[2, 1]
        u = (own[:, 2] .- own[:, 1]) ./ hypot(own[1, 2] - own[1, 1], own[2, 2] - own[2, 1])
        point .+= only(_line_fits(trail.differences[k], trail.masks[k], x, y, u, 0.0, σ))
        trailed .+= argmax(f -> _significance(f...), _line_fits(trail.differences[k], trail.masks[k], x, y, u, len, σ))
    end
    push!(Main.REC, (speed=hypot(vx, vy), tested=true, st=_significance(trailed...), sp=_significance(point...),
                     frame=tracklet[1].frame, ra=sky0[1], dec=sky0[2], len=median(lengths)))
    return _significance(trailed...) >= _significance(point...)
end

hdr(p) = (F = FITS(p); d = Dict{String,Any}(); for i in 1:length(F), (k, v) in pairs(read_header(F[i])); haskey(d, k) || (d[k] = v); end;
          for (k, v) in pairs(read_header(F[length(F)])); occursin("NAXIS", k) && (d[k] = v); end; close(F); d)

mode, dir, out = ARGS[1], ARGS[2], ARGS[3]
paths = sort(filter(f -> occursin(r"\.fits?(\.fz)?$", f), readdir(dir; join=true)))
truth = nothing
if mode == "inject"
    injected, truth = inject_movers(paths, mktempdir(); n=60, mag_range=(18.0, 21.0),
                                    speed_range=(200.0, 1000.0), rng=Xoshiro(4242))
    h = [hdr(p) for p in injected]
    ps = 0.2563
    sz = (h[1]["NAXIS2"], h[1]["NAXIS1"])
    ep = [h_["MJD-OBS"] + 2400000.5 + h_["EXPTIME"] / 2 / 86400 for h_ in h]
    cfg = pipeline_config(ps; n_frames=length(paths), image_size=sz, epochs=ep)
    c = run_pipeline(injected; cfg...)
    rec = injection_recovery(c, truth)
    println("recovered ", count(rec.recovered), " of ", length(rec.object))
else
    analyze_set(paths; workdir=(w = mktempdir()), extract_to=w, observatory=ARGS[4], name=basename(dir))
end
open(out, "w") do io
    println(io, "speed_arcsec_h,tested,st,sp,len_px,injected")
    for r in REC
        inj = truth === nothing ? false : any(t -> t.frame == r.frame && P._angular_distance_arcsec(r.ra, r.dec, t.ra, t.dec) < 2.0, truth)
        @printf(io, "%.1f,%s,%.3f,%.3f,%.2f,%s\n", r.speed, r.tested, r.st, r.sp, r.len, inj)
    end
end
println(length(REC), " tracklets recorded")
