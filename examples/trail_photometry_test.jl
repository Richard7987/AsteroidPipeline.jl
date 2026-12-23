#=
Whether counting back the light a moving object trails out of the
photometric aperture takes out the magnitude bias that grows with the rate:

    julia --project=. examples/trail_photometry_test.jl run <group> [set ...]
    julia --project=. examples/trail_photometry_test.jl report

Declared before running, 2026-12-22.

Why. On the training sets of examples/measurement_residuals.jl, synthetic
asteroids with signal-to-noise 10 or more were measured fainter the faster
they moved: by the fastest quarter of rates +0.04 mag on Pan-STARRS1, +0.07
on Las Cumbres, +0.11 on DECam, against about 0 for the slowest. The
aperture is 5 px, near one FWHM on these cameras, and a trail leaves it;
a real asteroid's trail leaves it the same way. _measure_candidates now
divides each point's flux by the share of a point source's light in the
aperture that a trail keeps: a Gaussian of the frame's FWHM, smeared along
the tracklet's motion (a line through its points) over the exposure.

Sets. The test groups of examples/cnn_dataset.jl, not looked at for this:
test-ps1, test-ztf, test-lco, and test-decam's two sparse sets (its bulge
sets are left out: the production search runs for hours there and found 0
to 4 synthetic asteroids). Each with cnn_dataset.jl's 100 synthetic
asteroids (same limit, seeds and time order; checked to be the same).

Per set. analyze_set on the injected frames. For every tracklet matched to
an injected asteroid, its points measured twice by _measure_candidates on
the same frames, joint astrometric fit and stars: with the trail counted
back and without (_TRAIL_CORRECTED). Measured minus true magnitude, the
signal-to-noise (from the uncorrected mag_err), and the rate in FWHM per
hour.

Expected, by instrument, on points with signal-to-noise 10 or more, the
rates cut in quarters on that instrument's points:
1. where without the correction the fastest quarter's median error exceeds
   the slowest's by more than 0.03 mag, with it the two differ by at most
   0.02;
2. the median error of all of them no farther from 0 with the correction
   than without by more than 0.005;
3. on all points, the robust deviation of the errors no larger than 1.02
   times that without.
All three on every instrument with at least 40 such points.

Caveat, declared: the synthetic asteroids are drawn with the same Gaussian
the correction assumes; a real PSF's wings hold more of a trail outside
the aperture than a Gaussian's, so a real asteroid's correction may be a
little short. Catalogued asteroids are reported (the change of their
magnitudes by rate), not judged: their predicted magnitudes are not good
to 0.05.

Results, 2026-12-23 (one lane stopped for a reboot and resumed from the
saved sets; two test-lco sets had no synthetic asteroid
recovered). Points with signal-to-noise 10 or more; trend
= fastest quarter's median error minus slowest's; without -> with:

    instrument    points  trend            median           robust dev.
    Pan-STARRS1    1140   +0.049 -> +0.013  +0.025 -> +0.007  0.107 -> 0.107
    Las Cumbres    1452   -0.032 -> -0.028  +0.037 -> +0.017  0.125 -> 0.111
    DECam           155   +0.136 -> +0.031  +0.066 -> +0.007  0.145 -> 0.133
    ZTF             827   -0.037 -> -0.037  -0.016 -> -0.016  0.130 -> 0.130

Not met: DECam's trend is left at 0.031, over the 0.02 asked (its slowest
quarter -0.014, fastest +0.017; about 39 points a quarter). The other
expectations are met. On Las Cumbres the test sets show no growth with the
rate (the training sets did); the correction still takes 0.02 mag off the
median. Catalogued asteroids change by 0.011 mag or less.
Decided with the user afterwards: the correction is kept, with DECam's
expectation reported as not met.
=#
using AsteroidPipeline, FITSIO, Printf, Random, Serialization, Statistics, TypedTables
const P = AsteroidPipeline

const REAL = joinpath(@__DIR__, "..", "data", "real")
const CNN = joinpath(REAL, "cnn")
const OUT = joinpath(REAL, "trail_photometry")
const INSTRUMENT = Dict("test-ps1" => "Pan-STARRS1", "test-ztf" => "ZTF", "test-lco" => "Las Cumbres",
                        "test-decam" => "DECam")
const CROWDED = ("bulge-d", "bulge-e", "bulge-f")

fits_in(dir) = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(dir; join=true)))
subdirs(dir) = sort(filter(d -> isdir(joinpath(dir, d)), readdir(dir)))
robust(z) = 1.4826 * median(abs.(z .- median(z)))

function group_sets(group)
    if group == "test-ps1"
        [(s, fits_in(joinpath(REAL, "holdout", s))) for s in subdirs(joinpath(REAL, "holdout"))]
    elseif group == "test-ztf"
        dir = joinpath(REAL, "position_uncertainty", "ztf")
        [(s, fits_in(joinpath(dir, s))) for s in subdirs(dir)]
    elseif group == "test-lco"
        dir = joinpath(REAL, "lco")
        [(s, fits_in(joinpath(dir, s, "banzai"))) for s in subdirs(dir)]
    elseif group == "test-decam"
        dir = joinpath(REAL, "deep_reference2")
        [(s, fits_in(joinpath(dir, s, "set"))) for s in subdirs(dir)]
    else
        error("not a test group: $group")
    end
end

function rate_fwhm(pts, fwhm)
    a, b = first(pts), last(pts)
    d = P._angular_distance_arcsec(a.ra, a.dec, b.ra, b.dec)
    d / max((b.epoch - a.epoch) * 24, 1e-6) / fwhm
end

function run_set(rec, k, paths)
    orbits = read_mpcorb(download_mpcorb())
    work = mktempdir()
    L = rec.limit
    plain = [plain_frame(p; outdir=mkpath(joinpath(work, "order"))) for p in paths]
    paths = paths[sortperm([FITS(f -> frame_epoch(read_header(f[1])), p) for p in plain])]
    injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(L - 2, L + 0.5),
                                    speed_range=(5.0, 100.0), rng=Xoshiro(9000 + k))
    truth.ra == rec.truth.ra || error("injected asteroids differ from cnn_dataset.jl's")
    r = analyze_set(injected; workdir=mkpath(joinpath(work, "search")), extract_to=work, observatory=rec.code, mpcorb=orbits)
    r.reliable || error("marked unreliable")
    used = r.frames_used
    pos = Dict(u => j for (j, u) in enumerate(used))
    frames = [plain_frame(p; outdir=mkpath(joinpath(work, "plain"))) for p in r.paths[used]]
    wcs = r.wcs[used]
    image = FITS(f -> permutedims(Float64.(read(f[1]))), frames[1])
    fwhm = P._measure_fwhm(image, falses(size(image))) * P._pixel_scale_arcsec(wcs[1], r.image_size)
    stars = P._field_reference_stars(image, wcs[1], r.epochs[used[1]])
    rows = collect(r.candidates)
    measure(pts, on) = try
        P._TRAIL_CORRECTED[] = on
        P._measure_candidates(frames, Table(id=[c.id for c in pts], frame=[pos[c.frame] for c in pts],
                                            ra=[c.ra for c in pts], dec=[c.dec for c in pts], epoch=[c.epoch for c in pts]);
                              reference_stars=stars, wcs)
    finally
        P._TRAIL_CORRECTED[] = true
    end
    points = NamedTuple[]
    for o in filter(o -> o.recovered, collect(injection_recovery(r.candidates, truth)))
        pts = sort(filter(c -> c.id == o.tracklet, rows); by=c -> c.epoch)
        on, off = measure(pts, true), measure(pts, false)
        v = rate_fwhm(pts, fwhm)
        for (i, c) in enumerate(pts)
            t = findfirst(t -> t.object == o.object && abs(t.epoch - c.epoch) < 1e-6, collect(truth))
            (t === nothing || !isfinite(on.mags[i]) || !isfinite(off.mags[i])) && continue
            push!(points, (on=on.mags[i] - truth.mag[t], off=off.mags[i] - truth.mag[t], reported=c.mag - truth.mag[t],
                           snr=1.0857 / off.mag_errs[i], rate=v))
        end
    end
    known = NamedTuple[]
    for (id, object) in r.known
        pts = sort(filter(c -> c.id == id, rows); by=c -> c.epoch)
        length(pts) >= 2 || continue
        on, off = measure(pts, true), measure(pts, false)
        v = rate_fwhm(pts, fwhm)
        for i in eachindex(pts)
            isfinite(on.mags[i]) && isfinite(off.mags[i]) && push!(known, (object=object, change=on.mags[i] - off.mags[i], rate=v))
        end
    end
    (group=rec.group, name=rec.name, fwhm=fwhm, points=points, known=known)
end

function run(group, only)
    dir = mkpath(joinpath(OUT, group))
    sets = group_sets(group)
    progress = joinpath(homedir(), ".claude", "progress", "trail-$group")
    mkpath(dirname(progress))
    failed_service = false
    for (k, (name, paths)) in enumerate(sets)
        write(progress, "$(k - 1) $(length(sets)) trail photometry $group")
        (isempty(only) || name in only) && !(name in CROWDED) || continue
        cache = joinpath(dir, name * ".jls")
        isfile(cache) && continue
        rec = deserialize(joinpath(CNN, group, name * ".jls"))
        haskey(rec, :failed) && (println(name, ": left out by cnn_dataset.jl"); continue)
        result = try
            run_set(rec, k, paths)
        catch e
            msg = first(sprint(showerror, e), 300)
            if P._is_service_failure(e) || occursin(r"TAP|SkyBoT|HTTP|IOError|timed out|unavailable"i, msg)
                println(name, ": a service failed, to be retried: ", msg); failed_service = true
                continue
            end
            (group=group, name=name, failed=msg)
        end
        serialize(cache, result)
        println(name, ": ", haskey(result, :failed) ? "left out, " * result.failed :
                "$(length(result.points)) injected points, $(length(result.known)) catalogued"); flush(stdout)
    end
    write(progress, "$(length(sets)) $(length(sets)) trail photometry $group")
    failed_service && exit(1)
end

function report()
    results = []
    for g in sort(collect(keys(INSTRUMENT))), f in sort(readdir(joinpath(OUT, g); join=true))
        endswith(f, ".jls") || continue
        r = deserialize(f)
        haskey(r, :failed) ? println(r.name, ": left out, ", r.failed) : push!(results, r)
    end
    met_all = true
    for inst in sort(unique(INSTRUMENT[r.group] for r in results))
        pts = [p for r in results if INSTRUMENT[r.group] == inst for p in r.points]
        bright = filter(p -> p.snr >= 10, pts)
        @printf("\n%s: %d sets, %d points, %d with signal-to-noise 10 or more\n", inst,
                count(r -> INSTRUMENT[r.group] == inst, results), length(pts), length(bright))
        length(bright) >= 40 || (println("  too few to judge"); continue)
        rates = [p.rate for p in bright]
        q = quantile(rates, [0, 0.25, 0.5, 0.75, 1])
        quarter(j) = filter(p -> q[j] <= p.rate <= q[j+1], bright)
        for (label, f) in (("without", p -> p.off), ("with", p -> p.on), ("reported", p -> p.reported))
            @printf("  %-8s median error by rate quarter:", label)
            for j in 1:4
                @printf("  [%.1f–%.1f FWHM/h] %+.3f", q[j], q[j+1], median(f.(quarter(j))))
            end
            @printf("; all %+.3f; robust deviation (all points) %.3f\n", median(f.(bright)), robust(f.(pts)))
        end
        trend(f) = median(f.(quarter(4))) - median(f.(quarter(1)))
        c1 = trend(p -> p.off) <= 0.03 || abs(trend(p -> p.on)) <= 0.02
        c2 = abs(median(getfield.(bright, :on))) <= abs(median(getfield.(bright, :off))) + 0.005
        c3 = robust(getfield.(pts, :on)) <= 1.02 * robust(getfield.(pts, :off))
        @printf("  1. trend %+.3f -> %+.3f: %s; 2. %s; 3. %s\n", trend(p -> p.off), trend(p -> p.on),
                c1 ? "met" : "not met", c2 ? "met" : "not met", c3 ? "met" : "not met")
        met_all &= c1 && c2 && c3
        known = [k for r in results if INSTRUMENT[r.group] == inst for k in r.known]
        if !isempty(known)
            kq = median([k.rate for k in known])
            @printf("  catalogued: %d points; median change %+.3f mag below the median rate, %+.3f above\n", length(known),
                    median([k.change for k in known if k.rate <= kq]), median([k.change for k in known if k.rate > kq]))
        end
    end
    println("\nAll expectations: ", met_all ? "met" : "not met")
end

mode = get(ARGS, 1, "")
if mode == "run"
    run(ARGS[2], ARGS[3:end])
elseif mode == "report"
    report()
else
    error("usage: trail_photometry_test.jl run <group> [set ...] | report")
end
