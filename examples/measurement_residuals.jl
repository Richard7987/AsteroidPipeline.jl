#=
Whether the errors left in analyze_set's positions and magnitudes can be
predicted from what is known when they are measured, so that a learned
correction could take them out:

    julia --project=. examples/measurement_residuals.jl gather <group> [set ...]
    julia --project=<env with EvoTrees> examples/measurement_screen.jl

Declared before running, 2026-12-21.

Why. Against the truth the errors are already about the size of their
uncertainties (docs/src/validation/uncertainties.md): a correction can only
help where part of an error is systematic, the same for points alike.

Sets. The training groups of examples/cnn_dataset.jl (train-ps1,
train-ztf, train-lco, train-decam, train-crowded), with the same limits,
site codes and seeds, so the same 100 synthetic asteroids per set; a set
cnn_dataset.jl left out is left out. The test groups are not touched: they
are kept for a test, should one follow.

Per set. analyze_set with its defaults on the injected frames (its
production search). Every point of a tracklet matched to an injected
asteroid, against that asteroid's true position and magnitude in the same
frame; every point of a catalogued asteroid identified, against JPL
Horizons' astrometric position. Errors along the tracklet's motion and
across it (arcsec) and in magnitude.

Features, each known when a point is measured and none naming the
instrument: signal-to-noise (1.0857 / mag_err); magnitude above the set's
limit; pos_err over the FWHM; the FWHM (arcsec); the rate in FWHM per hour;
distance to the frame's nearest edge in FWHM and to its centre as a
fraction of the half-diagonal; the place of the frame in the sequence; the
tracklet's number of points and whether stacking found it; from Gaia
(the frames' own reference stars): the nearest star's distance in FWHM and
its G minus the point's magnitude, the number of stars within 5 FWHM, and
their summed flux within 3 FWHM over the point's.

Screen. Gradient-boosted trees (EvoTrees; depth 4, learning rate 0.05,
rounds chosen by early stopping on a fifth of the training sets) predict
each error, the injected points only; one set left out at a time, so no
set's own errors teach its correction. Measured, on the left-out points:
the share of the mean squared error taken out, and of the robust (1.4826
MAD) deviation; by instrument as well.

Expected, to go on to a learned correction (a test on the test groups,
declared then): a share of at least 10% of the squared error and of the
robust deviation, in either position error or in magnitude, over all
injected points, and on at least two instruments. Otherwise none is built.
Reported, not judged: the same on the catalogued points against JPL (too
few to learn from); the mean errors by instrument. A correction learned on
synthetic asteroids also learns how they were drawn (a Gaussian placed
through each frame's own fit), which a real asteroid does not share: a
gain on synthetic points alone would still need the catalogued ones'.

Changed during the run (2026-12-21, before any result was looked at): the
frames are put in time order before injecting, as analyze_set ordered them
for cnn_dataset.jl; in file-name order the four crowded sets drew other
synthetic asteroids and were stopped by the check that they are the same.

Results (2026-12-22): 30 sets, 5,522 injected points, 181 catalogued.
Share taken out over all points (squared error; robust deviation): along
-1%; -5%, across -12%; -3%, magnitude 31%; 3%. No instrument reached 10% of
both on any error. Not met: no correction is built
(docs/src/validation/corrections.md).
=#
using AsteroidPipeline, FITSIO, Printf, Random, Serialization, Statistics, TypedTables
const P = AsteroidPipeline

const REAL = joinpath(@__DIR__, "..", "data", "real")
const CNN = joinpath(REAL, "cnn")
const OUT = joinpath(REAL, "measurement_residuals")
const TRAIN = ["train-ps1", "train-ztf", "train-lco", "train-decam", "train-crowded"]
const INSTRUMENT = Dict("train-ps1" => "Pan-STARRS1", "train-ztf" => "ZTF", "train-lco" => "Las Cumbres",
                        "train-decam" => "DECam", "train-crowded" => "DECam")

fits_in(dir) = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(dir; join=true)))
subdirs(dir) = sort(filter(d -> isdir(joinpath(dir, d)), readdir(dir)))
robust(z) = 1.4826 * median(abs.(z .- median(z)))

function group_sets(group)
    if group == "train-ps1"
        [(s, fits_in(joinpath(REAL, "iasc", s))) for s in subdirs(joinpath(REAL, "iasc"))]
    elseif group in ("train-ztf", "train-lco", "train-decam")
        dir = joinpath(REAL, "telescopes", split(group, '-')[2])
        [(s, fits_in(joinpath(dir, s))) for s in subdirs(dir)]
    elseif group == "train-crowded"
        dir = joinpath(REAL, "deep_reference")
        [(s, fits_in(joinpath(dir, s, "set"))) for s in subdirs(dir)]
    else
        error("not a training group: $group")
    end
end

function jpl_radec(object, jds, code)
    m = match(r"^\((\d+)\)", object)
    command = m !== nothing ? "'$(m[1]);'" : occursin(r"^\d{4} ", object) ? "'DES=$(strip(object));'" : "'$(strip(object));'"
    q = Dict("COMMAND" => command, "EPHEM_TYPE" => "OBSERVER", "CENTER" => "'$code@399'",
             "QUANTITIES" => "'1'", "ANG_FORMAT" => "DEG", "TIME_TYPE" => "UT", "CSV_FORMAT" => "YES",
             "OBJ_DATA" => "NO", "EXTRA_PREC" => "YES")
    out = Tuple{Float64,Float64}[]
    for result in P._horizons(q, [@sprintf("%.7f", jd) for jd in jds])
        for line in split(strip(P._horizons_table(result)), '\n')
            f = strip.(split(line, ','))
            push!(out, (parse(Float64, f[4]), parse(Float64, f[5])))
        end
    end
    length(out) == length(jds) || error("Horizons gave $(length(out)) positions for $(length(jds)) times")
    out
end

# offsets of (ra, dec) from (ra0, dec0), arcsec, along and across a direction (east, north)
function along_across(ra, dec, ra0, dec0, u)
    e, n = (ra - ra0) * cosd(dec0) * 3600, (dec - dec0) * 3600
    (e * u[1] + n * u[2], -e * u[2] + n * u[1])
end

# unit direction of a tracklet's motion on the sky (east, north), and its rate in arcsec/h
function motion(pts)
    a, b = first(pts), last(pts)
    e, n = (b.ra - a.ra) * cosd(a.dec) * 3600, (b.dec - a.dec) * 3600
    d = hypot(e, n); h = (b.epoch - a.epoch) * 24
    d > 0 ? ((e / d, n / d), d / max(h, 1e-6)) : ((1.0, 0.0), 0.0)
end

function features(c, pts, i, frames, L, fwhm, scale, size_, stars, stacked)
    ny, nx = size_
    edge = min(c.x - 1, nx - c.x, c.y - 1, ny - c.y) * scale / fwhm
    centre = hypot(c.x - nx / 2, c.y - ny / 2) / hypot(nx / 2, ny / 2)
    d = [P._angular_distance_arcsec(c.ra, c.dec, s.ra, s.dec) / fwhm for s in stars]
    j = isempty(d) ? 0 : argmin(d)
    flux = sum((10^(-0.4 * (stars.gmag[k] - c.mag)) for k in eachindex(d) if d[k] < 3); init=0.0)
    _, rate = motion(pts)
    (snr=1.0857 / c.mag_err, above_limit=L - c.mag, pos_err=c.pos_err / fwhm, fwhm=fwhm, rate=rate / fwhm,
     edge=edge, centre=centre, place=(i - 1) / max(frames - 1, 1), points=length(pts), stacked=Float64(stacked),
     star_distance=j == 0 ? 99.0 : min(d[j], 99.0), star_dmag=j == 0 ? 10.0 : stars.gmag[j] - c.mag,
     stars_near=count(<(5), d), star_flux=flux)
end

function gather_set(rec, paths)
    orbits = read_mpcorb(download_mpcorb())
    work = mktempdir()
    L = rec.limit
    k = findfirst(==(rec.name), first.(group_sets(rec.group)))
    # in time order, as analyze_set gave them to cnn_dataset.jl's injection
    plain = [plain_frame(p; outdir=mkpath(joinpath(work, "order"))) for p in paths]
    paths = paths[sortperm([FITS(f -> frame_epoch(read_header(f[1])), p) for p in plain])]
    injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(L - 2, L + 0.5),
                                    speed_range=(5.0, 100.0), rng=Xoshiro(9000 + k))
    truth.ra == rec.truth.ra || error("injected asteroids differ from cnn_dataset.jl's")
    r = analyze_set(injected; workdir=mkpath(joinpath(work, "search")), extract_to=work, observatory=rec.code, mpcorb=orbits)
    r.reliable || error("marked unreliable")
    used = r.frames_used
    image = FITS(f -> permutedims(Float64.(read(f[1]))), plain_frame(r.paths[used[1]]; outdir=mkpath(joinpath(work, "plain"))))
    w = r.wcs[used[1]]
    scale = P._pixel_scale_arcsec(w, r.image_size)
    fwhm = P._measure_fwhm(image, falses(size(image))) * scale
    stars = P._field_reference_stars(image, w, r.epochs[used[1]])
    rows = collect(r.candidates)
    place = Dict(u => j for (j, u) in enumerate(used))
    point(c, pts, stacked) = features(c, pts, place[c.frame], length(used), L, fwhm, scale, r.image_size, stars, stacked)

    injected_pts = NamedTuple[]
    rec_ = injection_recovery(r.candidates, truth)
    for o in filter(o -> o.recovered, collect(rec_))
        pts = sort(filter(c -> c.id == o.tracklet, rows); by=c -> c.epoch)
        u, _ = motion(pts)
        for c in pts
            t = findfirst(t -> t.object == o.object && abs(t.epoch - c.epoch) < 1e-6, collect(truth))
            t === nothing && continue
            tt = truth[t]
            al, ac = along_across(c.ra, c.dec, tt.ra, tt.dec, u)
            push!(injected_pts, merge((along=al, across=ac, dmag=c.mag - tt.mag), point(c, pts, c.id in r.stacked)))
        end
    end
    known_pts = NamedTuple[]
    for (id, object) in r.known
        pts = sort(filter(c -> c.id == id, rows); by=c -> c.epoch)
        isempty(pts) && continue
        u, _ = motion(pts)
        sky = try
            jpl_radec(object, [c.epoch for c in pts], rec.code)
        catch e
            println(rec.name, " ", object, ": no ephemeris, ", first(sprint(showerror, e), 120))
            continue
        end
        for (c, (ra, dec)) in zip(pts, sky)
            al, ac = along_across(c.ra, c.dec, ra, dec, u)
            push!(known_pts, merge((object=object, along=al, across=ac), point(c, pts, id in r.stacked)))
        end
    end
    (group=rec.group, name=rec.name, injected=injected_pts, known=known_pts)
end

function gather(group, only)
    dir = mkpath(joinpath(OUT, group))
    sets = group_sets(group)
    progress = joinpath(homedir(), ".claude", "progress", "residuals-$group")
    mkpath(dirname(progress))
    failed_service = false
    for (k, (name, paths)) in enumerate(sets)
        write(progress, "$(k - 1) $(length(sets)) residuals $group")
        isempty(only) || name in only || continue
        cache = joinpath(dir, name * ".jls")
        isfile(cache) && continue
        src = joinpath(CNN, group, name * ".jls")
        rec = deserialize(src)
        haskey(rec, :failed) && (println(name, ": left out by cnn_dataset.jl"); continue)
        result = try
            gather_set(rec, paths)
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
                "$(length(result.injected)) injected points, $(length(result.known)) catalogued"); flush(stdout)
    end
    write(progress, "$(length(sets)) $(length(sets)) residuals $group")
    failed_service && exit(1)
end

mode = get(ARGS, 1, "")
if mode == "gather"
    gather(ARGS[2], ARGS[3:end])
else
    error("usage: measurement_residuals.jl gather <group> [set ...]")
end
