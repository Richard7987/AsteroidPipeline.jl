#=
Labelled stamps for a real/false classifier of tracklets (a small
convolutional network), from sets of four instruments:

    julia --project=. examples/cnn_dataset.jl <group> [set ...]

Declared before any stamp was made, 2026-12-17.

Why. A logistic regression on ten measurements per tracklet did no better
than the search's own tests (docs/src/validation/real-bogus.md); it found
the dipole, which became a test. A network reading the pixels around each
point may see what those measurements miss, most of all in crowded fields,
where a median template leaves hundreds of false tracklets per set
(docs/src/validation/deep-reference.md).

Groups. Training (used before, to develop the search):
- train-ps1: the 13 Pan-STARRS1 sets of data/real/iasc (F51);
- train-ztf, train-lco, train-decam: the 15 sets of data/real/telescopes
  (I41; each Las Cumbres set the code nearest its headers' site; W84);
- train-crowded: data/real/deep_reference's bulge-a, bulge-b, bulge-c and
  sparse (DECam, W84).
Test (never used by any classifier; not looked at until the evaluation):
- test-ps1: the 12 sets kept aside, data/real/holdout (F51);
- test-ztf: the 18 sets of data/real/position_uncertainty/ztf (I41);
- test-lco: the sets of data/real/lco, the archive's reduced frames
  (banzai/), with 4 or more frames (site codes as above);
- test-decam: data/real/deep_reference2's bulge-d, bulge-e, bulge-f
  (crowded) and sparse-b, sparse-c (W84).
No data of any private campaign is used.

Per set:
1. analyze_set with its defaults on the frames as they are: L, its 5-sigma
   limit. A set it marks unreliable, or that fails, is left out.
2. 100 synthetic asteroids injected (V uniform in L - 2 to L + 0.5,
   5-100"/h, seed 9000 plus the set's place in its group).
3. The production search: analyze_set with its defaults on the injected
   frames.
4. The relaxed search: run_pipeline on the same frames with the tests that
   decide what is real relaxed, as in real_bogus_dataset.jl (no flux-ratio,
   background-excess, detector-artifact or dipole test, residual up to
   3 px), no stacking. Not on the crowded bulge sets (train-crowded's
   bulge-a/b/c, test-decam's bulge-d/e/f), where even the production search
   ran for over an hour.
   Changed during the run (2026-12-18, before any of its labels were seen):
   not on any set where the production search ran for over an hour. The
   bulge field 2023-03-18_z of train-decam is not named bulge-*; its relaxed
   search had run for 5 hours at its memory cap without finishing.
5. Labels, per tracklet of either search: synthetic if injection_recovery
   matches it to an injected asteroid; catalogued if it is one the
   production search identified (for the relaxed search: 3 of its points
   within 1" of that one's); false otherwise. An uncatalogued real asteroid
   would be labelled false.
6. Stamps of every point (tracklet_stamps: the normalized difference and
   the frame, resampled to 3 px per FWHM, 21 x 21), on the frames the
   production search used, with its WCSs.
Saved in data/real/cnn/<group>/<set>.jls.

What will be done with them (examples/cnn_train.jl and cnn_test.jl, written
after development on the training groups only; the expectations are fixed
here). A network scores each point; a tracklet's score is the mean of its
points' logits. Tracklets found by stacking are never scored or removed.
The threshold is fixed on the training groups.

Expected, on the test groups:
1. As a test added to the production search, with the threshold that
   keeps 99% of the training groups' synthetic and catalogued tracklets of
   the production search:
   a. on each instrument, at least 98% of the synthetic asteroids the
      production search finds still found;
   b. over all test sets, at least 97% of the catalogued asteroids it
      identifies still identified;
   c. over the crowded sets (bulge-d/e/f), at most half of its
      unidentified tracklets left;
   d. over the other test sets, no more unidentified tracklets than it.
2. In place of the search's tests, on the test sets with a relaxed search,
   with the threshold at which the relaxed search with the network leaves
   as many unidentified tracklets per set over the training groups as the
   production search's frame-by-frame tracklets: at least 5% more synthetic
   asteroids found than the production search's frame-by-frame tracklets,
   with no more than 0.5 more unidentified tracklets per set.
3. Leaving an instrument out of training (its training group, and for
   DECam train-crowded too), 1a and 1c (1d where there are no crowded
   sets) on its test group: reported for each; expected met on at least 3
   of the 4.

Seen before the evaluation (2026-12-18): the progress log's lines for the
first 4 sets of test-ps1 (the production and relaxed searches' counts of
synthetic, catalogued and false tracklets), read by mistake while checking
progress. No network had scored them; nothing was changed after.
=#
using AsteroidPipeline, FITSIO, Printf, Random, Serialization, Statistics, TypedTables
const P = AsteroidPipeline

const REAL = joinpath(@__DIR__, "..", "data", "real")
const OUT = joinpath(REAL, "cnn")
const CROWDED = ("bulge-a", "bulge-b", "bulge-c", "bulge-d", "bulge-e", "bulge-f")

fits_in(dir) = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(dir; join=true)))
subdirs(dir) = sort(filter(d -> isdir(joinpath(dir, d)), readdir(dir)))

function group_sets(group)
    if group == "train-ps1"
        [(s, fits_in(joinpath(REAL, "iasc", s)), "F51") for s in subdirs(joinpath(REAL, "iasc"))]
    elseif group in ("train-ztf", "train-lco", "train-decam")
        inst = split(group, '-')[2]
        code = Dict("ztf" => "I41", "lco" => "site", "decam" => "W84")[inst]
        dir = joinpath(REAL, "telescopes", inst)
        [(s, fits_in(joinpath(dir, s)), code) for s in subdirs(dir)]
    elseif group == "train-crowded"
        dir = joinpath(REAL, "deep_reference")
        [(s, fits_in(joinpath(dir, s, "set")), "W84") for s in subdirs(dir)]
    elseif group == "test-ps1"
        [(s, fits_in(joinpath(REAL, "holdout", s)), "F51") for s in subdirs(joinpath(REAL, "holdout"))]
    elseif group == "test-ztf"
        dir = joinpath(REAL, "position_uncertainty", "ztf")
        [(s, fits_in(joinpath(dir, s)), "I41") for s in subdirs(dir)]
    elseif group == "test-lco"
        dir = joinpath(REAL, "lco")
        [(s, fits_in(joinpath(dir, s, "banzai")), "site") for s in subdirs(dir)]
    elseif group == "test-decam"
        dir = joinpath(REAL, "deep_reference2")
        [(s, fits_in(joinpath(dir, s, "set")), "W84") for s in subdirs(dir)]
    else
        error("unknown group $group")
    end
end

function site_code(path)
    h = FITS(f -> read_header(f[1]), plain_frame(path; outdir=mktempdir()))
    first(observatory_candidates(frame_site(h), read_obscodes(download_obscodes()))).code
end

relaxed(scale, n, size, epochs) = merge(pipeline_config(scale; n_frames=n, image_size=size, epochs),
                                       (max_flux_ratio=Inf, max_residual=3.0, max_background_excess=Inf,
                                        detector_artifact_radius=0.0, max_negative=Inf))

# a tracklet is one of `tracklets` if 3 of its points are within 1" of that one's
near(rows, tracklets) = any(tracklets) do pts
    count(p -> any(q -> q.frame == p.frame && P._angular_distance_arcsec(p.ra, p.dec, q.ra, q.dec) < 1.0, pts), rows) >= 3
end

function tracklets(cands, truth, known_pts, stacked, stamps)
    rec = injection_recovery(cands, truth)
    synthetic = Dict(t => k for (k, t) in enumerate(rec.tracklet) if rec.recovered[k])
    rows = collect(cands)
    map(unique(cands.id)) do id
        idx = findall(==(id), cands.id)
        pts = rows[idx]
        label = haskey(synthetic, id) ? :synthetic : near(pts, known_pts) ? :catalogued : :false
        (id=id, label=label, stacked=id in stacked, injected=get(synthetic, id, 0), stamps=stamps[:, :, :, idx])
    end
end

function run_set(group, k, name, paths, code)
    code == "site" && (code = site_code(first(paths)))
    orbits = read_mpcorb(download_mpcorb())
    work = mktempdir()
    plain = analyze_set(paths; workdir=mkpath(joinpath(work, "plain")), extract_to=work, observatory=code, mpcorb=orbits)
    plain.reliable || error("marked unreliable by analyze_set")
    L = plain.limiting_mag
    injected, truth = inject_movers(plain.paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(L - 2, L + 0.5),
                                    speed_range=(5.0, 100.0), rng=Xoshiro(9000 + k))
    t = time()
    prod = analyze_set(injected; workdir=mkpath(joinpath(work, "prod")), extract_to=work, observatory=code, mpcorb=orbits)
    prod_seconds = time() - t
    prod.reliable || error("injected frames marked unreliable by analyze_set")
    used = prod.frames_used
    pos = Dict(u => j for (j, u) in enumerate(used))
    cleaned = [plain_frame(p; outdir=mkpath(joinpath(work, "plainframes"))) for p in prod.paths[used]]
    images = [FITS(f -> permutedims(Float64.(read(f[1]))), p) for p in cleaned]
    wcs = prod.wcs[used]
    rows = collect(prod.candidates)
    known_pts = [filter(c -> c.id == id, rows) for id in keys(prod.known)]
    pc = prod.candidates
    prod_stamps = tracklet_stamps(images, wcs, Table(frame=[pos[f] for f in pc.frame], x=pc.x, y=pc.y))
    production = tracklets(pc, truth, known_pts, prod.stacked, prod_stamps)
    relaxed_tracklets = nothing
    relaxed_seconds = NaN
    if !(name in CROWDED) && prod_seconds <= 3600
        scale = P._pixel_scale_arcsec(wcs[1], prod.image_size)
        t = time()
        found = run_pipeline(cleaned; relaxed(scale, length(used), prod.image_size, collect(prod.epochs[used]))...)
        relaxed_seconds = time() - t
        rc = Table(id=collect(found.id), frame=used[found.frame], x=collect(found.x), y=collect(found.y),
                   ra=collect(found.ra), dec=collect(found.dec), epoch=collect(found.epoch))
        st = tracklet_stamps(images, wcs, Table(frame=collect(found.frame), x=rc.x, y=rc.y))
        relaxed_tracklets = tracklets(rc, truth, known_pts, Set{Int}(), st)
    end
    return (group=group, name=name, code=code, limit=L, frames=length(used), truth=truth,
            production=production, relaxed=relaxed_tracklets, seconds=(prod_seconds, relaxed_seconds),
            synthetic_found=count(injection_recovery(pc, truth).recovered))
end

function main(group, only)
    sets = group_sets(group)
    dir = mkpath(joinpath(OUT, group))
    progress = joinpath(homedir(), ".claude", "progress", "cnn-$group")
    for (k, (name, paths, code)) in enumerate(sets)
        isempty(only) || name in only || continue
        cache = joinpath(dir, name * ".jls")
        isfile(cache) && continue
        mkpath(dirname(progress)); write(progress, "$(k - 1) $(length(sets)) $group")
        result = try
            length(paths) >= 4 || error("$(length(paths)) frames")
            run_set(group, k, name, paths, code)
        catch e
            msg = first(sprint(showerror, e), 300)
            # a service failing is not the set's: not cached, so the next attempt asks again
            if P._is_service_failure(e) || occursin(r"TAP|SkyBoT|HTTP|IOError|timed out|unavailable"i, msg)
                println(name, ": a service failed, to be retried: ", msg)
                retry[] = true
                continue
            end
            (group=group, name=name, failed=msg)
        end
        serialize(cache, result)
        if haskey(result, :failed)
            println(name, ": left out, ", result.failed)
        else
            n(ts, l) = ts === nothing ? 0 : count(t -> t.label == l, ts)
            @printf("%s: L %.2f; production %d synthetic, %d catalogued, %d false tracklets; relaxed %d, %d, %d\n", name,
                    result.limit, n(result.production, :synthetic), n(result.production, :catalogued),
                    n(result.production, :false), n(result.relaxed, :synthetic), n(result.relaxed, :catalogued),
                    n(result.relaxed, :false))
        end
        flush(stdout)
    end
    write(progress, "$(length(sets)) $(length(sets)) $group")
    retry[] && exit(1)
end

const retry = Ref(false)

main(ARGS[1], ARGS[2:end])
