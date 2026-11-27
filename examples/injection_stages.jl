#=
At which stage of the frame-by-frame search a set's synthetic asteroids are
lost:

    julia --project=. examples/injection_stages.jl <set folder> <seed> <L>

A diagnostic, not a test. The asteroids are added as in injection_loss.jl
(V uniform in L - 2 to L + 0.5, 5-100"/h, the seed given), and the steps of
run_pipeline's difference path with analyze_set's configuration are taken
one at a time: detection in each frame minus the others' median (with and
without the sharpness cut), the merging of a trail's pieces, the detector
and bright-background cuts, the dipole cut, then linking and the tracklet
tests. After each, how many synthetic points still have a detection within
the linking radius, and how many asteroids keep enough frames.
=#
using AsteroidPipeline, FITSIO, Printf, Random, Statistics, WCS
const P = AsteroidPipeline

const DIR = ARGS[1]
paths = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(DIR; join=true)))
work = mktempdir()
L = parse(Float64, ARGS[3])   # the set's limiting magnitude, as analyze_set measured it
injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(L - 2, L + 0.5),
                                speed_range=(5.0, 100.0), rng=Xoshiro(parse(Int, ARGS[2])))

images = Matrix{Float64}[]; masks = BitMatrix[]; wcss = WCSTransform[]; epochs = Float64[]
for p in injected
    FITS(p) do f
        h = f[1]
        img = permutedims(Float64.(read(h)))
        blank = .!isfinite.(img); img[blank] .= 0
        push!(images, img); push!(masks, P.fill_value_mask(img) .| blank)
        push!(wcss, P.load_wcs(read_header(h, String))); push!(epochs, frame_epoch(read_header(h)))
    end
end
stars = P._field_reference_stars(images[1], wcss[1], epochs[1])
wcss = [x.wcs for x in P.refine_wcs_set(images, wcss, stars; masks)]
cfg = pipeline_config(P._pixel_scale_arcsec(wcss[1], size(images[1])); n_frames=length(images))
differences, diff_masks = P.stack_difference(images, wcss; masks)
kw = (threshold=cfg.threshold, box_size=(5, 5), aperture_radius=3.0)

stages = Pair{String,Vector}[]
push!(stages, "detected, no sharpness cut" => [detect_sources(d; kw..., mask=m) for (d, m) in zip(differences, diff_masks)])
sharp = [detect_sources(d; kw..., mask=m, min_sharpness=cfg.min_sharpness) for (d, m) in zip(differences, diff_masks)]
push!(stages, "sharpness cut" => sharp)
merged = [P._merge_clusters(d, P._CLUSTER_RADIUS, P._MAX_TRAIL_EXTENT) for d in sharp]
push!(stages, "trail pieces merged" => merged)
fixed = P._drop_detector_fixed(merged, cfg.detector_artifact_radius, epochs)
push!(stages, "detector-fixed cut" => fixed)
bright = [P._drop_on_bright_background(d, i, m, cfg.max_background_excess) for (d, i, m) in zip(fixed, images, masks)]
push!(stages, "bright-background cut" => bright)
dipole = [P._drop_dipoles(d, i, m, cfg.max_negative) for (d, i, m) in zip(bright, differences, diff_masks)]
push!(stages, "dipole cut" => dipole)
# each cut alone, on the merged detections
push!(stages, "(bright-background cut alone)" => [P._drop_on_bright_background(d, i, m, cfg.max_background_excess)
                                                  for (d, i, m) in zip(merged, images, masks)])
push!(stages, "(dipole cut alone)" => [P._drop_dipoles(d, i, m, cfg.max_negative) for (d, i, m) in zip(merged, differences, diff_masks)])

radius = cfg.match_radius
objects = unique(truth.object)
@printf("%s: L %.2f, %d frames, linking radius %.1f px, tracklets need %d frames\n", basename(DIR), L, length(images),
        radius, cfg.min_frames)
for (name, per_frame) in stages
    kept = Dict(o => 0 for o in objects)
    n = 0
    for t in truth
        d = per_frame[t.frame]
        hit = any(hypot(x - t.x, y - t.y) <= radius for (x, y) in zip(d.xcen, d.ycen))
        hit && (kept[t.object] += 1; n += 1)
    end
    @printf("%-32s %6s detections per frame; %3d of %d points; %3d asteroids in %d+ frames\n", name,
            join(length.(per_frame), "/"), n, length(truth), count(o -> kept[o] >= cfg.min_frames, objects), cfg.min_frames)
end

common = P._to_common_grid(dipole, wcss)
tracklets = P.link_candidates(common, epochs; max_speed=cfg.max_speed, match_radius=cfg.match_radius, min_frames=cfg.min_frames)
filtered = P._filter_tracklets(tracklets, common, epochs; min_speed=cfg.min_speed, max_flux_ratio=cfg.max_flux_ratio,
                               max_residual=cfg.max_residual, min_frames=cfg.min_frames)
w1 = fill(wcss[1], length(wcss))
for (name, t) in ("linked" => tracklets, "tracklet tests" => filtered)
    rec = injection_recovery(P.astrometric_calibrate(t, w1, epochs), truth)
    @printf("%-32s %d tracklets; %d asteroids recovered\n", name, length(t), count(rec.recovered))
end
