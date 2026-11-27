#=
How crowded the difference images are where run_pipeline merges a trail's
pieces (_merge_clusters):

    julia --project=. examples/merge_density.jl <set folder> ...

A diagnostic, not a test. Each set is taken as analyze_set takes it (plain
frames, the WCS fitted to Gaia DR3 on all frames together, each frame minus
the others' median, detection with pipeline_config's threshold and
sharpness cut), and for each frame the detections per unmasked pixel and
the chance neighbours a lone detection expects within the merging radius,
_CLUSTER_RADIUS (15 px). _merge_clusters' docstring assumes ~0.05.
=#
using AsteroidPipeline, FITSIO, Printf, Statistics, WCS
const P = AsteroidPipeline

for dir in ARGS
    paths = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(dir; join=true)))
    out = mktempdir()
    images = Matrix{Float64}[]; masks = BitMatrix[]; wcss = WCSTransform[]; epochs = Float64[]
    for p in paths
        FITS(plain_frame(p; outdir=out)) do f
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
    λ = map(zip(differences, diff_masks)) do (d, m)
        n = length(detect_sources(d; threshold=cfg.threshold, box_size=(5, 5), aperture_radius=3.0, mask=m,
                                  min_sharpness=cfg.min_sharpness))
        n / count(.!m) * pi * P._CLUSTER_RADIUS^2
    end
    @printf("%-32s %d frames; chance neighbours within 15 px by frame: %s\n", first(basename(dir), 32), length(paths),
            join((@sprintf("%.3f", x) for x in λ), " "))
    flush(stdout)
end
