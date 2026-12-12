#=
What sets the stacked search's threshold, on saved stacked-search inputs
(a folder per set holding captured.jls: paths, wcss as headers, epochs,
max_negative, truth, as analyze_set hands them to its stacked search, the
way stacking_kbmod.jl's prepare captures them):

    julia --project=. examples/stack_threshold_diag.jl <folder> scrambled
    julia --project=. examples/stack_threshold_diag.jl <folder> spread <out.csv>

scrambled: the 6 best scrambled tracks of each set that pass stack_search's
tests, with each frame's value and the nearest Gaia star. spread: for every
track scoring 6 or more, real or scrambled, its frames' lowest, median and
highest value. A diagnostic written after the eighth faint run, for point 2
of the plan; nothing expected.

Result (2026-12-13, the 11 sets of faint_completeness.jl): 1 of the 66
best scrambled tracks lies on a Gaia star in every frame; many have one
frame far brighter than the others (34-1,064 sigma). Over tracks scoring 7
or more, (highest - lowest) / median: injected q99 1.27; scrambled q90 1.61,
q99 8.46. Holding tracks to a spread of 4 + median would find an estimated
363 injected instead of 358, 70 other instead of 67: not kept.
=#
using AsteroidPipeline, FITSIO, Printf, Serialization, WCS, Statistics
const P = AsteroidPipeline

# stack_search's first steps, repeated to follow its tracks.
function setup(c)
    images = [FITS(f -> permutedims(Float64.(read(f[1]))), p, "r") for p in c.paths]
    masks = [fill_value_mask(img) for img in images]
    wcss = [only(WCS.from_header(h)) for h in c.wcss]
    epochs = c.epochs; n = length(images)
    differences, dmasks = stack_difference(images, wcss; masks)
    fwhm = median(P._source_radius(img, m, 5.0) for (img, m) in zip(images, masks))
    maps = [P._matched_filter(d, m, fwhm) for (d, m) in zip(differences, dmasks)]
    dmasks = P._mask_detector_fixed(maps, dmasks, fwhm, 3.0, epochs)
    n1, n2 = size(images[1]); centre = [n2 / 2, n1 / 2]
    sky = pix_to_world(wcss[1], centre)
    offsets = [Tuple(round.(Int, world_to_pix(w, sky) .- centre)) for w in wcss]
    span = maximum(epochs) - minimum(epochs); τ = (epochs .- mean(epochs)) ./ span
    scale = P._pixel_scale_arcsec(wcss[1], size(images[1]))
    reach = ceil(Int, 3fwhm / (2sqrt(2log(2)))); r = round(Int, 4fwhm)
    skies = [P._sky_noise(img, m) for (img, m) in zip(images, masks)]
    frames(t) = filter(!=(t.skip), 1:n)
    pix(t, o, k) = P._track_pixel(t, k, offsets[o], τ)
    passes(t, o) = !any(k -> P._on_bright_light(images[o[k]], masks[o[k]], skies[o[k]], pix(t, o, k)), frames(t)) &&
        !any(k -> P._negative_beside(differences[o[k]], dmasks[o[k]], pix(t, o, k)..., c.max_negative), frames(t)) &&
        median(P._elongation(maps[o[k]], dmasks[o[k]], pix(t, o, k)..., r) for k in frames(t)) <= 1.7
    value(t, o, k) = P._best_near(maps[o[k]], dmasks[o[k]], pix(t, o, k)...)
    search(o) = P._pair_search(maps[o], dmasks[o], offsets[o], τ, 2fwhm, 100 * span * 24 / scale, 3.0, 6.0, reach, true)
    return (; n, wcss, sky, scale, size=(n1, n2), epochs, fwhm, frames, pix, passes, value, search)
end

dir, mode = ARGS[1], ARGS[2]
names = sort(filter(d -> isfile(joinpath(dir, d, "captured.jls")), readdir(dir)))
out = mode == "spread" ? open(ARGS[3], "w") : stdout
mode == "spread" && println(out, "set,kind,score,min,median,max,skip")
for name in names
    c = deserialize(joinpath(dir, name, "captured.jls"))
    s = setup(c)
    if mode == "scrambled"
        stars = gaia_reference_stars(s.sky..., hypot(s.size...) / 2 * s.scale / 3600 + 0.01;
                                     epoch_jd=s.epochs[1], mag_range=(5.0, 21.0))
        found = [(t, o) for o in P._scrambled_orders(s.n) for t in s.search(o) if s.passes(t, o)]
        sort!(found; by=x -> -x[1].score)
        println("== $name: FWHM $(round(s.fwhm, digits=2)) px, $(length(found)) scrambled tracks passing at 6 or more")
        for (t, o) in first(found, 6)
            parts = map(1:s.n) do k
                x, y = s.pix(t, o, k)
                ra, dec = pix_to_world(s.wcss[o[k]], [Float64(x), Float64(y)])
                d = hypot.((stars.ra .- ra) .* cosd(dec), stars.dec .- dec) .* 3600
                j = argmin(d)
                @sprintf("%s%.1f(G%.1f@%.1f\")", k == t.skip ? "*" : "", s.value(t, o, k), stars.gmag[j], d[j])
            end
            @printf("  score %5.1f skip %d | %s\n", t.score, t.skip, join(parts, " "))
        end
    else
        tr = c.truth
        near(k, x, y) = any(i -> tr.frame[i] == k && hypot(tr.x[i] - x, tr.y[i] - y) < 2.5, eachindex(tr.x))
        for (kind, orders) in (("scrambled", P._scrambled_orders(s.n)), ("real", [collect(1:s.n)])), o in orders
            for t in s.search(o)
                s.passes(t, o) || continue
                k = kind == "real" ? (near(1, s.pix(t, o, 1)...) && near(s.n, s.pix(t, o, s.n)...) ? "injected" : "other") : kind
                v = [s.value(t, o, f) for f in s.frames(t)]
                @printf(out, "%s,%s,%.2f,%.2f,%.2f,%.2f,%d\n", name, k, t.score, minimum(v), median(v), maximum(v), t.skip)
            end
        end
    end
    flush(out)
end
mode == "spread" && close(out)
