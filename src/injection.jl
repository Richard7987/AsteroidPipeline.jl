"""
    inject_movers(fits_paths, out_dir; n=50, mag_range=(19.0, 22.5), speed_range=(5.0, 100.0),
                  rng=default_rng(), timestamp_key=nothing, exptime_key="EXPTIME",
                  reference_stars=nothing, margin=50, extension=nothing,
                  aperture_radius=5.0) -> (paths, truth)

Write copies of a same-field sequence `fits_paths` into `out_dir` with `n`
synthetic asteroids added — known truth to measure the pipeline against,
at any brightness and speed, instead of the handful of real objects a few
sets happen to contain (6 across all the local IASC sets, which can't say
how completeness falls off with magnitude).

Each synthetic object moves in a straight line at constant speed, uniform
in `speed_range` (arcsec/hour) in a uniformly random direction, from a
uniformly random start inside the first frame (`margin` pixels from its
edges); its magnitude is uniform in `mag_range`. Each frame is calibrated —
WCS refined with the others ([`refine_wcs_set`](@ref), as [`analyze_set`](@ref)
refines them) and its own zero point fitted ([`photometric_zeropoint`](@ref)) against Gaia DR3 (`reference_stars`, or
fetched once — a live request) — so the object lands at its true sky
position and with its true brightness *in that frame*, transparency
changes included: as bright inside the zero point's aperture
(`aperture_radius`, pixels) as a star of its magnitude. It is drawn as a
Gaussian of the frame's own measured FWHM, smeared along its motion during
the exposure (`exptime_key`; fast
objects really do trail, and whether the detector finds trails is part of
what this measures), with Poisson noise from its own counts (header `GAIN`,
default 1). Detector gaps are not avoided: an object crossing one is lost
there, as a real one would be. A frame whose zero point can't be fitted (no catalogue
star matched) is copied unchanged, with a warning, and has no
rows in `truth`: its brightness would be a guess.

Returns the written paths (same order) and a `truth` table, one row per
object per frame: `object`, `frame`, `ra`, `dec` (degrees, mid-exposure),
`epoch` (Julian Date, mid-exposure — the same convention
[`run_pipeline`](@ref) now uses), `mag`, `speed` (arcsec/hour), `x`, `y`
(pixels in that frame). Score a run with [`injection_recovery`](@ref).
A file whose image is not in its first extension, or tile-compressed, or in
amplifiers, is read as [`analyze_set`](@ref) reads it ([`plain_frame`](@ref), with
`extension`), and written as one plain image.
"""
function inject_movers(fits_paths::AbstractVector{<:AbstractString}, out_dir::AbstractString;
                       n::Integer=50, mag_range=(19.0, 22.5), speed_range=(5.0, 100.0),
                       rng::AbstractRNG=default_rng(), timestamp_key::Union{Nothing,AbstractString}=nothing,
                       exptime_key::AbstractString="EXPTIME", reference_stars=nothing, margin::Integer=50, extension=nothing,
                       aperture_radius::Real=5.0)
    # the image in any extension, tile-compressed or assembled, as analyze_set reads it
    plain = [extension === nothing && FITS(f -> _is_image(f[1]), p, "r") ? p : plain_frame(p; outdir=mktempdir(), extension)
             for p in fits_paths]
    frames = map(plain) do path
        FITS(path, "r") do f
            h = read_header(f[1])
            (image=permutedims(Float64.(read(f[1]))), header=h, header_str=read_header(f[1], String),
             epoch=frame_epoch(h; timestamp_key, exptime_key),
             exptime=haskey(h, exptime_key) ? Float64(h[exptime_key]) : 0.0,
             gain=haskey(h, "GAIN") ? Float64(h["GAIN"]) : 1.0)
        end
    end
    epochs = [fr.epoch for fr in frames]
    masks = [fill_value_mask(fr.image) for fr in frames]
    headers = [load_wcs(fr.header_str) for fr in frames]
    reference_stars === nothing && (reference_stars = _field_reference_stars(frames[1].image, headers[1], epochs[1]))
    # fitted together, as analyze_set fits them: a header off by more than one frame's search reaches
    refined = refine_wcs_set([fr.image for fr in frames], headers, reference_stars; masks)

    calib = map(enumerate(frames)) do (k, fr)
        mask = masks[k]
        wcs = refined[k].refined ? refined[k].wcs : headers[k]
        zp = photometric_zeropoint(fr.image, wcs, reference_stars; mask, aperture_radius)
        isnan(zp.zeropoint) && return (wcs=wcs, zeropoint=NaN, fwhm=NaN)
        (wcs=wcs, zeropoint=zp.zeropoint, fwhm=_measure_fwhm(fr.image, mask))
    end
    uncalibrated = findall(c -> isnan(c.zeropoint), calib)
    length(uncalibrated) == length(frames) && error("no photometric zero point in any frame")
    isempty(uncalibrated) ||
        @warn "no photometric zero point; nothing injected in these frames" frames=fits_paths[uncalibrated]

    n1, n2 = size(frames[1].image)
    object = Int[]; frame = Int[]; ra = Float64[]; dec = Float64[]; epoch = Float64[]
    mag = Float64[]; speed = Float64[]; xs = Float64[]; ys = Float64[]
    images = [copy(fr.image) for fr in frames]
    for obj in 1:n
        x0, y0 = margin + rand(rng) * (n2 - 2margin), margin + rand(rng) * (n1 - 2margin)
        ra0, dec0 = pix_to_world(calib[1].wcs, [x0, y0])
        θ = 2π * rand(rng)
        v = speed_range[1] + rand(rng) * (speed_range[2] - speed_range[1])   # arcsec/h
        m = mag_range[1] + rand(rng) * (mag_range[2] - mag_range[1])
        # sky position at time t (JD), moving v arcsec/h at position angle θ
        at(t) = let dt_h = (t - epochs[1]) * 24
            (ra0 + v * dt_h * sin(θ) / 3600 / cosd(dec0), dec0 + v * dt_h * cos(θ) / 3600)
        end
        for (k, fr) in enumerate(frames)
            c = calib[k]
            isnan(c.zeropoint) && continue
            half = fr.exptime / 2 / 86400
            sky_mid = at(epochs[k])
            px = world_to_pix(c.wcs, collect(sky_mid))
            p_start = world_to_pix(c.wcs, collect(at(epochs[k] - half)))
            p_end = world_to_pix(c.wcs, collect(at(epochs[k] + half)))
            counts = 10^(-0.4 * (m - c.zeropoint)) / _aperture_fraction(c.fwhm, aperture_radius)
            _add_trail!(images[k], p_start, p_end, counts, c.fwhm, fr.gain, rng)
            push!(object, obj); push!(frame, k); push!(ra, sky_mid[1]); push!(dec, sky_mid[2])
            push!(epoch, epochs[k]); push!(mag, m); push!(speed, v); push!(xs, px[1]); push!(ys, px[2])
        end
    end

    mkpath(out_dir)
    paths = map(enumerate(plain)) do (k, path)
        out = joinpath(out_dir, basename(path))
        FITS(out, "w") do f
            write(f, permutedims(images[k]); header=frames[k].header)
        end
        out
    end
    return paths, Table(; object, frame, ra, dec, epoch, mag, speed, x=xs, y=ys)
end

# What aperture_flux measures, in a circle of `radius` pixels, of a unit
# Gaussian of `fwhm` drawn as _add_trail! draws it, smeared along `len` pixels.
function _aperture_fraction(fwhm, radius, len=0.0)
    h = ceil(Int, max(radius, 15.0) + len / 2) + 2
    model = _add_trail!(zeros(2h + 1, 2h + 1), (h + 1.0 - len / 2, h + 1.0), (h + 1.0 + len / 2, h + 1.0), 1.0, fwhm, Inf, Xoshiro(0))
    return aperture_flux(model, h + 1.0, h + 1.0; aperture_radius=radius)
end

# Add `counts` spread as a Gaussian (FWHM `fwhm` px) smeared uniformly
# along the segment from `p_start` to `p_end` (x, y pixels) — the trail an
# object moving during the exposure leaves — plus Poisson noise on what was
# added (Gaussian approximation, variance = signal / gain).
function _add_trail!(image, p_start, p_end, counts::Real, fwhm::Real, gain::Real, rng::AbstractRNG)
    σ = fwhm / (2 * sqrt(2 * log(2)))
    len = hypot(p_end[1] - p_start[1], p_end[2] - p_start[2])
    nsub = max(1, ceil(Int, len / 0.25))              # sub-steps every quarter pixel
    r = ceil(Int, 5σ)
    n1, n2 = size(image)
    xlo = max(1, floor(Int, min(p_start[1], p_end[1])) - r); xhi = min(n2, ceil(Int, max(p_start[1], p_end[1])) + r)
    ylo = max(1, floor(Int, min(p_start[2], p_end[2])) - r); yhi = min(n1, ceil(Int, max(p_start[2], p_end[2])) + r)
    (xlo <= xhi && ylo <= yhi) || return image
    model = zeros(yhi - ylo + 1, xhi - xlo + 1)
    norm = counts / nsub / (2π * σ^2)
    for s in 1:nsub
        f = nsub == 1 ? 0.5 : (s - 1) / (nsub - 1)
        cx = p_start[1] + f * (p_end[1] - p_start[1]); cy = p_start[2] + f * (p_end[2] - p_start[2])
        for (jj, j) in enumerate(xlo:xhi), (ii, i) in enumerate(ylo:yhi)
            model[ii, jj] += norm * exp(-((j - cx)^2 + (i - cy)^2) / (2σ^2))
        end
    end
    for (jj, j) in enumerate(xlo:xhi), (ii, i) in enumerate(ylo:yhi)
        mv = model[ii, jj]
        image[i, j] += mv + sqrt(max(mv, 0.0) / gain) * randn(rng)
    end
    return image
end

# Median FWHM (pixels) of bright, unsaturated, isolated stars in `image`, from
# Gaussian-weighted second moments whose weight is matched to each star (its σ
# the star's at convergence), so a wide PSF is not cut by a fixed box.
function _measure_fwhm(image::AbstractMatrix, mask; max_stars::Integer=500)
    dets = detect_sources(image; threshold=20.0, mask, min_sharpness=0.3)
    n1, n2 = size(image)
    bg = median(image[.!mask])
    xs, ys = collect(dets.xcen), collect(dets.ycen)
    cell = 12.0
    grid = Dict{Tuple{Int,Int},Vector{Int}}()
    for i in eachindex(xs)
        push!(get!(grid, (floor(Int, xs[i] / cell), floor(Int, ys[i] / cell)), Int[]), i)
    end
    function crowded(i, r)
        cx, cy, k = floor(Int, xs[i] / cell), floor(Int, ys[i] / cell), ceil(Int, r / cell)
        for gx in cx-k:cx+k, gy in cy-k:cy+k, j in get(grid, (gx, gy), Int[])
            j != i && hypot(xs[j] - xs[i], ys[j] - ys[i]) < r && return true
        end
        return false
    end
    # detections come in raster order; this one spreads the first max_stars over the frame
    order = sortperm(mod.(eachindex(xs) .* 0.6180339887498949, 1.0))
    σs = Float64[]
    for i in order
        length(σs) >= max_stars && break
        x, y = round(Int, xs[i]), round(Int, ys[i])
        (8 < x <= n2 - 8 && 8 < y <= n1 - 8) || continue
        any(@view mask[y-4:y+4, x-4:x+4]) && continue           # touches a gap or a saturated core
        crowded(i, 12) && continue
        σ = _adaptive_sigma(image, bg, x, y)
        isfinite(σ) || continue
        crowded(i, max(12, 7σ)) && continue
        push!(σs, σ)
    end
    isempty(σs) && error("no star bright and isolated enough to measure the PSF")
    return 2 * sqrt(2 * log(2)) * median(σs)
end

# For a Gaussian of σ, the mean r² under a Gaussian weight of σw is
# 2σ²σw²/(σ² + σw²), which equals σw² when σw = σ; NaN if it runs off the image.
function _adaptive_sigma(image, bg, x, y; iterations=30)
    n1, n2 = size(image)
    σ = 1.5
    for _ in 1:iterations
        h = ceil(Int, 4σ)
        (h < x <= n2 - h && h < y <= n1 - h) || return NaN
        total = r2 = 0.0
        for dy in -h:h, dx in -h:h
            v = (image[y+dy, x+dx] - bg) * exp(-(dx^2 + dy^2) / (2σ^2))
            total += v; r2 += v * (dx^2 + dy^2)
        end
        (total > 0 && r2 > 0) || return NaN
        new = sqrt(r2 / total)
        abs(new - σ) < 1e-3 && return new
        σ = new
    end
    return σ
end

"""
    injection_recovery(candidates, truth; radius=1.5, min_frames=3) -> Table

Score a [`run_pipeline`](@ref) run on [`inject_movers`](@ref) output: a
synthetic object is recovered if one tracklet in `candidates` lies within
`radius` arcsec of its true position in at least `min_frames` frames —
the same frame-by-frame standard the demos apply to real known objects.
Returns one row per object: `object`, `mag`, `speed`, `recovered`,
`tracklet` (the matching tracklet's `id`, or 0).
"""
function injection_recovery(candidates, truth; radius::Real=1.5, min_frames::Integer=3)
    rows = collect(candidates)
    objects = sort(unique(truth.object))
    out_mag = Float64[]; out_speed = Float64[]; recovered = Bool[]; tracklet = Int[]
    for obj in objects
        t = filter(r -> r.object == obj, collect(truth))
        hits = Dict{Int,Int}()
        for r in rows
            # by epoch: the frames may be numbered in another order than the truth's
            k = findfirst(p -> abs(p.epoch - r.epoch) < 1e-5, t)
            k === nothing && continue
            _angular_distance_arcsec(r.ra, r.dec, t[k].ra, t[k].dec) <= radius &&
                (hits[r.id] = get(hits, r.id, 0) + 1)
        end
        best = isempty(hits) ? (0, 0) : findmax(hits)
        push!(out_mag, t[1].mag); push!(out_speed, t[1].speed)
        push!(recovered, best[1] >= min_frames); push!(tracklet, best[1] >= min_frames ? best[2] : 0)
    end
    return Table(object=objects, mag=out_mag, speed=out_speed, recovered=recovered, tracklet=tracklet)
end
