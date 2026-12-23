"""
    aperture_flux(image, x, y; aperture_radius=5.0, annulus=(10.0, 15.0), mask=nothing) -> Float64

Background-subtracted flux inside a circle of `aperture_radius` pixels at
`(x, y)` (the same `x` = column, `y` = row sense as [`detect_sources`](@ref)'s
`xcen`/`ycen`), with the background taken as the median of the annulus
between `annulus[1]` and `annulus[2]` pixels — local, so a frame's large-scale
background gradients don't leak in. Pixels flagged in `mask` are left out of
both. `NaN` if the aperture leaves the image or its annulus has no valid pixel.
"""
function aperture_flux(image::AbstractMatrix{<:Real}, x::Real, y::Real;
                       aperture_radius::Real=5.0, annulus=(10.0, 15.0),
                       mask::Union{Nothing,AbstractMatrix{Bool}}=nothing)
    px = _aperture_pixels(image, x, y, aperture_radius, annulus, mask)
    px === nothing && return NaN
    return sum(px.inside) - median(px.ring) * length(px.inside)
end

# The valid pixel values inside the aperture and in the background annulus
# around (x, y); `nothing` if the annulus leaves the image or either is empty.
function _aperture_pixels(image, x, y, aperture_radius, annulus, mask)
    n1, n2 = size(image)
    r_out = annulus[2]
    i0, i1 = floor(Int, y - r_out), ceil(Int, y + r_out)
    j0, j1 = floor(Int, x - r_out), ceil(Int, x + r_out)
    (1 <= i0 && i1 <= n1 && 1 <= j0 && j1 <= n2) || return nothing
    inside = Float64[]; ring = Float64[]
    for j in j0:j1, i in i0:i1
        mask === nothing || !mask[i, j] || continue
        r = hypot(j - x, i - y)
        if r <= aperture_radius
            push!(inside, image[i, j])
        elseif annulus[1] <= r <= annulus[2]
            push!(ring, image[i, j])
        end
    end
    (isempty(inside) || isempty(ring)) && return nothing
    return (inside=inside, ring=ring)
end

"""
    photometric_zeropoint(image, wcs, stars; mask=nothing, aperture_radius=5.0,
                          mag_range=(15.0, 20.0), match_radius=1.5) -> (zeropoint, n_stars, scatter)

The magnitude zero point of a frame against reference stars measured in it:
each catalog star in `mag_range` (`stars` with `ra`, `dec`, `gmag`, e.g. from
[`gaia_reference_stars`](@ref)) is matched to the nearest detection within
`match_radius` pixels of its position through `wcs` — which therefore has to
be accurate, i.e. [`refine_wcs`](@ref)'s output for real IASC/PS1 headers —
and `zeropoint = median(gmag + 2.5 log10(aperture_flux))`, after rejecting
3σ outliers. `scatter` is the robust (MAD) spread of the individual stars'
values, a direct measure of how well the frame calibrates.

`mag_range` starts at 15 because brighter stars saturate a PS1 45 s exposure
(their cores are clipped flat — see [`fill_value_mask`](@ref)), and ends at 20
to keep each star's own photon noise small. The catalog band (Gaia G) is not
the frame's (PS1 w for IASC sets), so magnitudes on this zero point are
G-equivalent with a colour term left in — the same convention Astrometrica's
reports use ("21.2 G" in IASC reports), and why reports built on it carry
band `'G'`.

`NaN` zero point (and `n_stars = 0`) if no star matches.
"""
function photometric_zeropoint(image::AbstractMatrix{<:Real}, wcs::WCSTransform, stars;
                               mask::Union{Nothing,AbstractMatrix{Bool}}=nothing,
                               aperture_radius::Real=5.0, mag_range=(15.0, 20.0),
                               match_radius::Real=1.5)
    detections = detect_sources(image; threshold=10.0, mask)
    n1, n2 = size(image)
    det_xy = [(d.xcen, d.ycen) for d in detections]
    grid = _cells(det_xy, match_radius)
    zps = Float64[]
    for s in stars
        (mag_range[1] <= s.gmag <= mag_range[2]) || continue
        x, y = world_to_pix(wcs, Float64[s.ra, s.dec])
        (1 <= x <= n2 && 1 <= y <= n1) || continue
        near = _near(grid, x, y)
        dist, k = isempty(near) ? (Inf, 0) : findmin(hypot(det_xy[j][1] - x, det_xy[j][2] - y) for j in near)
        dist <= match_radius || continue
        i = near[k]
        flux = aperture_flux(image, detections[i].xcen, detections[i].ycen; aperture_radius, mask)
        flux > 0 && push!(zps, s.gmag + 2.5 * log10(flux))
    end
    isempty(zps) && return (zeropoint=NaN, n_stars=0, scatter=NaN)
    keep = trues(length(zps))
    while true
        m = median(zps[keep])
        σ = 1.4826 * median(abs.(zps[keep] .- m))
        new_keep = keep .& (abs.(zps .- m) .<= max(3σ, 1e-6))   # monotone: always terminates
        (new_keep == keep || count(new_keep) < 3) && break
        keep = new_keep
    end
    kept = zps[keep]
    m = median(kept)
    return (zeropoint=m, n_stars=length(kept), scatter=1.4826 * median(abs.(kept .- m)))
end

"""
    candidate_magnitudes(fits_paths, candidates; timestamp_key=nothing,
                         reference_stars=nothing, aperture_radius=5.0, wcs=nothing) -> Vector{Float64}

Calibrated (Gaia G-equivalent) magnitude of every row of `candidates` — an
[`astrometric_calibrate`](@ref) table from a [`run_pipeline`](@ref) call on
the same `fits_paths` — measured on each row's own *raw* frame, not on a
difference image: each frame's WCS is refined ([`refine_wcs`](@ref)) and its
zero point fitted ([`photometric_zeropoint`](@ref)) against Gaia DR3 stars
(`reference_stars`, or fetched once for the first frame's field — a live
network request), then each row's sky position is photometered at its pixel
in that frame. Working from `ra`/`dec` rather than the table's `x`/`y` keeps
this independent of which pixel grid the pipeline linked on. `wcs`, one
solution per frame, is used instead of refining each frame on its own, which
fails where a header is further off than [`refine_wcs`](@ref) searches:
[`analyze_set`](@ref) passes the frames' joint fit.

`NaN` where a row's aperture falls off the frame or measures no positive flux.
Each frame gets its own zero point, so a frame taken through thin cloud
doesn't make an object look fainter. `examples/iasc_demo.jl` compares the
result with Astrometrica's.

Each row's uncertainties come with the magnitudes from the internal
`_measure_candidates`, which [`analyze_set`](@ref) uses: see its `mag_err` and
`pos_err`.
"""
candidate_magnitudes(fits_paths::AbstractVector{<:AbstractString}, candidates; kw...) =
    _measure_candidates(fits_paths, candidates; kw...).mags

# The candidates' magnitudes, their 1σ uncertainties and the limit of the frames
# they are measured on. What lies still under a candidate (a star it passes, a
# galaxy) is taken out: the same aperture is measured where the candidate was
# in the other frames, wherever its tracklet has moved clear of it, and their
# median, scaled by the frames' zero points, is subtracted. A magnitude's
# uncertainty is the aperture's noise as measured in empty places of the frame
# (so it holds the sky's correlations and the annulus' own error), the photons
# of what it holds, through the header's GAIN, else 1, the error of what was
# subtracted, and the zero point's (its stars' scatter over their square root).
# A position's, per axis, is the Cramér–Rao bound for a Gaussian of the frame's
# FWHM on that noise, combined with the frame's astrometric fit (`wcs_err`,
# arcsec per axis, one per frame): the scatter of its stars about the fit,
# which an affine fit leaves the field's distortion in, so a target's position
# carries it as theirs do; then scaled by the frames' stars (_star_error_scales).
function _measure_candidates(fits_paths, candidates; timestamp_key::Union{Nothing,AbstractString}=nothing,
                             reference_stars=nothing, aperture_radius::Real=5.0, wcs=nothing, wcs_err=nothing)
    rows = collect(candidates)
    mags = fill(NaN, length(rows))
    mag_errs = fill(NaN, length(rows))
    pos_errs = fill(NaN, length(rows))
    fwhms = fill(NaN, length(rows))
    limits = Float64[]
    frames = Vector{Any}(nothing, length(fits_paths))
    for (k, path) in enumerate(fits_paths)
        image, header, epoch, gain, exptime = FITS(path, "r") do f
            hdr = read_header(f[1])
            permutedims(Float64.(read(f[1]))), read_header(f[1], String), frame_epoch(hdr; timestamp_key),
            haskey(hdr, "GAIN") ? Float64(hdr["GAIN"]) : 1.0,
            haskey(hdr, "EXPTIME") && hdr["EXPTIME"] isa Real ? Float64(hdr["EXPTIME"]) : 0.0
        end
        mask = fill_value_mask(image)
        frame_wcs = wcs === nothing ? load_wcs(header) : wcs[k]
        reference_stars === nothing &&
            (reference_stars = _field_reference_stars(image, frame_wcs, epoch))
        if wcs === nothing
            refined = refine_wcs(image, frame_wcs, reference_stars; mask)
            refined.refined && (frame_wcs = refined.wcs)
        end
        zp = photometric_zeropoint(image, frame_wcs, reference_stars; mask, aperture_radius)
        isnan(zp.zeropoint) && continue
        fwhm = _source_radius(image, mask, aperture_radius)
        sky = _sky_sigma(image, mask)
        push!(limits, _limiting_magnitude(image, mask, zp.zeropoint, fwhm))
        noise = _empty_aperture_noise(image, mask, aperture_radius)
        isfinite(noise) || (noise = sqrt(pi * aperture_radius^2) * sky)
        frames[k] = (image=image, mask=mask, wcs=frame_wcs, epoch=epoch, gain=gain, exptime=exptime, zeropoint=zp.zeropoint,
                     zp_err=zp.scatter / sqrt(zp.n_stars), fwhm=fwhm, sky=sky, noise=noise,
                     scale=_pixel_scale_arcsec(frame_wcs, size(image)),
                     fit_err=wcs_err === nothing ? 0.0 : wcs_err[k])
    end
    scales = !_STAR_SCALED[] || wcs_err === nothing || reference_stars === nothing ? ones(length(_STAR_SCALE_EDGES) + 1) :
             _star_error_scales(frames, reference_stars; aperture_radius)
    @debug "star error scales" scales
    tracks = Dict{Any,Vector{Int}}()
    for (i, r) in enumerate(rows)
        push!(get!(tracks, r.id, Int[]), i)
    end
    for (i, r) in enumerate(rows)
        f = frames[r.frame]
        f === nothing && continue
        x, y = world_to_pix(f.wcs, Float64[r.ra, r.dec])
        fwhms[i] = f.fwhm * f.scale
        flux = aperture_flux(f.image, x, y; aperture_radius, mask=f.mask)
        isfinite(flux) || continue
        still, still_var = _still_flux(frames, rows, tracks[r.id], r, f, aperture_radius)
        net = flux - still
        net > 0 || continue
        net /= _trail_fraction(frames, rows, tracks[r.id], r, f, aperture_radius)
        mags[i] = f.zeropoint - 2.5 * log10(net)
        snr = net / sqrt(f.noise^2 + max(flux, 0.0) / f.gain + still_var)
        mag_errs[i] = hypot(2.5 / log(10) / snr, f.zp_err)
        σpsf = f.fwhm / (2 * sqrt(2 * log(2)))
        centroid = sqrt(σpsf^2 / (net * f.gain) + 8pi * σpsf^4 * f.sky^2 / net^2)
        bound = centroid * f.scale
        k = f.fit_err > 0 ? scales[searchsortedlast(_STAR_SCALE_EDGES, bound / f.fit_err) + 1] : 1.0
        pos_errs[i] = k * hypot(bound, f.fit_err)
    end
    finite = filter(isfinite, limits)
    return (mags=mags, mag_errs=mag_errs, pos_errs=pos_errs, fwhms=fwhms, limit=isempty(finite) ? NaN : median(finite))
end

# The share of a point source's light in the aperture that row `r` keeps,
# trailed over frame `f`'s exposure at its tracklet's rate (a straight line
# through the tracklet's points): 1 with one point or no exposure time.
function _trail_fraction(frames, rows, track, r, f, aperture_radius)
    (_TRAIL_CORRECTED[] && f.exptime > 0 && length(track) >= 2 && isfinite(f.fwhm)) || return 1.0
    t = [rows[j].epoch for j in track]
    var(t) > 0 || return 1.0
    slope(v) = cov(t, v) / var(t)
    half = f.exptime / 2 / 86400
    p, q = (world_to_pix(f.wcs, Float64[r.ra + s * half * slope([mod(rows[j].ra - r.ra + 180, 360) - 180 for j in track]),
                                         r.dec + s * half * slope([rows[j].dec for j in track])]) for s in (-1, 1))
    len = hypot(q[1] - p[1], q[2] - p[2])
    len < 0.1 && return 1.0
    return _aperture_fraction(f.fwhm, aperture_radius, len) / _aperture_fraction(f.fwhm, aperture_radius)
end

const _TRAIL_CORRECTED = Ref(true)

# The flux that stays at row `r`'s place, in frame `f`'s units, and its variance:
# the median of the aperture there in the other frames, each scaled by its zero
# point, leaving out those where the tracklet (`track`, its rows' indices) is
# within two apertures and a FWHM of it. A tracklet of one point, or one that
# never moves clear, has nothing taken out.
function _still_flux(frames, rows, track, r, f, aperture_radius)
    length(track) >= 2 || return 0.0, 0.0
    t = [frames[rows[j].frame] === nothing ? NaN : frames[rows[j].frame].epoch for j in track]
    ok = isfinite.(t)
    count(ok) >= 2 || return 0.0, 0.0
    t = t[ok]
    ra = [rows[j].ra for j in track][ok]
    dec = [rows[j].dec for j in track][ok]
    line(v) = (b = cov(t, v) / var(t); (b, mean(v) - b * mean(t)))
    (bra, ara), (bdec, adec) = line(ra), line(dec)
    values, variances = Float64[], Float64[]
    for g in frames
        (g === nothing || g === f) && continue
        x, y = world_to_pix(g.wcs, Float64[r.ra, r.dec])
        xo, yo = world_to_pix(g.wcs, Float64[ara + bra * g.epoch, adec + bdec * g.epoch])
        hypot(x - xo, y - yo) >= 2aperture_radius + g.fwhm || continue
        v = aperture_flux(g.image, x, y; aperture_radius, mask=g.mask)
        isfinite(v) || continue
        s = 10^(0.4 * (f.zeropoint - g.zeropoint))
        push!(values, s * v)
        push!(variances, s^2 * (g.noise^2 + max(v, 0.0) / g.gain))
    end
    m = length(values)
    m == 0 && return 0.0, 0.0
    # a median's variance: a mean's for one or two, π/2 times it for more
    return median(values), mean(variances) / m * (m <= 2 ? 1.0 : pi / 2)
end

# The aperture's noise in `image`: the robust scatter of `aperture_flux` at
# places drawn across the frame (fixed, so a frame always gets the same), which
# keeps the sky's pixel-to-pixel correlations and the annulus' error that a
# sum of independent pixels misses, and ignores the places that land on a
# source. `NaN` where fewer than 50 places are measured.
function _empty_aperture_noise(image, mask, aperture_radius; n=400, annulus=(10.0, 15.0))
    rng = Xoshiro(1)
    n1, n2 = size(image)
    edge = ceil(Int, annulus[2]) + 1
    (n1 > 2edge && n2 > 2edge) || return NaN
    values = Float64[]
    for _ in 1:4n
        length(values) >= n && break
        v = aperture_flux(image, rand(rng, edge:n2-edge), rand(rng, edge:n1-edge); aperture_radius, annulus, mask)
        isfinite(v) && push!(values, v)
    end
    length(values) < 50 && return NaN
    return 1.4826 * median(abs.(values .- median(values)))
end

# An aperture of one FWHM holds most of a point source's light and little sky,
# whatever the size of the pixels; `fallback` if no star shows the FWHM.
function _source_radius(image, mask, fallback)
    try
        return _measure_fwhm(image, mask)
    catch
        return fallback
    end
end

# The sky's noise per pixel: the robust spread of the unmasked pixels (NaN if none)
function _sky_sigma(image, mask)
    sky = image[.!mask]
    isempty(sky) && return NaN
    return 1.4826 * median(abs.(sky .- median(sky)))
end

# The magnitude of a source 5σ above the sky's noise in an aperture of
# `aperture_radius`: what this frame can show, from its own noise and zero point.
function _limiting_magnitude(image, mask, zeropoint, aperture_radius)
    sigma = _sky_sigma(image, mask)
    sigma > 0 || return NaN
    return zeropoint - 2.5 * log10(5 * sigma * sqrt(pi) * aperture_radius)
end

"""
    below_limit(candidates, limiting_mag) -> Set{Int}

The tracklet ids in `candidates` whose median magnitude is fainter than
`limiting_mag`, what [`analyze_set`](@ref) returns: nothing a single exposure
can show, so most likely noise lined up by chance. They are worth looking at
last, not to be discarded: a stack of frames can hold what one doesn't.
"""
function below_limit(candidates, limiting_mag::Real)
    isfinite(limiting_mag) || return Set{Int}()
    rows = collect(candidates)
    faint = Set{Int}()
    for id in unique(r.id for r in rows)
        mags = filter(isfinite, [r.mag for r in rows if r.id == id])
        !isempty(mags) && median(mags) > limiting_mag && push!(faint, id)
    end
    return faint
end

# Isolated Gaia stars on the frames, measured as a candidate is, give the
# deviation of their errors over the uncertainty a candidate there would get,
# by the bound's share of it (edges of the bound over the fit's error). Each
# group's deviation, never below 1, scales a candidate's uncertainty in it: on
# every instrument tried the stars ran 1.2-1.5 times their uncertainty where the
# two terms are alike (examples/star_astrometry.jl).
const _STAR_SCALE_EDGES = [0.5, 0.8, 1.25, 2.0]
const _STAR_SCALED = Ref(true)  # off only to measure what the scaling changes

function _star_error_scales(frames, reference_stars; min_points::Integer=60, isolation_arcsec::Real=6.0,
                            match_px::Real=1.5, aperture_radius::Real=5.0)
    zs = [Float64[] for _ in 0:length(_STAR_SCALE_EDGES)]
    sra, sdec = collect(Float64, reference_stars.ra), collect(Float64, reference_stars.dec)
    order = sortperm(sdec)
    lonely = trues(length(sra))
    for (a, i) in enumerate(order), b in a+1:length(order)
        j = order[b]
        sdec[j] - sdec[i] >= isolation_arcsec / 3600 && break
        if _angular_distance_arcsec(sra[i], sdec[i], sra[j], sdec[j]) < isolation_arcsec
            lonely[i] = lonely[j] = false
        end
    end
    for f in frames
        (f === nothing || !(f.fit_err > 0)) && continue
        d = detect_sources(f.image; threshold=5.0, box_size=(5, 5), aperture_radius=3.0, mask=f.mask)
        cells = Dict{Tuple{Int,Int},Vector{Int}}()
        dx, dy = collect(d.xcen), collect(d.ycen)
        for k in eachindex(dx)
            push!(get!(cells, (floor(Int, dx[k] / match_px), floor(Int, dy[k] / match_px)), Int[]), k)
        end
        σpsf = f.fwhm / (2 * sqrt(2 * log(2)))
        for i in findall(lonely)
            x, y = world_to_pix(f.wcs, Float64[sra[i], sdec[i]])
            (1 <= x <= size(f.image, 2) && 1 <= y <= size(f.image, 1)) || continue
            cx, cy = floor(Int, x / match_px), floor(Int, y / match_px)
            best, j = Inf, 0
            for u in cx-1:cx+1, v in cy-1:cy+1, k in get(cells, (u, v), Int[])
                r = hypot(dx[k] - x, dy[k] - y)
                r < best && ((best, j) = (r, k))
            end
            best <= match_px || continue
            net = aperture_flux(f.image, dx[j], dy[j]; aperture_radius, mask=f.mask)
            (isfinite(net) && net > 0) || continue
            crb = sqrt(σpsf^2 / (net * f.gain) + 8pi * σpsf^4 * f.sky^2 / net^2) * f.scale
            err = hypot(crb, f.fit_err)
            ra, dec = pix_to_world(f.wcs, Float64[dx[j], dy[j]])
            z = searchsortedlast(_STAR_SCALE_EDGES, crb / f.fit_err) + 1
            push!(zs[z], (ra - sra[i]) * cosd(sdec[i]) * 3600 / err, (dec - sdec[i]) * 3600 / err)
        end
    end
    return map(zs) do z
        z = filter(v -> abs(v) < 5, z)
        length(z) < 2min_points ? 1.0 : max(1.0, std(z))
    end
end
