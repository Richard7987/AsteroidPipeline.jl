"""
    stack_difference(images, wcss; masks=nothing, min_valid::Integer=3,
                     bright_star_sigma::Real=50.0, bright_star_radius::Integer=4,
                     halo_factor::Real=3.0, noise_box::Integer=128, subpixel::Bool=false,
                     reference=nothing) -> (differences, masks)

Difference each frame of a short same-field sequence against the
per-pixel median of the whole sequence — a numerical version of the
"blink" a human does in Astrometrica, for sequences with no separate
deep reference stack (an IASC image set is 4 exposures of one field,
nothing else). Anything static (stars, galaxies) is in the median and
subtracts away; a moving object is at a different position in each frame,
so the median at any one position barely contains it, and it survives in
that frame's difference only.

`images` are `(y, x)`-ordered matrices (as [`detect_sources`](@ref)
takes), `wcss` their solutions, used only to align the frames: each frame
is shifted onto the first frame's pixel grid by the whole-pixel offset
its WCS implies at the image centre (frames of one sequence dither by a
few pixels; only *relative* WCS accuracy matters here, not absolute).
`masks` (`true` = invalid, e.g. from [`fill_value_mask`](@ref)) excludes
pixels from the median; a pixel needs at least `min_valid` valid frames
(3, so the median of a 4-frame set still out-votes one frame's mover).

Before taking the median each frame is background-subtracted and scaled
to a common flux level, fitted from bright pixels, since transparency
changes between exposures. Whole-pixel alignment and changing seeing still
leave residuals around bright stars, so each connected region where the
median exceeds `bright_star_sigma` times the difference noise is masked out
to `bright_star_radius` plus `halo_factor` times its own equivalent radius
(`sqrt(area / π)`): a brighter star has a wider halo too.

Each difference is divided by its own *local* noise, a robust (MAD)
estimate in `noise_box`-pixel boxes, so it is a significance map like
ZOGY's `S_corr` and [`detect_sources`](@ref)'s `threshold` means the same
everywhere, even where detector cells differ in noise.

`subpixel=true` aligns by the WCS's *fractional* offsets instead, with
bilinear interpolation both ways. Off by default: on objects injected into
IASC sets it halved the spurious tracklets near bright stars but recovered
5-9% fewer objects, as interpolation smooths faint ones too.

`reference`, a deep image of the same field from other nights on the first
frame's grid (`NaN` where it has no data; see [`deep_reference`](@ref)),
replaces the sequence's median: each frame, scaled to it, is differenced
against it by ZOGY ([`zogy_subtract`](@ref)), whose `S_corr` matches the
two PSFs and allows for the registration's error about stars, and that is
the difference image, normalized as above. A source in every frame of the
sequence, which the median takes for static, then stands out too; in a
crowded field the seeing's change between frames, which leaves the median
residuals around every star, is matched.

Returns each frame's normalized difference image, in that frame's
**own** pixel grid (so its own WCS still applies to detections on it),
and each frame's mask of pixels with no valid difference.
"""
function stack_difference(images::AbstractVector{<:AbstractMatrix{<:Real}}, wcss;
                          masks=nothing, min_valid::Integer=3,
                          bright_star_sigma::Real=50.0, bright_star_radius::Integer=4,
                          halo_factor::Real=3.0, noise_box::Integer=128, subpixel::Bool=false,
                          reference=nothing)
    n = length(images)
    reference === nothing || !subpixel || throw(ArgumentError("`reference` aligns by whole pixels; subpixel=true does not apply"))
    n >= min_valid || throw(ArgumentError("stack_difference needs at least min_valid=$min_valid frames, got $n"))
    length(wcss) == n || throw(ArgumentError("images and wcss must have the same length"))
    masks === nothing && (masks = [falses(size(img)) for img in images])
    n1, n2 = size(images[1])

    # whole-pixel shift of each frame relative to frame 1, at frame 1's centre
    centre = [n2 / 2, n1 / 2]
    sky = pix_to_world(wcss[1], centre)
    fshifts = [world_to_pix(w, sky) .- centre for w in wcss]                # (dx, dy), fractional
    shifts = [round.(Int, f) for f in fshifts]

    backgrounds = [median(img[.!m]) for (img, m) in zip(images, masks)]
    # frame k, background-subtracted, sampled on frame 1's grid (NaN = invalid)
    aligned = [fill(NaN, n1, n2) for _ in 1:n]
    for k in 1:n
        dx, dy = shifts[k]; img = images[k]; m = masks[k]
        nk1, nk2 = size(img)
        fdx, fdy = fshifts[k]
        for j in 1:n2, i in 1:n1
            if subpixel
                v = _bilinear(img, m, i + fdy, j + fdx)
                isnan(v) || (aligned[k][i, j] = v - backgrounds[k])
            else
                ii, jj = i + dy, j + dx
                (1 <= ii <= nk1 && 1 <= jj <= nk2 && !m[ii, jj]) || continue
                aligned[k][i, j] = img[ii, jj] - backgrounds[k]
            end
        end
    end

    if reference === nothing
        scales = _flux_scales(aligned, _nanmedian_stack(aligned, min_valid))
        template = _nanmedian_stack([a ./ s for (a, s) in zip(aligned, scales)], min_valid)
    else
        template = reference .- median(filter(!isnan, reference))
        scales = _flux_scales(aligned, template)
    end

    differences = Matrix{Float64}[]
    out_masks = BitMatrix[]
    for k in 1:n
        dx, dy = shifts[k]; img = images[k]
        nk1, nk2 = size(img)
        diff = zeros(nk1, nk2)
        invalid = trues(nk1, nk2)
        fdx, fdy = fshifts[k]
        proper = reference === nothing ? nothing : _proper_difference(aligned[k], scales[k] .* template)
        for jj in 1:nk2, ii in 1:nk1
            if proper !== nothing
                i, j = ii - dy, jj - dx
                (1 <= i <= n1 && 1 <= j <= n2) || continue
                (isnan(proper[i, j]) || masks[k][ii, jj]) && continue
                diff[ii, jj] = proper[i, j]
                invalid[ii, jj] = false
                continue
            elseif subpixel
                t = _bilinear(template, nothing, ii - fdy, jj - fdx)
            else
                i, j = ii - dy, jj - dx
                (1 <= i <= n1 && 1 <= j <= n2) || continue
                t = template[i, j]
            end
            (isnan(t) || masks[k][ii, jj]) && continue
            diff[ii, jj] = img[ii, jj] - backgrounds[k] - scales[k] * t
            invalid[ii, jj] = false
        end
        dvalid = diff[.!invalid]
        dnoise = isempty(dvalid) ? 0.0 : 1.4826 * median(abs.(dvalid .- median(dvalid)))
        if proper !== nothing
            # the mask's level is in the template's units, as the plain difference's noise is
            plain = filter(!isnan, aligned[k] .- scales[k] .* template)
            dnoise = isempty(plain) ? 0.0 : 1.4826 * median(abs.(plain .- median(plain)))
        end
        _mask_bright!(invalid, template, shifts[k], scales[k] * bright_star_sigma * dnoise,
                      bright_star_radius, halo_factor)
        diff[invalid] .= 0.0
        push!(differences, diff ./ _local_noise(diff, invalid, noise_box))
        push!(out_masks, invalid)
    end
    return differences, out_masks
end

# ZOGY's `S_corr` of `new` against `ref` (background-subtracted,
# same grid, NaN = invalid), NaN where either is invalid.
function _proper_difference(new, ref)
    bad = isnan.(new) .| isnan.(ref)
    n = ifelse.(bad, 0.0, new); r = ifelse.(bad, 0.0, ref)
    noise(a) = 1.4826 * median(abs.(a[.!bad] .- median(a[.!bad])))
    _, S = zogy_subtract(n, r; psf_n=estimate_psf(n), psf_r=estimate_psf(r), sigma_n=noise(n), sigma_r=noise(r),
                         n_sources=detect_sources(n; threshold=10.0, mask=bad),
                         r_sources=detect_sources(r; threshold=10.0, mask=bad))
    S[bad] .= NaN
    return S
end

# Each frame's flux scale against `template`, from pixels clearly on stars in it.
function _flux_scales(aligned, template)
    tvalid = filter(!isnan, template)
    tnoise = 1.4826 * median(abs.(tvalid .- median(tvalid)))
    bright = .!isnan.(template) .& (template .> 20 * tnoise)
    return map(aligned) do a
        sel = bright .& .!isnan.(a)
        count(sel) < 20 ? 1.0 : median(a[sel] ./ template[sel])
    end
end

function _nanmedian_stack(stack, min_valid::Integer)
    n1, n2 = size(stack[1])
    out = fill(NaN, n1, n2)
    buf = Float64[]
    for j in 1:n2, i in 1:n1
        empty!(buf)
        for a in stack
            v = a[i, j]
            isnan(v) || push!(buf, v)
        end
        length(buf) >= min_valid && (out[i, j] = median!(buf))
    end
    return out
end

# Mask (in frame k's own grid) a disk around every connected region of
# `template` brighter than `level`: radius `radius` plus `halo_factor`
# times the region's equivalent radius (see `stack_difference`).
function _mask_bright!(invalid, template, shift, level::Real, radius::Integer, halo_factor::Real)
    level > 0 || return invalid
    dx, dy = shift
    nk1, nk2 = size(invalid)
    for (ci, cj, area) in _bright_regions(template, level)
        r = radius + halo_factor * sqrt(area / π)
        ii, jj = ci + dy, cj + dx
        for j in max(1, floor(Int, jj - r)):min(nk2, ceil(Int, jj + r)),
            i in max(1, floor(Int, ii - r)):min(nk1, ceil(Int, ii + r))
            hypot(i - ii, j - jj) <= r && (invalid[i, j] = true)
        end
    end
    return invalid
end

# Connected (4-neighbour) regions of `template` above `level`, as
# (centroid row, centroid column, area in pixels). NaN never counts as
# above, so a saturated core masked out of the template leaves a ring —
# its area still grows with the star's brightness, which is what matters.
function _bright_regions(template::AbstractMatrix, level::Real)
    n1, n2 = size(template)
    seen = falses(n1, n2)
    regions = Tuple{Float64,Float64,Int}[]
    stack = Tuple{Int,Int}[]
    for j in 1:n2, i in 1:n1
        (seen[i, j] || !(template[i, j] > level)) && continue
        seen[i, j] = true
        push!(stack, (i, j))
        si = sj = 0.0
        area = 0
        while !isempty(stack)
            a, b = pop!(stack)
            si += a; sj += b; area += 1
            for (p, q) in ((a + 1, b), (a - 1, b), (a, b + 1), (a, b - 1))
                (1 <= p <= n1 && 1 <= q <= n2 && !seen[p, q] && template[p, q] > level) || continue
                seen[p, q] = true
                push!(stack, (p, q))
            end
        end
        push!(regions, (si / area, sj / area, area))
    end
    return regions
end

# Robust per-box noise of `diff` over its valid pixels, as a full-size map
# (each pixel takes its box's value; boxes with too few valid pixels take
# the whole frame's).
function _local_noise(diff::AbstractMatrix, invalid::AbstractMatrix{Bool}, box::Integer)
    n1, n2 = size(diff)
    mad_sigma(v) = 1.4826 * median(abs.(v .- median(v)))
    valid_all = diff[.!invalid]
    fallback = isempty(valid_all) ? 1.0 : mad_sigma(valid_all)
    fallback > 0 || (fallback = 1.0)
    noise = fill(fallback, n1, n2)
    for j0 in 1:box:n2, i0 in 1:box:n1
        is, js = i0:min(n1, i0 + box - 1), j0:min(n2, j0 + box - 1)
        v = [diff[i, j] for i in is, j in js if !invalid[i, j]]
        length(v) >= box^2 ÷ 4 || continue
        # Floored: a nearly constant box has a near-zero MAD, and dividing by it
        # blows the normalized difference up to ~1e15.
        noise[is, js] .= max(mad_sigma(v), fallback / 2)
    end
    return noise
end

"""
    _merge_clusters(detections, radius, max_extent) -> table

Resolve groups of detections that sit within `radius` pixels of one
another (chained: a group is a connected component) in one frame. On a
difference image a slow moving object stands alone, but two kinds of
real signal fragment into groups of peaks:

- a fast object's **trail**, which breaks into several peaks (~24 px at
  480"/h in a 45 s exposure), none at its centre;
- extended **junk** — a satellite trail hundreds of pixels long, the
  residual ring of a saturated star.

A group no wider than `max_extent` pixels (largest separation between
its members) becomes **one** detection at its flux-weighted centroid —
the trail's midpoint, i.e. the object's mid-exposure position — with the
group's summed flux. Wider groups are dropped. Single detections pass
unchanged.

Merging costs isolated objects almost nothing: on a typical difference
image a lone object expects ~0.05 chance neighbours within 15 px.
"""
function _merge_clusters(detections, radius::Real, max_extent::Real)
    n = length(detections)
    n == 0 && return detections
    xy = [_position(d) for d in detections]
    # connected components by union-find over pairs within `radius`
    parent = collect(1:n)
    root(i) = (while parent[i] != i; parent[i] = parent[parent[i]]; i = parent[i]; end; i)
    for i in 1:n, j in i+1:n
        hypot(xy[i][1] - xy[j][1], xy[i][2] - xy[j][2]) <= radius || continue
        parent[root(i)] = root(j)
    end
    groups = Dict{Int,Vector{Int}}()
    for i in 1:n
        push!(get!(groups, root(i), Int[]), i)
    end

    keep = Int[]                         # singletons, untouched
    merged = eltype(detections)[]
    for members in values(groups)
        if length(members) == 1
            push!(keep, members[1])
            continue
        end
        extent = maximum(hypot(xy[i][1] - xy[j][1], xy[i][2] - xy[j][2]) for i in members, j in members)
        extent <= max_extent || continue   # too long for a trail: junk
        push!(merged, _merged_detection(detections, xy, members))
    end
    out = detections[sort(keep)]
    return isempty(merged) ? out : vcat(out, Table(merged))
end

# One detection standing for a trail's fragments: flux-weighted centroid
# (fragments with negative flux weigh nothing), summed flux, errors in
# quadrature, the brightest fragment's peak and the sharpest one's sharpness.
function _merged_detection(detections, xy, members)
    d = detections[members]
    w = [max(f, 0.0) for f in d.flux]
    total = sum(w)
    total > 0 || (w = ones(length(members)); total = length(members))
    xc = sum(w .* first.(xy[members])) / total
    yc = sum(w .* last.(xy[members])) / total
    return (x=round(Int, xc), y=round(Int, yc), peak=maximum(d.peak), flux=sum(d.flux),
            flux_err=sqrt(sum(abs2, d.flux_err)), xcen=xc, ycen=yc, sharpness=maximum(d.sharpness))
end

# Bilinear interpolation of `A` at fractional (row, column) `(y, x)`; NaN
# outside `A`, or when any of the four neighbours is NaN or flagged in
# `mask` (pass `nothing` for none).
function _bilinear(A::AbstractMatrix, mask, y::Real, x::Real)
    n1, n2 = size(A)
    (1 <= y <= n1 && 1 <= x <= n2) || return NaN
    # the cell's lower corner, kept one short of the last row/column so a
    # point exactly on the far edge still has a cell (with weight 1 on it)
    i0, j0 = min(floor(Int, y), n1 - 1), min(floor(Int, x), n2 - 1)
    fy, fx = y - i0, x - j0
    v00, v10, v01, v11 = A[i0, j0], A[i0+1, j0], A[i0, j0+1], A[i0+1, j0+1]
    if mask !== nothing && (mask[i0, j0] || mask[i0+1, j0] || mask[i0, j0+1] || mask[i0+1, j0+1])
        return NaN
    end
    return (1 - fy) * (1 - fx) * v00 + fy * (1 - fx) * v10 + (1 - fy) * fx * v01 + fy * fx * v11
end
