"""
    tracklet_stamps(images, wcs, candidates; masks=nothing, side=21, fwhm_px=3.0) -> Array{Float32,4}

Cut-outs around candidate points, for a classifier or for vetting by eye.
`candidates` has `frame` (an index into `images`), `x` and `y` (pixels);
`images` are the set's frames as matrices indexed `[y, x]`, `wcs` their
WCSs.

For point `i`, `out[:, :, 1, i]` is its frame's normalized difference
([`stack_difference`](@ref)) and `out[:, :, 2, i]` the frame less its
median, over its robust scatter; both are resampled so that the frame's
FWHM spans `fwhm_px` pixels, whatever the instrument's sampling, and
compressed by `asinh`. Masked pixels and pixels off the frame are 0.
"""
function tracklet_stamps(images::AbstractVector{<:AbstractMatrix{<:Real}}, wcs, candidates;
                         masks=nothing, side::Integer=21, fwhm_px::Real=3.0)
    masks = something(masks, [fill_value_mask(im) for im in images])
    diffs, dmasks = stack_difference(images, wcs; masks)
    fwhms = map(images, masks) do im, m
        try
            _measure_fwhm(im, m)
        catch
            NaN
        end
    end
    fallback = any(isfinite, fwhms) ? median(filter(isfinite, fwhms)) : 3.0
    levels = map(images, masks) do im, m
        v = im[.!m]
        isempty(v) && return (0.0, 1.0)
        mid = median(v)
        (mid, max(1.4826 * median(abs.(v .- mid)), eps()))
    end
    out = zeros(Float32, side, side, 2, length(candidates))
    centre = (side + 1) / 2
    for (i, p) in enumerate(candidates)
        k = p.frame
        step = (isfinite(fwhms[k]) ? fwhms[k] : fallback) / fwhm_px
        mid, sigma = levels[k]
        for b in 1:side, a in 1:side
            y = p.y + (a - centre) * step
            x = p.x + (b - centre) * step
            d = _bilinear(diffs[k], dmasks[k], y, x)
            s = _bilinear(images[k], masks[k], y, x)
            out[a, b, 1, i] = isfinite(d) ? Float32(asinh(d)) : 0.0f0
            out[a, b, 2, i] = isfinite(s) ? Float32(asinh((s - mid) / sigma)) : 0.0f0
        end
    end
    return out
end

