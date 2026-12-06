#=
Whether a filter matched to trails finds long trails the difference
search misses, at the same rate of peaks on empty sky:

    julia --project=. examples/trail_filter_test.jl

Declared before running (2026-12-06):

trail_loss_budget.jl showed most fast synthetic asteroids whose trail is
4 FWHM or longer never detected in enough frames: 116 of 509 at 4-8 FWHM,
19 of 195 at 8-16. The difference search (detect_sources) takes a peak
pixel above 6 sigma; a trail spreads the same light along its length.
This measures, before anything is built into the pipeline, what a filter
matched to segments would find instead.

Data: the difference images, masks and injected truth trail_loss_budget.jl
saved for the 11 sets (data/real/trail_cap): 100 synthetic asteroids a set,
V 18 to 21, 100 to 1000"/h, 45 s exposures.

Filter: on each normalized difference (masked pixels set to 0), the
correlation with segments of a Gaussian of the frame's FWHM, normalized to
unit noise (sum of squares 1), of lengths 2, 4, 8 and 16 FWHM shorter
than a trail at pipeline_config's max_speed over the exposure and that
trail's own length, at angles
FWHM / length apart; the map is the most significant of them at each
pixel. Its peaks: local maxima in a box 2 FWHM on a side.

Compared on each frame, at the same number of peaks on empty sky (farther
than trail / 2 + 3 FWHM from every injected position on that frame, and
unmasked): detect_sources as analyze_set calls it (threshold 6, sharpness
0.3), and the filter's peaks above the threshold that leaves as many on
empty sky as detect_sources does. A synthetic asteroid is detected on a
frame when a peak lies within trail / 2 + 2 FWHM of its mid-exposure
position (trail_loss_budget.jl's rule), and counted when detected on at
least 3 frames.

Expected, for the filter to be built into the search: at 4 FWHM or longer,
at least 1.5 times as many synthetic asteroids counted as by detect_sources;
under 4 FWHM, at least 0.98 times. Also reported, not judged: the union of
both, and its peaks on empty sky.

Each set's counts are cached in data/real/trail_filter.

Result: not met. Counted on 3 frames, at 4 FWHM or longer: 135 by
detect_sources, 152 by the filter (1.13 times, 1.5 declared), 165 by the
union; under 4 FWHM 239, 252 (met), 260. Peaks on empty sky: 5,674 each,
10,239 the union. Looked at after the result, not judged: of the 704 at 4
FWHM or longer, 169 lie inside the frame and off the masks on 3 frames or
more; the others cross the field faster than the sequence lasts. Of those
169, detect_sources counts 120, the filter 135, the union 146; under 4
FWHM, of 257, 226, 242 and 247. The filter is not built into the search.
=#
using AsteroidPipeline, FFTW, Printf, Serialization, Statistics, TypedTables
const P = AsteroidPipeline

const SETS = ["XY15_p01", "XY25_p10", "XY26_p01", "XY42_p11", "XY45_p01", "XY45_p10",
              "XY45_p11", "XY54_p10", "XY72_p01", "XY72_p11", "XY73_p01"]
const CAP = joinpath(@__DIR__, "..", "data", "real", "trail_cap")
const CACHE = joinpath(@__DIR__, "..", "data", "real", "trail_filter")
const EXPTIME = 45.0
const NEED = 3

function segment_kernel(len, θ, σ)
    h = ceil(Int, len / 2 + 4σ)
    k = zeros(2h + 1, 2h + 1)
    steps = range(-len / 2, len / 2; length=max(1, ceil(Int, 2len / σ) + 1))
    for j in -h:h, i in -h:h, s in steps
        k[i+h+1, j+h+1] += exp(-((j - s * cos(θ))^2 + (i - s * sin(θ))^2) / (2σ^2))
    end
    return k ./ sqrt(sum(abs2, k))
end

function filter_map(img, mask, fwhm, maxlen)
    d = Float64.(img); mask === nothing || (d[mask] .= 0)
    n1, n2 = size(d)
    σ = fwhm / (2 * sqrt(2 * log(2)))
    lengths = filter(<(maxlen), [2, 4, 8, 16] .* fwhm)
    maxlen > 2fwhm && maxlen < 16fwhm && push!(lengths, maxlen)
    isempty(lengths) && push!(lengths, 2fwhm)
    hmax = ceil(Int, maximum(lengths) / 2 + 4σ)
    m1, m2 = n1 + 2hmax + 1, n2 + 2hmax + 1
    pad = zeros(m1, m2); pad[1:n1, 1:n2] .= d
    D = rfft(pad)
    best = fill(-Inf, n1, n2)
    for len in lengths, θ in range(0, π; length=ceil(Int, π * len / fwhm) + 1)[1:end-1]
        k = segment_kernel(len, θ, σ)
        h = (size(k, 1) - 1) ÷ 2
        kp = zeros(m1, m2)
        for j in -h:h, i in -h:h          # symmetric: correlation is convolution
            kp[mod(i, m1)+1, mod(j, m2)+1] = k[i+h+1, j+h+1]
        end
        c = irfft(D .* rfft(kp), m1)
        best .= max.(best, @view c[1:n1, 1:n2])
    end
    mask === nothing || (best[mask] .= -Inf)
    return best
end

function peaks(M, r)
    n1, n2 = size(M)
    out = Tuple{Float64,Float64,Float64}[]
    for j in 1:n2, i in 1:n1
        v = M[i, j]
        v > 3 || continue
        ok = true
        for jj in max(1, j - r):min(n2, j + r), ii in max(1, i - r):min(n1, i + r)
            (M[ii, jj] > v || (M[ii, jj] == v && (jj, ii) < (j, i))) && (ok = false; break)
        end
        ok && push!(out, (Float64(j), Float64(i), v))
    end
    return out
end

function measure(name)
    c = deserialize(joinpath(CAP, name * ".jls"))
    n = length(c.images)
    epochs = sort(unique(c.truth.epoch))
    cfg = pipeline_config(c.scale; n_frames=n, image_size=size(c.images[1]), epochs=epochs)
    maxlen = cfg.max_speed * EXPTIME / 86400
    objects = sort(unique(c.truth.object))
    trail = Dict(o => first(c.truth.speed[c.truth.object .== o]) * EXPTIME / 3600 / c.scale for o in objects)
    det_cur = Dict(o => 0 for o in objects); det_fil = copy(det_cur); det_uni = copy(det_cur)
    empty_cur = empty_fil = empty_uni = 0
    for k in 1:n
        img, mask = c.images[k], c.masks[k]
        on = [(c.pixels[i]..., trail[c.truth.object[i]], c.truth.object[i]) for i in eachindex(c.truth.object) if c.truth.frame[i] == k]
        sky(x, y) = (mask === nothing || !mask[clamp(round(Int, y), 1, size(img, 1)), clamp(round(Int, x), 1, size(img, 2))]) &&
                    all(p -> hypot(x - p[1], y - p[2]) > p[3] / 2 + 3c.fwhm, on)
        cur = P.detect_sources(Float64.(img); threshold=6.0, mask, min_sharpness=0.3)
        cur_xy = [(d.xcen, d.ycen) for d in cur]
        n_empty = count(p -> sky(p...), cur_xy)
        pk = peaks(filter_map(img, mask, c.fwhm, maxlen), ceil(Int, c.fwhm))
        vals = sort([p[3] for p in pk if sky(p[1], p[2])]; rev=true)
        T = n_empty < length(vals) ? vals[n_empty+1] : 3.0
        fil_xy = [(p[1], p[2]) for p in pk if p[3] > T]
        empty_cur += n_empty
        empty_fil += count(p -> sky(p...), fil_xy)
        empty_uni += count(p -> sky(p...), cur_xy) + count(p -> sky(p...) && !any(q -> hypot(p[1] - q[1], p[2] - q[2]) <= c.fwhm, cur_xy), fil_xy)
        for (x, y, len, o) in on
            r = len / 2 + 2c.fwhm
            a = any(q -> hypot(q[1] - x, q[2] - y) <= r, cur_xy)
            b = any(q -> hypot(q[1] - x, q[2] - y) <= r, fil_xy)
            det_cur[o] += a; det_fil[o] += b; det_uni[o] += a || b
        end
    end
    rows = [(trail_fwhm=trail[o] / c.fwhm, current=det_cur[o] >= NEED, filtered=det_fil[o] >= NEED, union=det_uni[o] >= NEED)
            for o in objects]
    @printf("%s: fwhm %.1f, max trail %.0f px; empty-sky peaks %d current, %d filter, %d union; counted %d, %d, %d\n",
            name, c.fwhm, maxlen, empty_cur, empty_fil, empty_uni, count(r -> r.current, rows), count(r -> r.filtered, rows),
            count(r -> r.union, rows))
    flush(stdout)
    return (name=name, rows=rows, empty=(empty_cur, empty_fil, empty_uni))
end

mkpath(CACHE)
measured = map(SETS) do name
    cache = joinpath(CACHE, name * ".jls")
    isfile(cache) && return deserialize(cache)
    r = measure(name)
    serialize(cache, r)
    r
end
rows = reduce(vcat, [r.rows for r in measured])
println("\ntrail/FWHM   n  current  filter  union")
for (lo, hi) in zip([0, 1, 2, 4, 8, 16], [1, 2, 4, 8, 16, 32])
    s = filter(r -> lo <= r.trail_fwhm < hi, rows)
    isempty(s) && continue
    @printf("%3d-%-3d  %5d  %7d  %6d  %5d\n", lo, hi, length(s), count(r -> r.current, s), count(r -> r.filtered, s), count(r -> r.union, s))
end
e = [sum(r.empty[i] for r in measured) for i in 1:3]
@printf("peaks on empty sky: %d current, %d filter, %d union\n", e...)
long = filter(r -> r.trail_fwhm >= 4, rows); short = filter(r -> r.trail_fwhm < 4, rows)
lc, lf = count(r -> r.current, long), count(r -> r.filtered, long)
sc, sf = count(r -> r.current, short), count(r -> r.filtered, short)
@printf("1. at 4 FWHM or longer, filter %d against %d (at least %.1f): %s\n", lf, lc, 1.5lc, lf >= 1.5lc ? "met" : "not met")
@printf("2. under 4 FWHM, filter %d against %d (at least %.1f): %s\n", sf, sc, 0.98sc, sf >= 0.98sc ? "met" : "not met")
