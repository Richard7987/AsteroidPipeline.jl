#=
Whether a position's uncertainty holds on real stars, where synthetic
asteroids can't tell: they are placed and measured through the same WCS.

    julia --project=. examples/star_astrometry.jl <set folder> ...

A diagnostic, declared before running. Each set's frames are fitted to
Gaia DR3 together, as analyze_set does (refine_wcs_set). Every Gaia star
with no other within 6″ is matched to the nearest detection within 1.5 px,
and its error against Gaia, per axis, is divided by the uncertainty
analyze_set would give a candidate there: the Cramér–Rao bound for a
Gaussian of the frame's FWHM, combined with the fit's scatter over √2. The
deviation of that ratio is given by the bound's share: stars where the
fit's term dominates (bright), where the two are alike, and where the bound
dominates (faint, as most catalogued asteroids are). On ZTF, the catalogued
asteroids' errors against JPL have a deviation of 1.67, synthetic ones'
1.24. If ZTF's faint stars are about as far out, the uncertainty is short
on ZTF frames for anything; if they are near 1, what ZTF's asteroids lack
is their own. Run on ZTF and, as controls, Las Cumbres and DECam r, whose
asteroids hold against JPL.

First run, with the FWHM of the 7x7 px box (2026-11-28), on three ZTF sets
at |b| >= 20° and one at |b| < 10°, two of Las Cumbres and two of DECam r:
where the fit's term dominates, deviations 0.91-1.05; where the two are
alike, 1.18-1.46 on every instrument (ZTF 1.18-1.41, Las Cumbres 1.24 and
1.46); where the bound dominates, 0.72-1.08. ZTF's stars are not further
out than the controls'. Run again on the same sets after the FWHM came to
be measured with moments matched to each star (ZTF 2.1-2.3 px where the box
gave 2.6-2.8); expected: the same pattern, the middle group still above
1.15.
Met: where the fit's term dominates 0.91-1.03, where the two are alike
1.19-1.46 (ZTF 1.19-1.46, Las Cumbres 1.23 and 1.31), where the bound
dominates 0.71-1.09; DECam's r sets, whose bound is always under half the
fit's, 0.96 and 0.99.
=#
using AsteroidPipeline, FITSIO, Printf, Statistics, WCS
const P = AsteroidPipeline

robust(z) = 1.4826 * median(abs.(z .- median(z)))

for dir in ARGS
    paths = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(dir; join=true)))
    out = mktempdir()
    images = Matrix{Float64}[]; masks = BitMatrix[]; wcss = WCSTransform[]; epochs = Float64[]; gains = Float64[]
    for p in paths
        FITS(plain_frame(p; outdir=out)) do f
            h = f[1]
            img = permutedims(Float64.(read(h)))
            blank = .!isfinite.(img); img[blank] .= 0
            hdr = read_header(h)
            push!(images, img); push!(masks, P.fill_value_mask(img) .| blank)
            push!(wcss, P.load_wcs(read_header(h, String))); push!(epochs, frame_epoch(hdr))
            push!(gains, haskey(hdr, "GAIN") ? Float64(hdr["GAIN"]) : 1.0)
        end
    end
    stars = P._field_reference_stars(images[1], wcss[1], epochs[1])
    refined = P.refine_wcs_set(images, wcss, stars; masks)
    sra, sdec = collect(stars.ra), collect(stars.dec)
    lonely = map(eachindex(sra)) do i
        !any(j -> j != i && abs(sdec[j] - sdec[i]) < 6 / 3600 &&
                  P._angular_distance_arcsec(sra[i], sdec[i], sra[j], sdec[j]) < 6, eachindex(sra))
    end
    rows = NamedTuple[]
    for (k, r) in enumerate(refined)
        r.refined || continue
        img, m, w = images[k], masks[k], r.wcs
        scale = P._pixel_scale_arcsec(w, size(img))
        fit_err = r.rms_arcsec / sqrt(2)
        fwhm = P._source_radius(img, m, 5.0)
        sky = P._sky_sigma(img, m)
        σpsf = fwhm / (2 * sqrt(2 * log(2)))
        d = detect_sources(img; threshold=5.0, box_size=(5, 5), aperture_radius=3.0, mask=m)
        dx, dy = collect(d.xcen), collect(d.ycen)
        for i in findall(lonely)
            x, y = world_to_pix(w, Float64[sra[i], sdec[i]])
            (1 <= x <= size(img, 2) && 1 <= y <= size(img, 1)) || continue
            dist, j = isempty(dx) ? (Inf, 0) : findmin(hypot.(dx .- x, dy .- y))
            dist <= 1.5 || continue
            net = aperture_flux(img, dx[j], dy[j]; aperture_radius=5.0, mask=m)
            (isfinite(net) && net > 0) || continue
            crb = sqrt(σpsf^2 / (net * gains[k]) + 8pi * σpsf^4 * sky^2 / net^2) * scale
            ra, dec = pix_to_world(w, Float64[dx[j], dy[j]])
            dra = (ra - sra[i]) * cosd(sdec[i]) * 3600; ddec = (dec - sdec[i]) * 3600
            push!(rows, (crb=crb, fit=fit_err, err=hypot(crb, fit_err), dra=dra, ddec=ddec))
        end
    end
    @printf("%s: %d frames fitted of %d, %d star points; fit scatter per axis %s\"\n", basename(dir),
            count(r -> r.refined, refined), length(refined), length(rows),
            join((@sprintf("%.3f", r.rms_arcsec / sqrt(2)) for r in refined if r.refined), " "))
    for (label, lo, hi) in (("bound under half the fit's", 0.0, 0.5), ("bound 0.5-2 times the fit's", 0.5, 2.0),
                            ("bound over twice the fit's", 2.0, Inf))
        sel = filter(p -> lo <= p.crb / p.fit < hi, rows)
        length(sel) < 10 && (@printf("    %-28s %4d points\n", label, length(sel)); continue)
        z = vcat([p.dra / p.err for p in sel], [p.ddec / p.err for p in sel])
        @printf("    %-28s %4d points, median uncertainty %.3f\", error over it: deviation %.2f (robust %.2f), %.0f%% within 2\n",
                label, length(sel), median([p.err for p in sel]), std(z), robust(z), 100 * mean(abs.(z) .<= 2))
    end
    flush(stdout)
end
