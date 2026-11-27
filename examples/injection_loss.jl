#=
Where a set's synthetic asteroids are lost:

    julia --project=. examples/injection_loss.jl <set folder> <MPC code> <seed>

A diagnostic, not a test. The asteroids are added as telescope_test.jl adds
them (inject_movers, V uniform in L - 2 to L + 0.5, 5-100"/h, the seed
given). For each one: its V - L, its rate, its signal-to-noise on each
frame (its own flux in an aperture of the frame's FWHM, measured as the
injected frame minus the original, over the frame's pixel noise in that
aperture), and whether analyze_set finds it frame by frame (no stacking)
with the defaults, and with neither star_test nor faint_test.
=#
using AsteroidPipeline, FITSIO, Printf, Random, Statistics
const P = AsteroidPipeline

const DIR = ARGS[1]
paths = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(DIR; join=true)))
work = mktempdir()
r = analyze_set(paths; workdir=mkpath(joinpath(work, "original")), extract_to=work, observatory=ARGS[2], name=basename(DIR))
L = r.limiting_mag
injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(L - 2, L + 0.5),
                                speed_range=(5.0, 100.0), rng=Xoshiro(parse(Int, ARGS[3])))
runs = Dict(t => analyze_set(injected; workdir=mkpath(joinpath(work, "run_$t")), extract_to=work, observatory=ARGS[2],
                             name=basename(DIR), stack=false, kw...)
            for (t, kw) in (:defaults => (;), :neither => (star_test=false, faint_test=false)))
found = Dict(t => Set(o.object for o in injection_recovery(runs[t].candidates, truth) if o.recovered) for t in keys(runs))

read_image(p) = FITS(f -> permutedims(Float64.(read(first(h for h in f if h isa ImageHDU && ndims(h) == 2)))), p)
frames = map(zip(paths, injected)) do (p, q)
    a = read_image(p); b = read_image(q)
    mask = P.fill_value_mask(a)
    (signal=b .- a, sky=P._sky_sigma(a, mask), fwhm=P._source_radius(a, mask, 5.0))
end
@printf("%s: L %.2f, %d frames; %d of %d found with the defaults, %d with neither test\n", basename(DIR), L,
        length(paths), length(found[:defaults]), length(unique(truth.object)), length(found[:neither]))
println("object  V-L  rate\"/h  S/N by frame  defaults  neither")
for object in unique(truth.object)
    t = sort(filter(x -> x.object == object, collect(truth)); by=x -> x.epoch)
    snr = map(t) do x
        f = frames[x.frame]
        flux = P.aperture_flux(f.signal, x.x, x.y; aperture_radius=f.fwhm)
        flux / (f.sky * sqrt(pi) * f.fwhm)
    end
    dt = (t[end].epoch - t[1].epoch) * 24
    rate = hypot((t[end].ra - t[1].ra) * cosd(t[1].dec), t[end].dec - t[1].dec) * 3600 / dt
    @printf("%6s  %+5.2f  %6.1f  %s  %8s  %7s\n", object, t[1].mag - L, rate, join((@sprintf("%5.1f", s) for s in snr), " "),
            object in found[:defaults], object in found[:neither])
end
for t in keys(runs)
    println(t, ": ", join(runs[t].warnings, "\n    "))
end
