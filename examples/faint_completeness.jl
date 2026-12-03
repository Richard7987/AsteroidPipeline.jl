#=
How faint analyze_set finds asteroids, frame by frame and with stacking,
measured on every local Pan-STARRS1 set (IASC):

    julia --project=. examples/faint_completeness.jl

Declared before running:

Sets. The 13 sets in data/real/iasc: XY14_p10, XY15_p01, XY25_p10,
XY26_p01, XY42_p11, XY45_p01, XY45_p10, XY45_p11, XY54_p10, XY72_p01,
XY72_p11, XY73_p00, XY73_p01.

Injected. 100 synthetic asteroids per set with inject_movers, V 21.0 to
23.5 and 5 to 100"/h drawn uniformly, seed 1000 plus the set's place in
that list.

Search. analyze_set with its defaults (stacking on), observatory F51, the
MPC's orbits for identification.

Measured. An injected asteroid is recovered as injection_recovery counts
it. Recovered fractions in bins of 0.25 mag, by the frame-by-frame search
alone (tracklets not in `stacked`) and with stacking; the magnitude where
the fraction falls to 50%, interpolated between bins, for all sets
together and for each; the tracklets found only by stacking that are not
injected.

Changed after the first run stopped at XY72_p11 (inject_movers found no
photometric zero point in one of its frames), before any magnitude bin was
seen: a set whose injection fails, or that analyze_set marks unreliable
(XY14_p10 in that run), is reported and left out. Once inject_movers left such a
frame out instead of stopping, the cache of the two sets it had stopped on
(XY72_p11, XY73_p00) was removed and they were run again. Each set's result is
cached in data/real/faint_completeness.

Run again after inject_movers came to fit the frames together, as analyze_set
does (2026-11-19). On the sets kept aside (docs/src/validation/holdout.md) its
frame-by-frame fits were found up to 33" off, and on these sets 0.8-1.05"
from the joint fit on 5 frames and missing on 1 (XY72_p11): synthetic
asteroids were placed there up to 1" from where the search measures them.
Same sets, seeds and settings; nothing else changed. The second run's
results are cached in data/real/faint_completeness2.

The question it answers: how far past V 22, where Pan-STARRS's own
pipeline stops and IASC's searchers find their objects (Miller et al.
2024, PASP 136, 024502: 0.30 mag fainter on average), this pipeline finds
asteroids.
Run again after the FWHM came to be measured with Gaussian-weighted second
moments matched to each star (2026-11-28). The 7x7 px box it was measured
in held it to about 4.5 px at most: 3.6 px for a star 4 px wide, 4.5 for
one 10 px wide. It sets the photometry's aperture and the frames' limit, a
position's Cramér–Rao bound and the width of the synthetic asteroids.
On these frames it gave 3.8-4.1 px where the stars are 4.7-6.0 px wide.
Same sets, seeds and settings; nothing else changed. Expected: the
synthetic asteroids, now as wide as the stars, found less often at a given
V, so the magnitude of 50% brighter than the second run's, by at most 0.4
mag, frame by frame and with stacking. Cache data/real/faint_completeness3.

Run again after inject_movers came to draw each synthetic asteroid as bright
inside the zero point's 5 px aperture as a star of its magnitude
(2026-11-28). It had put the zero point's counts into the whole Gaussian, of
which a 5 px aperture holds 99% at a FWHM of 4 px and 87% at 5.8: since the
FWHM fix, bright synthetic asteroids came out 0.02-0.26 mag fainter than
drawn, the most on the widest frames (uncertainty_test5). The paragraph
above is wrong in one point: the photometry's aperture is 5 px, not the
FWHM. Same sets, seeds and settings. Expected: the magnitude of 50% fainter
than the third run's (V 21.28 frame by frame, 21.49 with stacking) and not
fainter than the second's (21.72, 21.84). Cache
data/real/faint_completeness4.

Run again after stack_search came to leave out only the tracks within its
matched filter's reach of a masked pixel (3 sigma of the PSF, 1.27 FWHM)
instead of within 3 FWHM (2026-12-01). examples/stack_loss_budget.jl had
found 696 of the 1,100 synthetic asteroids of the fourth run left out by
that test, before any other, at every magnitude; on four sets it left
28-43% of the field unsearched, mostly near the input's blank pixels (the
gaps between the detector's cells). Same sets, seeds and settings; the
frame-by-frame search is unchanged. Expected, the declared criteria: the
magnitude of 50% with stacking at least 0.1 fainter than the fourth run's
(V 21.56), and the stacked tracklets not injected no more than its 4.
Cache data/real/faint_completeness5.

Result: V 21.65 (+0.09) and 7 not injected: neither met. Checked after the
run: of the 3 new, 2020 HW140 is catalogued, one on XY45_p01 moves as the
field's catalogued asteroids do, and one on XY25_p10 (V 22.58, 0.38"
scatter) ends on a patch of extended light beside a masked star, where four
tracks above the threshold met. stack_search dropped tracks through one spot
only among those its other tests had kept, so three fell to the dipole and
elongation tests and the fourth was kept. Run again with the shared-spot
rule applied first, among all tracks above the threshold (2026-12-02). Same
sets, seeds and settings. Expected, declared before running: the magnitude
of 50% with stacking not brighter than V 21.60, and the stacked tracklets
neither injected nor catalogued (analyze_set's known) no more than 2, the
count of such in the fifth run less the one on XY25_p10. Cache
data/real/faint_completeness6.

Result: V 21.65 (met); 3 neither injected nor catalogued: the fifth run's
count less one is 3, not the 2 declared (an arithmetic slip, kept).

Run again with stack_search's `masked_frame` (2026-12-03): a track near a
masked pixel in one frame of 4 or more is scored on the others, against a
threshold measured on scrambled tracks of that kind. Chosen on these 11
sets, from their stacked search's inputs saved once: 216 synthetic
asteroids found and 22 other tracklets before, 252 and 27 with it. These
sets are not a test of it (examples/stack_holdout.jl is); this run
measures the depth it gives. Same sets, seeds and settings. Expected: half
found with stacking at V 21.70 or fainter, and no more than 8 stacked
tracklets neither injected nor catalogued (3 before, plus the 5 more other
tracklets on the saved inputs). Cache data/real/faint_completeness7.

Result: V 21.75 (met); 4 neither injected nor catalogued (met).

Run again (2026-12-03) after stack_search's threshold came to be measured
on the scrambled tracks its tests (bright light, dipole, elongation) keep,
not on all. Chosen on these 11 sets, from their saved inputs: 252
synthetic asteroids found and 27 other tracklets before, 354 and 31 after;
not a test of it (examples/stack_holdout.jl is). Same sets, seeds and
settings. Expected: half found with stacking at V 21.90 or fainter, and no
more than 8 stacked tracklets neither injected nor catalogued (4 before,
plus the 4 more other tracklets on the saved inputs). Cache
data/real/faint_completeness8.

Result: V 21.95 (met); 5 neither injected nor catalogued (met).
=#
using AsteroidPipeline, Printf, Random, Serialization, Statistics

const SETS = ["XY14_p10", "XY15_p01", "XY25_p10", "XY26_p01", "XY42_p11", "XY45_p01", "XY45_p10",
              "XY45_p11", "XY54_p10", "XY72_p01", "XY72_p11", "XY73_p00", "XY73_p01"]
const DATA = joinpath(@__DIR__, "..", "data", "real", "iasc")
const EDGES = 21.0:0.25:23.5

const CACHE = joinpath(@__DIR__, "..", "data", "real", "faint_completeness8")

orbits = read_mpcorb(download_mpcorb())
function measure(k, name)
    paths = sort(filter(f -> endswith(lowercase(f), ".fits"), readdir(joinpath(DATA, name); join=true)))
    work = mktempdir()
    injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(21.0, 23.5),
                                    speed_range=(5.0, 100.0), rng=Xoshiro(1000 + k))
    t0 = time()
    r = analyze_set(injected; workdir=work, extract_to=work, observatory="F51", mpcorb=orbits, name=name)
    all_found = injection_recovery(r.candidates, truth)
    frame = injection_recovery(r.candidates[findall(id -> !(id in r.stacked), r.candidates.id)], truth)
    real = Set(all_found.tracklet[all_found.recovered])
    extra = count(id -> !(id in real), r.stacked)
    unknown = count(id -> !(id in real) && !haskey(r.known, id), r.stacked)
    @printf("%s: %.0f s, limit V %.2f; recovered %d frame by frame, %d with stacking; stacked not injected: %d (not catalogued: %d)\n",
            name, time() - t0, r.limiting_mag, count(frame.recovered), count(all_found.recovered), extra, unknown)
    (name=name, mag=all_found.mag, frame=frame.recovered, stacked=all_found.recovered, extra=extra, unknown=unknown,
     limit=r.limiting_mag, reliable=r.reliable)
end

mkpath(CACHE)
measured = map(enumerate(SETS)) do (k, name)
    cache = joinpath(CACHE, name * ".jls")
    isfile(cache) && return deserialize(cache)
    result = try
        measure(k, name)
    catch e
        (name=name, failed=first(sprint(showerror, e), 200))
    end
    serialize(cache, result)
    result
end
for r in measured
    haskey(r, :failed) && println(r.name, ": left out, ", r.failed)
    haskey(r, :reliable) && !r.reliable && println(r.name, ": left out, marked unreliable by analyze_set")
end
results = filter(r -> !haskey(r, :failed) && r.reliable, measured)

function fractions(mag, found)
    [(lo, count((lo .<= mag .< lo + 0.25)), count(found .& (lo .<= mag .< lo + 0.25))) for lo in EDGES[1:end-1]]
end

function v50(mag, found)
    f = [(lo + 0.125, n == 0 ? NaN : k / n) for (lo, n, k) in fractions(mag, found)]
    for i in 1:length(f)-1
        a, b = f[i], f[i+1]
        a[2] >= 0.5 > b[2] && return a[1] + (a[2] - 0.5) / (a[2] - b[2]) * (b[1] - a[1])
    end
    return NaN
end

mag = reduce(vcat, [r.mag for r in results])
frame = reduce(vcat, [r.frame for r in results])
stacked = reduce(vcat, [r.stacked for r in results])
println("\nV bin          injected  frame by frame  with stacking")
for ((lo, n, k1), (_, _, k2)) in zip(fractions(mag, frame), fractions(mag, stacked))
    @printf("%.2f-%.2f   %8d  %7d (%3.0f%%)  %7d (%3.0f%%)\n", lo, lo + 0.25, n, k1, 100k1 / n, k2, 100k2 / n)
end
@printf("50%% recovered at V %.2f frame by frame, V %.2f with stacking\n", v50(mag, frame), v50(mag, stacked))
println("\nset        limit  V50 frame  V50 stacking  stacked not injected  not catalogued")
for r in results
    @printf("%-9s  %5.2f  %9.2f  %12.2f  %20d  %d\n", r.name, r.limit, v50(r.mag, r.frame), v50(r.mag, r.stacked), r.extra, r.unknown)
end
