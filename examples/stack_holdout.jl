#=
stack_search with and without `masked_frame`, on the sets kept aside:

    julia --project=. examples/stack_holdout.jl

Declared before running (2026-12-03):

`masked_frame` was chosen on the 11 sets of faint_completeness.jl: with the
stacked search's inputs of those sets saved once, stack_search found 216
synthetic asteroids and 22 other tracklets without it and 252 and 27 with
it, no set fewer (a summed score, tried first, found 124 and 16, and one
threshold for both kinds of track 178 and 22). This measures it on sets it
was not chosen on.

Sets. The 12 of docs/src/validation/holdout.md, in data/real/holdout, with
the injection of holdout_test.jl's depth measurement: 100 per set, V 21.0
to 23.5 and 5 to 100"/h, seed 4000 plus the set's place in the list. A set
analyze_set marks unreliable, or whose injection fails, is left out.

Each set: analyze_set with its defaults; the frames, fits and epochs it
hands its stacked search are kept, and stack_search is run on them as
analyze_set runs it, with `masked_frame` off and on. Counted for each: the
synthetic asteroids found (injection_recovery) and the other tracklets.

Expected, met if all three hold:
1. synthetic asteroids found with it at least 1.08 times those without
   (1.17 on the 11 sets);
2. other tracklets with it no more than 1.3 times those without, plus 1
   (1.23 on the 11 sets);
3. no set with fewer synthetic asteroids found with it.
The other tracklets found only with it are listed, to be looked at after.

Each set's counts are cached in data/real/stack_holdout.

Run again (2026-12-03) after stack_search's threshold came to be measured
on the scrambled tracks its tests (bright light, dipole, elongation) keep,
not on all: chosen on the 11 sets' saved inputs, where stack_search found
252 synthetic asteroids and 27 other tracklets before and 354 and 31 after.
Same sets, injection and steps; cache data/real/stack_holdout2. The other
tracklets are also matched to MPCORB as analyze_set matches its own (15″,
in 3 frames or more). Expected, with `masked_frame` on, against the first
run's 277 found and 9 other: met if all three hold:
1. synthetic asteroids found at least 1.2 times as many (1.40 on the 11);
2. other tracklets no more than 12 (1.3 times 9, plus 1), and those not
   catalogued no more than 12, one per set;
3. no set with fewer synthetic asteroids found than in the first run.

Result: 326 found (1.18 times, not met); 13 other, 7 not catalogued (not
met); no set fewer (met). SkyBoT failed during the run: MPCORB only.

Run again at version 1.8.0 (2026-12-09), unchanged, into a cache of its own
(stack_holdout3): since the run reported, the search's defaults changed (the speed
searched is set by the field and the sequence, with a test of the trail a
fast tracklet must leave; the stacked search scores a track near a mask on
the other frames, and its threshold is measured on the scrambled tracks
that pass its tests; the FWHM, the trail test and the linking were made
faster with the same results). The expectations are not changed.
=#
using AsteroidPipeline, FITSIO, Printf, Random, Serialization, TypedTables
const P = AsteroidPipeline

const SETS = ["XY02_p00", "XY04_p01", "XY04_p10", "XY04_p11", "XY05_p00", "XY05_p01",
              "XY55_p00", "XY55_p01", "XY55_p10", "XY55_p11", "XY75_p01", "XY75_p10"]
const DATA = joinpath(@__DIR__, "..", "data", "real", "holdout")
const CACHE = joinpath(@__DIR__, "..", "data", "real", "stack_holdout3")
const FIRST = joinpath(@__DIR__, "..", "data", "real", "stack_holdout")
const CAPTURED = Ref{Any}(nothing)

# analyze_set's stacked search, keeping what it is given instead of searching
@eval P function _stacked_tracklets(paths, wcss, epochs, found, radius, max_negative)
    Main.CAPTURED[] = (paths=collect(paths), wcss=collect(wcss), epochs=collect(epochs), max_negative=max_negative)
    return Table(id=eltype(found.id)[], frame=eltype(found.frame)[], x=eltype(found.x)[], y=eltype(found.y)[],
                 ra=Float64[], dec=Float64[], epoch=Float64[])
end

function measure(k, name, orbits)
    paths = sort(filter(f -> endswith(lowercase(f), ".fits"), readdir(joinpath(DATA, name); join=true)))
    work = mktempdir()
    injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(21.0, 23.5),
                                    speed_range=(5.0, 100.0), rng=Xoshiro(4000 + k))
    CAPTURED[] = nothing
    r = analyze_set(injected; workdir=work, extract_to=work, observatory="F51", mpcorb=orbits, name=name)
    r.reliable || return (name=name, failed="marked unreliable by analyze_set")
    c = CAPTURED[]
    c === nothing && return (name=name, failed="no stacked search")
    images = [FITS(f -> permutedims(Float64.(read(f[1]))), p, "r") for p in c.paths]
    masks = [fill_value_mask(img) for img in images]
    counts = map((false, true)) do on
        s = stack_search(images, c.wcss, c.epochs; masks, max_negative=c.max_negative, masked_frame=on)
        rec = injection_recovery(s.tracklets, truth)
        real = Set(rec.tracklet[rec.recovered])
        others = [(ra=t.ra, dec=t.dec) for t in s.tracklets[unique(i -> s.tracklets.id[i], eachindex(s.tracklets.id))]
                  if !(t.id in real)]
        known = P._identify_tracklets(s.tracklets, orbits, "F51", min(3, length(c.paths)), String[])
        unknown = length(setdiff(Set(s.tracklets.id), real, keys(known)))
        (found=count(rec.recovered), others=others, unknown=unknown)
    end
    new = [o for o in counts[2].others if !any(p -> hypot((o.ra - p.ra) * cosd(o.dec), o.dec - p.dec) * 3600 < 5,
                                                counts[1].others)]
    @printf("%s: found %d without, %d with; other %d without, %d with\n", name, counts[1].found, counts[2].found,
            length(counts[1].others), length(counts[2].others))
    flush(stdout)
    return (name=name, without=counts[1].found, with=counts[2].found, other_without=length(counts[1].others),
            other_with=length(counts[2].others), unknown_with=counts[2].unknown, new_others=new)
end

mkpath(CACHE)
orbits = read_mpcorb(download_mpcorb())
measured = map(enumerate(SETS)) do (k, name)
    cache = joinpath(CACHE, name * ".jls")
    isfile(cache) && return deserialize(cache)
    result = try
        measure(k, name, orbits)
    catch e
        return (name=name, failed=first(sprint(showerror, e), 200))   # not cached: run again
    end
    serialize(cache, result)
    result
end
for r in measured
    haskey(r, :failed) && println(r.name, ": left out, ", r.failed)
end
kept = filter(r -> !haskey(r, :failed), measured)
println("\nset        found without  with | other without  with")
for r in kept
    @printf("%-9s  %13d  %4d | %13d  %4d\n", r.name, r.without, r.with, r.other_without, r.other_with)
end
f0, f1 = sum(r.without for r in kept), sum(r.with for r in kept)
o0, o1 = sum(r.other_without for r in kept), sum(r.other_with for r in kept)
@printf("all        %13d  %4d | %13d  %4d\n", f0, f1, o0, o1)
@printf("1. found with/without %.2f (at least 1.08): %s\n", f1 / f0, f1 >= 1.08f0 ? "met" : "not met")
@printf("2. other with %d, at most %.1f: %s\n", o1, 1.3o0 + 1, o1 <= 1.3o0 + 1 ? "met" : "not met")
lost = [r.name for r in kept if r.with < r.without]
println("3. sets with fewer found: ", isempty(lost) ? "none, met" : join(lost, ", ") * ", not met")
println("\nother tracklets found only with it (first point):")
for r in kept, o in r.new_others
    @printf("%s  RA %.5f  Dec %.5f\n", r.name, o.ra, o.dec)
end

first = Dict(r.name => r for r in (deserialize(joinpath(FIRST, f)) for f in readdir(FIRST)) if !haskey(r, :failed))
both = filter(r -> haskey(first, r.name), kept)
g0, g1 = sum(first[r.name].with for r in both), sum(r.with for r in both)
u1 = sum(r.unknown_with for r in both)
println("\nagainst the first run, with masked_frame (", length(both), " sets)")
for r in both
    @printf("%-9s  found %3d then, %3d now | other %d then, %d now, %d not catalogued\n", r.name,
            first[r.name].with, r.with, first[r.name].other_with, r.other_with, r.unknown_with)
end
@printf("1. found now/then %.2f (at least 1.2): %s\n", g1 / g0, g1 >= 1.2g0 ? "met" : "not met")
@printf("2. other %d (at most 12), not catalogued %d (at most 12): %s\n", o1, u1,
        o1 <= 12 && u1 <= 12 ? "met" : "not met")
fewer = [r.name for r in both if r.with < first[r.name].with]
println("3. sets with fewer found than then: ", isempty(fewer) ? "none, met" : join(fewer, ", ") * ", not met")
