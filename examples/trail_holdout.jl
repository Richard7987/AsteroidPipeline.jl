#=
run_pipeline's trail test, with and without, on the sets kept aside:

    julia --project=. examples/trail_holdout.jl

Declared before running (2026-12-04):

The trail test (a tracklet that trails by 2 FWHM or more in an exposure
must fit that trail in the differences at least as well as a point
source) was chosen on the 11 sets of faint_completeness.jl: there it left
the synthetic asteroids found unchanged at 5 to 100″/h (run 11), found 284
against 285 at 100 to 1000″/h (trail_loss_budget.jl, fourth run), and took
the tracklets neither injected nor catalogued from 15 to 9, the 6 faster
than 210″/h all gone. This measures it on sets it was not chosen on.

Sets: the 12 of docs/src/validation/holdout.md, in data/real/holdout. Each
set gets two injections of 100 synthetic asteroids: fast, V 18.0 to 21.0
and 100 to 1000″/h, seed 6000 plus the set's place in the list; and
faint, V 21.0 to 23.5 and 5 to 100″/h, seed 4000 plus that place (as
stack_holdout.jl). Each injected set goes through analyze_set with its
defaults twice, with the trail test off and on. A set analyze_set marks
unreliable, or whose injection fails, is left out.

Counted: synthetic asteroids found (injection_recovery), and tracklets
neither injected nor matched to a known object by analyze_set, with their
speed (first to last point).

Expected, met if all four hold, both injections summed over the sets:
1. fast synthetic asteroids found with it at least 0.95 times those
   without;
2. faint synthetic asteroids found with it no fewer than without, less 2;
3. tracklets neither injected nor catalogued faster than 210″/h: with it
   no more than a third of those without, rounded up;
4. tracklets neither injected nor catalogued: no more with it than
   without.

Each set's counts are cached in data/real/trail_holdout.

Result (all 12 sets kept; the run was stopped twice by restarts of the
computer and resumed from the cache): fast found 270 with and without
(met); faint found 347 with and without (met); faster than 210″/h, 2 with
against 7 without (met); all, 23 against 28 (met). Not one set found a
synthetic asteroid fewer.
=#
using AsteroidPipeline, Printf, Random, Serialization, Statistics, TypedTables
const P = AsteroidPipeline

const SETS = ["XY02_p00", "XY04_p01", "XY04_p10", "XY04_p11", "XY05_p00", "XY05_p01",
              "XY55_p00", "XY55_p01", "XY55_p10", "XY55_p11", "XY75_p01", "XY75_p10"]
const DATA = joinpath(@__DIR__, "..", "data", "real", "holdout")
const CACHE = joinpath(@__DIR__, "..", "data", "real", "trail_holdout")
const OFF = Ref(false)

@eval P _trail_consistent(t, ts, w, trail::NamedTuple; kw...) =
    Main.OFF[] || invoke(_trail_consistent, Tuple{Any,Any,Any,Any}, t, ts, w, trail; kw...)

const INJECTIONS = (fast=(mag_range=(18.0, 21.0), speed_range=(100.0, 1000.0), seed=6000),
                    faint=(mag_range=(21.0, 23.5), speed_range=(5.0, 100.0), seed=4000))

function speed(c)
    i, j = argmin(c.epoch), argmax(c.epoch)
    return hypot((c.ra[j] - c.ra[i]) * cosd(c.dec[i]), c.dec[j] - c.dec[i]) * 3600 / ((c.epoch[j] - c.epoch[i]) * 24)
end

function measure(k, name, orbits)
    paths = sort(filter(f -> endswith(lowercase(f), ".fits"), readdir(joinpath(DATA, name); join=true)))
    out = Dict{Symbol,Any}(:name => name)
    for (kind, inj) in pairs(INJECTIONS)
        src = mktempdir()
        injected, truth = inject_movers(paths, mkpath(joinpath(src, "injected")); n=100, inj.mag_range,
                                        inj.speed_range, rng=Xoshiro(inj.seed + k))
        for off in (true, false)
            work = mktempdir()
            OFF[] = off
            r = analyze_set(injected; workdir=work, extract_to=work, observatory="F51", mpcorb=orbits, name=name)
            r.reliable || return (name=name, failed="marked unreliable by analyze_set")
            rec = injection_recovery(r.candidates, truth)
            real = Set(rec.tracklet[rec.recovered])
            unknown = [speed(r.candidates[findall(==(id), r.candidates.id)])
                       for id in unique(r.candidates.id) if !(id in real) && !haskey(r.known, id)]
            out[Symbol(kind, off ? "_off" : "_on")] = (found=count(rec.recovered), unknown=unknown)
            rm(work; recursive=true, force=true)
        end
        rm(src; recursive=true, force=true)
    end
    @printf("%s: fast found %d off, %d on; faint found %d off, %d on; unknown %d off, %d on\n", name,
            out[:fast_off].found, out[:fast_on].found, out[:faint_off].found, out[:faint_on].found,
            length(out[:fast_off].unknown) + length(out[:faint_off].unknown),
            length(out[:fast_on].unknown) + length(out[:faint_on].unknown))
    flush(stdout)
    return (; out...)
end

mkpath(CACHE)
orbits = read_mpcorb(download_mpcorb())
measured = map(enumerate(SETS)) do (k, name)
    cache = joinpath(CACHE, name * ".jls")
    isfile(cache) && return deserialize(cache)
    result = try
        measure(k, name, orbits)
    catch e
        return (name=name, failed=first(sprint(showerror, e), 300))   # not cached: run again
    end
    serialize(cache, result)
    result
end
for r in measured
    haskey(r, :failed) && println(r.name, ": left out, ", r.failed)
end
kept = filter(r -> !haskey(r, :failed), measured)
total(key, f) = sum(f(getproperty(r, key)) for r in kept)
println("\nset        fast off  on | faint off  on | unknown >210\"/h off  on | unknown all off  on")
for r in kept
    @printf("%-9s  %8d  %3d | %9d  %3d | %18d  %3d | %15d  %3d\n", r.name, r.fast_off.found, r.fast_on.found,
            r.faint_off.found, r.faint_on.found,
            count(>(210), r.fast_off.unknown) + count(>(210), r.faint_off.unknown),
            count(>(210), r.fast_on.unknown) + count(>(210), r.faint_on.unknown),
            length(r.fast_off.unknown) + length(r.faint_off.unknown), length(r.fast_on.unknown) + length(r.faint_on.unknown))
end
fo, fn = total(:fast_off, x -> x.found), total(:fast_on, x -> x.found)
wo, wn = total(:faint_off, x -> x.found), total(:faint_on, x -> x.found)
uo = total(:fast_off, x -> count(>(210), x.unknown)) + total(:faint_off, x -> count(>(210), x.unknown))
un = total(:fast_on, x -> count(>(210), x.unknown)) + total(:faint_on, x -> count(>(210), x.unknown))
ao = total(:fast_off, x -> length(x.unknown)) + total(:faint_off, x -> length(x.unknown))
an = total(:fast_on, x -> length(x.unknown)) + total(:faint_on, x -> length(x.unknown))
@printf("all        %8d  %3d | %9d  %3d | %18d  %3d | %15d  %3d\n", fo, fn, wo, wn, uo, un, ao, an)
@printf("1. fast found on/off %.3f (at least 0.95): %s\n", fn / fo, fn >= 0.95fo ? "met" : "not met")
@printf("2. faint found %d on, %d off (at least %d): %s\n", wn, wo, wo - 2, wn >= wo - 2 ? "met" : "not met")
@printf("3. unknown faster than 210\"/h %d on, %d off (at most %d): %s\n", un, uo, cld(uo, 3), un <= cld(uo, 3) ? "met" : "not met")
@printf("4. unknown %d on, %d off: %s\n", an, ao, an <= ao ? "met" : "not met")
