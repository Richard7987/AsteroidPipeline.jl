#=
Whether a deep reference of other nights (analyze_set's `reference_frames`,
differenced by ZOGY in stack_difference) lowers the false tracklets of a
crowded field without losing asteroids, and leaves a sparse field as it was:

    julia --project=. examples/deep_reference_test.jl data
    julia --project=. examples/deep_reference_test.jl run <set> [<set> ...]
    julia --project=. examples/deep_reference_test.jl report

Declared before running, 2026-12-12, after developing the change on DECam
2023-03-18_z_2709_ccd9 (the bulge set of validation/telescopes.md; there
679 tracklets left unidentified and 1 of 100 synthetic asteroids found
without a reference, 234 and 14 with one). That set is not one of these.

Sets, from NOIRLab's Astro Data Archive (InstCal images), drawn before any
was looked at:
- bulge-a, bulge-b: the 2023-03-18 z sequence of that field
  (selection.txt in data/real/telescopes/decam/), two CCDs (extensions 1-59
  but 9) drawn with Xoshiro(17);
- bulge-c: the same field's z exposures of 2023-03-24, 5 spread over the
  night as telescope_data.jl takes them, one more CCD drawn with the same
  generator;
- sparse: data/real/telescopes/decam/2023-03-21_r_1492_ccd32, as it is.
References: for each set, the same field's exposures in the same band from
the 6 other nights nearest in time, the first 2 of 30 s or more of each
night, the same CCD.

Each set is searched with analyze_set's defaults (MPC code W84, the MPC's
orbits), without and with `reference_frames`; and with 100 synthetic
asteroids injected (inject_movers, V uniform in L - 2 to L + 0.5 with L the
set's limit without a reference, 5-100"/h, seed 100 + the set's number),
the same two ways.

Expected:
1. Over the three bulge sets, the tracklets left unidentified with the
   reference are at most half of those without.
2. Over the three bulge sets, synthetic asteroids found with the reference
   are at least twice those without, and in each bulge set no fewer.
3. On the sparse set, with the reference, synthetic asteroids found at
   least those without less 2, and tracklets left unidentified at most
   those without plus 1.
The time of each search is reported.

Result, 2026-12-15 (without -> with the reference):

    set      frames refs      L   unknown     found   minutes
    bulge-a       5   12  20.53  946   93    6    9  127   35
    bulge-b       5   12  20.02 2311  169    1   14   65   52
    bulge-c       5   12  19.86    5    4    1   11    5   24
    sparse        5   12  23.57    1    0   72   51    2   16

1. met: 3262 -> 266 unknown over the bulge sets.
2. met: 8 -> 34 found over the bulge sets, more in each.
3. not met: on the sparse set 51 found with the reference against 72
   without.

How it was run, not as planned: Gaia's services failed for a day (ESA
refusing or timing out, VizieR and NOIRLab's Data Lab unreachable), so
each set was retried until its search started, and bulge-c's Gaia stars
were fetched into the cache with curl, splitting by magnitude the queries
ESA timed out; that cache may lack up to 0.7% of the stars fainter than
G 16.5 (an earlier fill of nearly the same cone had 121913 of the 122782
ESA counted).
=#
using AsteroidPipeline, Dates, FITSIO, HTTP, JSON, Printf, Random, Serialization

const ROOT = joinpath(@__DIR__, "..", "data", "real", "deep_reference")
const DECAM = joinpath(@__DIR__, "..", "data", "real", "telescopes", "decam")
const ARCHIVE = "https://astroarchive.noirlab.edu/api"
const SETS = ["bulge-a", "bulge-b", "bulge-c", "sparse"]

fits_in(dir) = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(dir; join=true)))
spread(v, n) = length(v) <= n ? v : v[unique(round.(Int, range(1, length(v); length=n)))]

function exposures(ra, dec)
    body = JSON.json(Dict("outfields" => ["md5sum", "caldat", "dateobs_min", "ifilter", "exposure"],
        "search" => [["instrument", "decam"], ["proc_type", "instcal"], ["prod_type", "image"], ["obs_type", "object"],
                     ["ra_center", ra - 0.05, ra + 0.05], ["dec_center", dec - 0.05, dec + 0.05]]))
    found = JSON.parse(String(HTTP.post("$ARCHIVE/adv_search/find/?limit=10000", ["Content-Type" => "application/json"],
                                        body; retry=true, retries=6, readtimeout=900).body))[2:end]
    return sort(filter(r -> r["exposure"] >= 30, found); by=r -> r["dateobs_min"])
end

function fetch(md5, ext, dir)
    out = joinpath(mkpath(dir), md5 * ".fits")
    isfile(out) && return out
    write(out * ".part", HTTP.get("$ARCHIVE/retrieve/$md5/?hdus=0,$ext"; retry=true, retries=6, readtimeout=600).body)
    mv(out * ".part", out)
    return out
end

band(r) = first(split(r["ifilter"]))

function references(all, night, b, ext, dir)
    others = unique(r["caldat"] for r in all if band(r) == b && r["caldat"] != night)
    d(n) = abs(Dates.value(Date(n) - Date(night)))
    for n in first(sort(others; by=d), 6), r in first(filter(r -> r["caldat"] == n && band(r) == b, all), 2)
        fetch(r["md5sum"], ext, dir)
    end
end

function data()
    bulge = Dict(split(l)[1] => split(split(l)[2], ",") for l in eachline(joinpath(DECAM, "selection.txt")))["2023-03-18_z_2709_ccd9"]
    rng = Xoshiro(17)
    ccds = Int[]
    while length(ccds) < 3
        c = rand(rng, 1:59)
        c == 9 || c in ccds || push!(ccds, c)
    end
    all = exposures(270.8863, -29.5268)
    for (name, ext) in zip(["bulge-a", "bulge-b"], ccds)
        foreach(m -> fetch(m, ext, joinpath(ROOT, name, "set")), bulge)
        references(all, "2023-03-18", "z", ext, joinpath(ROOT, name, "reference"))
    end
    night = filter(r -> r["caldat"] == "2023-03-24" && band(r) == "z", all)
    foreach(r -> fetch(r["md5sum"], ccds[3], joinpath(ROOT, "bulge-c", "set")), spread(night, 5))
    references(all, "2023-03-24", "z", ccds[3], joinpath(ROOT, "bulge-c", "reference"))
    sparse = joinpath(ROOT, "sparse")
    mkpath(joinpath(sparse, "set"))
    for f in fits_in(joinpath(DECAM, "2023-03-21_r_1492_ccd32"))
        cp(f, joinpath(sparse, "set", basename(f)); force=true)
    end
    references(exposures(149.2245, 1.75), "2023-03-21", "r", 32, joinpath(sparse, "reference"))
    open(joinpath(ROOT, "ccds.txt"), "w") do io
        println(io, "bulge-a ", ccds[1], "\nbulge-b ", ccds[2], "\nbulge-c ", ccds[3], "\nsparse 32")
    end
end

function search(paths, refs, orbits)
    work = mktempdir()
    t = time()
    r = analyze_set(paths; workdir=work, extract_to=work, observatory="W84", mpcorb=orbits, reference_frames=refs)
    return r, time() - t
end

function run(name)
    k = findfirst(==(name), SETS)
    paths = fits_in(joinpath(ROOT, name, "set"))
    refs = fits_in(joinpath(ROOT, name, "reference"))
    orbits = read_mpcorb(download_mpcorb())
    plain, tp = search(paths, nothing, orbits)
    deep, td = search(paths, refs, orbits)
    L = plain.limiting_mag
    work = mktempdir()
    injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(L - 2, L + 0.5),
                                    speed_range=(5.0, 100.0), rng=Xoshiro(100 + k))
    found(r) = count(injection_recovery(r.candidates, truth).recovered)
    ip, tip = search(injected, nothing, orbits)
    id, tid = search(injected, refs, orbits)
    result = (name=name, frames=length(paths), references=length(refs), limit=L, reliable=(plain.reliable, deep.reliable),
              unknown=(length(plain.unknown_ids), length(deep.unknown_ids)), found=(found(ip), found(id)),
              seconds=(tp, td, tip, tid), warnings=(plain.warnings, deep.warnings))
    serialize(joinpath(ROOT, name * ".jls"), result)
    println(result.name, ": unknown ", result.unknown, ", found ", result.found, ", seconds ", round.(Int, result.seconds))
end

function report()
    rs = [deserialize(joinpath(ROOT, s * ".jls")) for s in SETS if isfile(joinpath(ROOT, s * ".jls"))]
    @printf("%-8s %6s %4s %6s %9s %9s %9s\n", "set", "frames", "refs", "L", "unknown", "found", "minutes")
    for r in rs
        @printf("%-8s %6d %4d %6.2f %4d %4d %4d %4d %4.0f %4.0f\n", r.name, r.frames, r.references, r.limit, r.unknown...,
                r.found..., r.seconds[1] / 60, r.seconds[2] / 60)
    end
    bulge = filter(r -> startswith(r.name, "bulge"), rs)
    length(bulge) == 3 || return
    u = (sum(r.unknown[1] for r in bulge), sum(r.unknown[2] for r in bulge))
    f = (sum(r.found[1] for r in bulge), sum(r.found[2] for r in bulge))
    println("1. unknown ", u, ": ", u[2] <= u[1] / 2 ? "met" : "not met")
    println("2. found ", f, ": ", f[2] >= 2f[1] && all(r -> r.found[2] >= r.found[1], bulge) ? "met" : "not met")
    s = only(filter(r -> r.name == "sparse", rs))
    println("3. sparse found ", s.found, " unknown ", s.unknown, ": ",
            s.found[2] >= s.found[1] - 2 && s.unknown[2] <= s.unknown[1] + 1 ? "met" : "not met")
end

mode = get(ARGS, 1, "")
mode == "data" ? data() : mode == "run" ? foreach(run, ARGS[2:end]) : mode == "report" ? report() :
    error("usage: deep_reference_test.jl data | run <set>... | report")
