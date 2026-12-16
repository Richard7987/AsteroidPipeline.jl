#=
deep_reference_test.jl again, after its third expectation failed: with the
reference, the stacked search now keeps the sequence's own template and
only the frame-by-frame search differences against the reference.

    julia --project=. examples/deep_reference_test2.jl data
    julia --project=. examples/deep_reference_test2.jl run <set> [<set> ...]
    julia --project=. examples/deep_reference_test2.jl report

Declared before running, 2026-12-15, after seeing deep_reference_test.jl's
results: on its sparse set the stacked search found 1 synthetic asteroid of
27 on the reference's ZOGY significance images, and the frame-by-frame
search 50 against 45; adding the stacked finds without the reference to the
frame-by-frame finds with it would have given about 69 of the 72 found
without the reference.

Sets, from NOIRLab's Astro Data Archive, none used before by either test:
- bulge-d, bulge-e: the 2023-03-18 z sequence of the bulge field
  (selection.txt in data/real/telescopes/decam/), two CCDs (extensions 1-59
  but 9 and deep_reference_test.jl's three) drawn with Xoshiro(18);
- bulge-f: the field's z exposures of the night nearest 2023-03-18, other
  than 2023-03-18 and 2023-03-24, with 5 or more of 30 s or more; 5 spread
  over the night; one more CCD drawn with the same generator;
- sparse-b, sparse-c: the 2023-03-21 r sequence of the sparse field
  (selection.txt), two CCDs (1-59 but 32 and 37) drawn with Xoshiro(18).
References as before: the same field, band and CCD, the first 2 exposures
of 30 s or more of each of the 6 other nights nearest in time.

Each set is searched with analyze_set's defaults (MPC code W84, the MPC's
orbits), without and with `reference_frames`, and with 100 synthetic
asteroids injected (V uniform in L - 2 to L + 0.5, L the set's limit
without a reference, 5-100"/h, seed 200 + the set's number), the same two
ways.

Expected, as before:
1. Over the three bulge sets, the tracklets left unidentified with the
   reference are at most half of those without.
2. Over the three bulge sets, synthetic asteroids found with the reference
   are at least twice those without, and in each bulge set no fewer.
3. On each sparse set, with the reference, synthetic asteroids found at
   least those without less 2, and tracklets left unidentified at most
   those without plus 1.

Result, 2026-12-16 (without -> with the reference; CCDs 7, 56, 51 with the
night 2023-03-09, 19, 3):

    set      frames refs      L   unknown     found   minutes
    bulge-d       5   12  20.08  543   75    2   17   84   31
    bulge-e       5   12  20.17  417   82    5   16   79   34
    bulge-f       5   12  20.20    8   46    1   12   15   31
    sparse-b      5   12  23.62    1    1   72   72    2   15
    sparse-c      5   12  23.56    1    1   70   72    2   14

1. met: 968 -> 203 unknown over the bulge sets.
2. met: 8 -> 45 found over the bulge sets, more in each.
3. met: 72 -> 72 and 70 -> 72 found, 1 -> 1 unknown on each sparse set.
Not expected: on bulge-f, the set with the fewest unidentified tracklets
without the reference, they rose from 8 to 46.

How it was run: bulge-e's first attempt stopped when the Gaia archive,
VizieR and Data Lab all failed; the second ran through. The other sets ran
at their first attempt.
=#
using AsteroidPipeline, Dates, FITSIO, HTTP, JSON, Printf, Random, Serialization

const ROOT = joinpath(@__DIR__, "..", "data", "real", "deep_reference2")
const DECAM = joinpath(@__DIR__, "..", "data", "real", "telescopes", "decam")
const ARCHIVE = "https://astroarchive.noirlab.edu/api"
const SETS = ["bulge-d", "bulge-e", "bulge-f", "sparse-b", "sparse-c"]

fits_in(dir) = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(dir; join=true)))
spread(v, n) = length(v) <= n ? v : v[unique(round.(Int, range(1, length(v); length=n)))]
band(r) = first(split(r["ifilter"]))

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

function references(all, night, b, ext, dir)
    others = unique(r["caldat"] for r in all if band(r) == b && r["caldat"] != night)
    d(n) = abs(Dates.value(Date(n) - Date(night)))
    for n in first(sort(others; by=d), 6), r in first(filter(r -> r["caldat"] == n && band(r) == b, all), 2)
        fetch(r["md5sum"], ext, dir)
    end
end

function draw(rng, k, excluded)
    out = Int[]
    while length(out) < k
        c = rand(rng, 1:59)
        c in excluded || c in out || push!(out, c)
    end
    return out
end

function data()
    selection = Dict(split(l)[1] => split(split(l)[2], ",") for l in eachline(joinpath(DECAM, "selection.txt")))
    used = parse.(Int, last.(split.(readlines(joinpath(@__DIR__, "..", "data", "real", "deep_reference", "ccds.txt")))))
    rng = Xoshiro(18)
    bulge_ccds = draw(rng, 3, union([9], used))
    all = exposures(270.8863, -29.5268)
    for (name, ext) in zip(["bulge-d", "bulge-e"], bulge_ccds)
        foreach(m -> fetch(m, ext, joinpath(ROOT, name, "set")), selection["2023-03-18_z_2709_ccd9"])
        references(all, "2023-03-18", "z", ext, joinpath(ROOT, name, "reference"))
    end
    z = filter(r -> band(r) == "z", all)
    nights = [n for n in unique(r["caldat"] for r in z) if n ∉ ("2023-03-18", "2023-03-24") &&
              count(r -> r["caldat"] == n, z) >= 5]
    night = first(sort(nights; by=n -> abs(Dates.value(Date(n) - Date("2023-03-18")))))
    foreach(r -> fetch(r["md5sum"], bulge_ccds[3], joinpath(ROOT, "bulge-f", "set")),
            spread(filter(r -> r["caldat"] == night, z), 5))
    references(all, night, "z", bulge_ccds[3], joinpath(ROOT, "bulge-f", "reference"))
    sparse_ccds = draw(rng, 2, [32, 37])
    sparse_all = exposures(149.2245, 1.75)
    for (name, ext) in zip(["sparse-b", "sparse-c"], sparse_ccds)
        foreach(m -> fetch(m, ext, joinpath(ROOT, name, "set")), selection["2023-03-21_r_1492_ccd32"])
        references(sparse_all, "2023-03-21", "r", ext, joinpath(ROOT, name, "reference"))
    end
    open(joinpath(ROOT, "ccds.txt"), "w") do io
        println(io, "bulge-d ", bulge_ccds[1], "\nbulge-e ", bulge_ccds[2], "\nbulge-f ", bulge_ccds[3], " ", night,
                "\nsparse-b ", sparse_ccds[1], "\nsparse-c ", sparse_ccds[2])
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
                                    speed_range=(5.0, 100.0), rng=Xoshiro(200 + k))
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
    sparse = filter(r -> startswith(r.name, "sparse"), rs)
    (length(bulge) == 3 && length(sparse) == 2) || return
    u = (sum(r.unknown[1] for r in bulge), sum(r.unknown[2] for r in bulge))
    f = (sum(r.found[1] for r in bulge), sum(r.found[2] for r in bulge))
    println("1. unknown ", u, ": ", u[2] <= u[1] / 2 ? "met" : "not met")
    println("2. found ", f, ": ", f[2] >= 2f[1] && all(r -> r.found[2] >= r.found[1], bulge) ? "met" : "not met")
    ok = all(s -> s.found[2] >= s.found[1] - 2 && s.unknown[2] <= s.unknown[1] + 1, sparse)
    println("3. sparse ", [(s.name, s.found, s.unknown) for s in sparse], ": ", ok ? "met" : "not met")
end

mode = get(ARGS, 1, "")
mode == "data" ? data() : mode == "run" ? foreach(run, ARGS[2:end]) : mode == "report" ? report() :
    error("usage: deep_reference_test2.jl data | run <set>... | report")
