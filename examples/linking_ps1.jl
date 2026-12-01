#=
Tests link_nights on the pipeline's own output: Pan-STARRS1 images of the
same asteroids on five nights, each night's frames searched by analyze_set,
and every tracklet it found, known or not, linked without names.

    julia --project=. examples/linking_ps1.jl

Declared before running:

Nights. MJD 55088, 55094, 55098, 55102 and 55104 (2009-09-17 to 2009-10-03):
the nights within 16 days on which the Pan-STARRS1 archive has 3 or more r
exposures of the skycell at RA 0, Dec 0, near opposition then, found by
listing the archive's single exposures (warps) along the ecliptic.

Objects. SkyBoT's objects within 1 degree of RA 0, Dec 0 seen from F51 on
MJD 55096.5, with V 20.5 or brighter; 40 of them, drawn with Xoshiro(1).

Images. For each object and night, JPL Horizons' position, and the warps of
one skycell and filter that contain it, 3 or more that night (the skycell
with the most); a 1200 x 1200 pixel (5') cutout of each, centred on the
object's position at their mean time. An object and night with no such
warps is skipped.

Changed after the first sets were fetched, before any was linked: a
skycell holds exposures of overlapping pointings, and some cutouts were
all or nearly all blank. A cutout is kept if half or more of its central
200 x 200 pixels (50") and of all of it are valid (the gaps between the
detector's cells leave 7-12% blank: 90% was asked first and refused
good cutouts), and a set is searched with 3 or more kept. The first run
also found analyze_set failing on images whose blank pixels are NaN; with
that fixed in the package, the run was repeated.

Search. analyze_set on each object and night's cutouts, observatory F51,
its defaults (SkyBoT identifies). Each night's tracklets from all cutouts
together; a tracklet with a point within 1" of another's at the same epoch
is a copy, from overlapping cutouts, and is dropped.

Linking. link_nights with its defaults (sigma 0.5", 15 days, 3 sigma),
linkages of 2 nights or more kept, reported apart from those of 3 or more.

Measured. A linkage is right if its tracklets were all identified as one
object, wrong if as two or more, or as one and some not identified;
linkages of unidentified tracklets only are listed. Each object identified
on 2 nights or more: all its tracklets linked together, in part, or not.

The first run fetches the images into data/real/linking_ps1 and caches each
set's result there; SkyBoT, Gaia and JPL Horizons are asked live.
=#
using AsteroidPipeline, FITSIO, HTTP, Printf, Random, Serialization, Statistics, TypedTables
const P = AsteroidPipeline

const NIGHTS = [55088, 55094, 55098, 55102, 55104]
const MID = 55096.5
const N_OBJECTS = 40
const DATA_DIR = joinpath(@__DIR__, "..", "data", "real", "linking_ps1")
const PS1 = "https://ps1images.stsci.edu/cgi-bin"

jd(mjd) = mjd + 2400000.5

function positions(name)
    command = occursin(r"^\d{4} [A-Z]{2}\d*$", name) ? "DES=$name;" : "$name;"
    query = Dict("COMMAND" => "'$command'", "EPHEM_TYPE" => "OBSERVER", "CENTER" => "'F51@399'",
                 "TIME_TYPE" => "UT", "QUANTITIES" => "'1'", "ANG_FORMAT" => "DEG", "CSV_FORMAT" => "YES",
                 "OBJ_DATA" => "NO")
    mjds = sort(vcat(NIGHTS .+ 0.4, NIGHTS .+ 0.6))
    table = P._horizons_table(only(P._horizons(query, [@sprintf("%.6f", jd(m)) for m in mjds])))
    table === nothing && return nothing
    rows = [split(l, ',') for l in split(strip(table), '\n')]
    length(rows) == length(mjds) || return nothing
    return (mjd=mjds, ra=[parse(Float64, r[4]) for r in rows], dec=[parse(Float64, r[5]) for r in rows])
end

function at(pos, mjd)
    i = findfirst(m -> m >= mjd, pos.mjd)
    i = clamp(something(i, length(pos.mjd)), 2, length(pos.mjd))
    w = (mjd - pos.mjd[i-1]) / (pos.mjd[i] - pos.mjd[i-1])
    dra = mod(pos.ra[i] - pos.ra[i-1] + 180, 360) - 180
    return mod(pos.ra[i-1] + w * dra, 360), pos.dec[i-1] + w * (pos.dec[i] - pos.dec[i-1])
end

function warps(ra, dec, night)
    text = String(HTTP.get("$PS1/ps1filenames.py"; query=Dict("ra" => string(ra), "dec" => string(dec),
                                                               "filters" => "grizy", "type" => "warp")).body)
    rows = [split(l) for l in split(strip(text), '\n')[2:end]]
    rows = filter(r -> floor(Int, parse(Float64, r[6])) == night && r[10] == "0", rows)
    groups = Dict{Tuple{String,String,String},Vector{Any}}()
    for r in rows
        push!(get!(groups, (r[1], r[2], r[5]), Any[]), (mjd=parse(Float64, r[6]), file=r[8]))
    end
    isempty(groups) && return nothing
    best = sort(collect(groups); by=g -> (-length(g[2]), g[1]))[1][2]
    return length(best) >= 3 ? sort(best; by=w -> w.mjd) : nothing
end

function fetch_set(dir, pos, night)
    done = joinpath(dir, "done")
    isfile(done) && return true
    mkpath(dir)
    ra, dec = at(pos, night + 0.5)
    ws = warps(ra, dec, night)
    ws === nothing && (write(done, "none"); return true)
    ra, dec = at(pos, mean(w.mjd for w in ws))
    for (k, w) in enumerate(ws)
        path = joinpath(dir, @sprintf("frame_%d.fits", k))
        body = HTTP.get("$PS1/fitscut.cgi"; query=Dict("red" => w.file, "ra" => string(ra), "dec" => string(dec),
                                                        "size" => "1200", "format" => "fits")).body
        write(path, body)
    end
    write(done, "ok")
    return true
end

# a skycell holds exposures of overlapping pointings, some missing the object
function covers(path)
    a = FITS(io -> read(io[1]), path)
    c = size(a) .÷ 2
    centre = a[c[1]-99:c[1]+100, c[2]-99:c[2]+100]
    return mean(isfinite, centre) >= 0.5 && mean(isfinite, a) >= 0.5
end

function analyzed(dir)
    cache = joinpath(dir, "result.jls")
    isfile(cache) && return deserialize(cache)
    read(joinpath(dir, "done"), String) == "ok" || return nothing
    frames = filter(covers, sort(filter(f -> endswith(f, ".fits"), readdir(dir; join=true))))
    length(frames) >= 3 || (serialize(cache, nothing); return nothing)
    s = analyze_set(frames; workdir=joinpath(dir, "work"), observatory="F51", name=basename(dir))
    r = (reliable=s.reliable, candidates=s.candidates, known=s.known, warnings=s.warnings,
         expected=[e.name for e in s.expected])
    serialize(cache, r)
    return r
end

mkpath(DATA_DIR)
found = P._skybot_matches((ra=0.0, dec=0.0, epoch=jd(MID)), 1.0; observatory="F51")
pool = sort([m.name for m in found if m.mv <= 20.5])
objects = sort(shuffle(Xoshiro(1), pool)[1:N_OBJECTS])
@printf("%d objects within 1 deg with V <= 20.5; %d drawn\n", length(pool), length(objects))

sets = Dict{Tuple{String,Int},Any}()
for name in objects
    pos = positions(name)
    pos === nothing && (println("no Horizons ephemeris: ", name); continue)
    for night in NIGHTS
        dir = joinpath(DATA_DIR, replace(name, r"[^A-Za-z0-9]" => "_") * "_$night")
        fetch_set(dir, pos, night)
        r = try
            analyzed(dir)
        catch e
            println("failed: ", basename(dir), " ", sprint(showerror, e)[1:min(end, 200)])
            nothing
        end
        r === nothing || (sets[(name, night)] = r)
    end
end
@printf("%d sets searched (%d reliable) of %d objects x %d nights\n", length(sets),
        count(r -> r.reliable, values(sets)), length(objects), length(NIGHTS))

# each night's tracklets, copies from overlapping cutouts dropped
truth = Dict{Tuple{Int,Int},String}()
movers = map(enumerate(NIGHTS)) do (k, night)
    rows = (id=Int[], ra=Float64[], dec=Float64[], epoch=Float64[])
    for ((name, n), r) in sort(collect(sets); by=first)
        n == night && r.reliable || continue
        for id in unique(r.candidates.id)
            pts = filter(p -> p.id == id, r.candidates)
            copy = any(zip(rows.ra, rows.dec, rows.epoch)) do (ra, dec, e)
                any(p -> abs(p.epoch - e) < 1e-5 && P._angular_distance_arcsec(p.ra, p.dec, ra, dec) < 1, pts)
            end
            copy && continue
            new = length(truth) + 1
            truth[(k, new)] = get(r.known, id, "?")
            for p in pts
                push!(rows.id, new); push!(rows.ra, p.ra); push!(rows.dec, p.dec); push!(rows.epoch, p.epoch)
            end
        end
    end
    Table(rows)
end
per_object = Dict{String,Set{Int}}()
for ((night, _), name) in truth
    name == "?" || push!(get!(per_object, name, Set{Int}()), night)
end
linkable = Set(n for (n, s) in per_object if length(s) >= 2)
@printf("%d tracklets (%d unidentified) on %d nights; %d objects identified, %d on 2 nights or more (%d on 3 or more)\n",
        length(truth), count(==("?"), values(truth)), length(NIGHTS), length(per_object), length(linkable),
        count(n -> length(per_object[n]) >= 3, linkable))
for n in sort(collect(linkable))
    @printf("  %-22s nights %s\n", n, join(sort(collect(per_object[n])), ","))
end

elapsed = @elapsed linkages = link_nights(movers, "F51"; min_nights=2)
kind(l) = (names = unique(truth[(t.night, t.id)] for t in l.tracklets);
           names == ["?"] ? :unidentified : length(names) == 1 ? :right : :wrong)
kinds = kind.(linkages)
for (l, k) in zip(linkages, kinds)
    k == :right && continue
    @printf("%s: %s  rms %.2f\"\n", k, join(["$(t.night):$(truth[(t.night, t.id)])" for t in l.tracklets], ", "), l.orbit.rms)
end
for span in (2, 3)
    sel = [span == 2 ? length(l.tracklets) == 2 : length(l.tracklets) >= 3 for l in linkages]
    @printf("on %s nights: %d right, %d wrong, %d unidentified\n", span == 2 ? "2" : "3 or more",
            count(sel .& (kinds .== :right)), count(sel .& (kinds .== :wrong)), count(sel .& (kinds .== :unidentified)))
end
@printf("%d linkages in %.0f s; %d points left out, in %d linkages\n", length(linkages), elapsed,
        sum(l -> length(l.dropped), linkages; init=0), count(l -> !isempty(l.dropped), linkages))
named = Dict(only(unique(truth[(t.night, t.id)] for t in l.tracklets)) => length(l.tracklets)
             for (l, k) in zip(linkages, kinds) if k == :right)
for span in (2, 3)
    group = [n for n in linkable if (span == 2 ? length(per_object[n]) == 2 : length(per_object[n]) >= 3)]
    complete = count(n -> get(named, n, 0) == length(per_object[n]), group)
    partial = count(n -> 0 < get(named, n, 0) < length(per_object[n]), group)
    @printf("objects on %s nights: %d, %d all linked, %d in part, %d not\n", span == 2 ? "2" : "3 or more",
            length(group), complete, partial, length(group) - complete - partial)
end
missed = sort([n for n in linkable if get(named, n, 0) < length(per_object[n])])
isempty(missed) || println("not all linked: ", join(missed, ", "))
rms = [l.orbit.rms for (l, k) in zip(linkages, kinds) if k == :right]
isempty(rms) || @printf("orbit rms of the right linkages: median %.2f\", max %.2f\"\n", median(rms), maximum(rms))
