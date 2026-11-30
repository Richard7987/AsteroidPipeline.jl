#=
link_nights against HelioLinC on the same astrometry: the tracklets of
examples/linking_test.jl, real only and with its 969 false ones.

    HELIOLINC=<heliolinc2 checkout, built> julia --project=. examples/linking_heliolinc.jl

Declared before running (2026-11-29):

HelioLinC. The C++ heliolinc2 of lsst-dm (commit 1ba7752, 2024-03-20),
built with its Makefile: make_tracklets, heliolinc and link_refine, run in
that order as its README runs them. It is given every point of every
tracklet as a detection (MJD, RA, Dec, observatory P07); a magnitude it
does not use is set to 20. Its defaults are kept but for three, set from
what a survey knows of its own cadence, not from the objects: make_tracklets'
longest interval between two points of a tracklet (-maxtime) is the longest
real tracklet's span rounded up to the hour, since its default of 1.5 h is
shorter than most of these tracklets; heliolinc's fewest nights
(-minobsnights) is 2, as link_nights is asked here; and its reference time
(-mjd) is the window's middle. Its hypotheses of heliocentric distance are
the main-belt grid of its tests (accelmat_mb08a_sp04.txt), as in its README.
The Earth's ephemeris is its own (Earth1day2020s_02a.txt), the observatory
codes the MPC's current list, as P07 is not in its copy.

Measured, as for link_nights. A linkage is right if all its points are of
one real object, wrong otherwise; its nights are the nights its points are
on. An object on 2 nights or more is linked whole if one right linkage holds
a point of each of its tracklets, in part if a right linkage holds some.
link_nights' results are those of linking_test.jl's last run (linking.md).
The wall time of each tool is given.
=#
using AsteroidPipeline, Printf, TypedTables
include("linking_test.jl")

const HL = get(ENV, "HELIOLINC", "")
isdir(HL) || error("set HELIOLINC to a built heliolinc2 checkout")
const BIN = joinpath(HL, "src")
const DATA = joinpath(HL, "tests")
const OBSCODES = joinpath(mktempdir(), "ObsCodes.txt")

# the MPC's list in the space-separated columns heliolinc2 reads
open(OBSCODES, "w") do io
    println(io, "Code  Long.   cos      sin    Name")
    for c in read_obscodes(joinpath(dirname(P.default_mpcorb_path()), "ObsCodes.txt"))
        isfinite(c.lon) && @printf(io, "%s %.5f %.6f %+.6f %s\n", c.code, c.lon, c.rho_cos, c.rho_sin, c.name)
    end
end

nightly_span(t) = (maximum(t.epoch) - minimum(t.epoch)) * 24
const MAXTIME = ceil(maximum(nightly_span(filter(r -> r.id == id, m)) for m in movers for id in unique(m.id)))

function heliolinc(movers, truth, label)
    work = mktempdir()
    owner = String[]
    open(joinpath(work, "dets.csv"), "w") do io
        println(io, "id,MJD,RA,Dec,mag,band,obscode")
        for (night, m) in enumerate(movers), r in m
            push!(owner, truth[(night, r.id)])
            @printf(io, "%d,%.7f,%.7f,%.7f,20.0,V,%s\n", length(owner), r.epoch - 2400000.5, r.ra, r.dec, STATION)
        end
    end
    write(joinpath(work, "colformat.txt"), "IDCOL 1\nMJDCOL 2\nRACOL 3\nDECCOL 4\nMAGCOL 5\nBANDCOL 6\nOBSCODECOL 7\n")
    nightof = Dict(i => n for (i, n) in enumerate(n for (n, m) in enumerate(movers) for _ in m.id))
    epochs = [r.epoch for m in movers for r in m]
    mjdref = (minimum(epochs) + maximum(epochs)) / 2 - 2400000.5
    elapsed = @elapsed cd(work) do
        Base.run(pipeline(`$BIN/make_tracklets -dets dets.csv -colformat colformat.txt -earth $DATA/Earth1day2020s_02a.txt
                      -obscode $OBSCODES -maxtime $MAXTIME -pairdets pairdets.csv -pairs pairs`; stdout=devnull))
        Base.run(pipeline(`$BIN/heliolinc -dets pairdets.csv -pairs pairs -mjd $mjdref -obspos $DATA/Earth1day2020s_02a.txt
                      -heliodist $DATA/accelmat_mb08a_sp04.txt -minobsnights 2 -out all.csv -outsum sum.csv`; stdout=devnull))
        write("lflist", "all.csv sum.csv\n")
        Base.run(pipeline(`$BIN/link_refine -pairdet pairdets.csv -lflist lflist -outfile ref_all.csv -outsum ref_sum.csv`; stdout=devnull))
    end
    linkages = Dict{Int,Vector{Int}}()
    for line in eachline(joinpath(work, "ref_all.csv"))
        startswith(line, "#") && continue
        f = split(line, ',')
        push!(get!(linkages, parse(Int, f[end]), Int[]), parse(Int, f[5]))
    end
    tracklet_of = Dict{Int,Tuple{Int,Int}}()
    k = 0
    for (night, m) in enumerate(movers), r in m
        tracklet_of[k += 1] = (night, r.id)
    end
    per_object = Dict{String,Set{Tuple{Int,Int}}}()
    for (key, d) in truth
        startswith(d, "false") || push!(get!(per_object, d, Set{Tuple{Int,Int}}()), key)
    end
    linkable = Set(d for (d, s) in per_object if length(s) >= 2)
    println("\n", label)
    @printf("%d detections; HelioLinC in %.0f s (make_tracklets -maxtime %.0f h)\n", length(owner), elapsed, MAXTIME)
    complete, partial = Set{String}(), Set{String}()
    counts = Dict((r, l) => 0 for r in (true, false), l in (true, false))
    for (_, pts) in linkages
        names = unique(owner[p] for p in pts)
        right = length(names) == 1 && !startswith(only(names), "false")
        long = length(unique(nightof[p] for p in pts)) >= 3
        counts[(right, long)] += 1
        right || continue
        d = only(names)
        covered = Set(tracklet_of[p] for p in pts)
        covered == per_object[d] ? push!(complete, d) : push!(partial, d)
    end
    setdiff!(partial, complete)
    @printf("%d linkages: on 2 nights %d right, %d wrong; on 3 or more %d right, %d wrong\n", length(linkages),
            counts[(true, false)], counts[(false, false)], counts[(true, true)], counts[(false, true)])
    for k in 2:maximum(length.(values(per_object)))
        group = [d for d in linkable if length(per_object[d]) == k]
        isempty(group) && continue
        @printf("  objects on %d nights: %d, %d whole, %d in part\n", k, length(group), count(in(complete), group),
                count(d -> d in partial, group))
    end
    @printf("objects on 2+ nights: %d whole, %d in part, %d not linked\n", length(complete), length(partial),
            length(setdiff(linkable, complete, partial)))
end

heliolinc(movers, truth, "Real tracklets only")
heliolinc(false_movers, merge(truth, truth_false), "With $FALSE_PER_REAL false tracklets per real one")
