#=
Analyze a campaign's image sets as they arrive: watch a folder, and each new
set — a .zip of FITS frames, or a sub-folder of them — is analyzed once it
has finished copying, with the MPC's Isolated Tracklet File (candidates
Pan-STARRS already reported are marked) and, if given, digest2. Its report
is written next to it as <set>_MPCReport.txt, and one line per set goes to
campaign_<date>.tsv in the folder: by the end of the day, the day's sets are
analyzed and the ones with candidates to check are listed.

    julia --project=. examples/campaign_watch.jl <folder> <MPC code> [--digest2 <path>] [--every <s>] [--once]

--every: seconds between looks at the folder (default 60); a set counts as
copied when its size has not changed between two looks. --once: analyze
what is there, then stop. The MPC's orbit file and the ITF are downloaded
once a day into ~/.cache/AsteroidPipeline. Sets already analyzed are listed
in <folder>/.campaign_watch and not analyzed again; delete a set's line
there to analyze it again.
=#
using AsteroidPipeline, Dates, Printf

function arguments(args)
    length(args) >= 2 || error("usage: campaign_watch.jl <folder> <MPC code> [--digest2 <path>] [--every <s>] [--once]")
    opts = Dict{String,String}()
    i = 3
    while i <= length(args)
        a = args[i]
        if a == "--once"
            opts["once"] = "yes"; i += 1
        elseif a in ("--digest2", "--every") && i < length(args)
            opts[a[3:end]] = args[i+1]; i += 2
        else
            error("unknown argument $a")
        end
    end
    return abspath(args[1]), uppercase(args[2]), get(opts, "digest2", nothing),
           parse(Float64, get(opts, "every", "60")), haskey(opts, "once")
end

const FOLDER, CODE, DIGEST2, EVERY, ONCE = arguments(ARGS)
isdir(FOLDER) || error("no folder $FOLDER")
const DONE = joinpath(FOLDER, ".campaign_watch")
const WORK = joinpath(homedir(), ".cache", "AsteroidPipeline", "campaign")

is_fits(f) = any(e -> endswith(lowercase(f), e), (".fits", ".fit", ".fts", ".fits.fz"))

# Each candidate set and its size now: .zip files, and sub-folders of 3 FITS frames or more.
function sets_now()
    found = Dict{String,Int}()
    for f in readdir(FOLDER; join=true)
        name = basename(f)
        startswith(name, ".") && continue
        if isfile(f) && endswith(lowercase(name), ".zip")
            found[f] = filesize(f)
        elseif isdir(f)
            frames = filter(is_fits, readdir(f; join=true))
            length(frames) >= 3 && (found[f] = sum(filesize, frames))
        end
    end
    return found
end

done() = isfile(DONE) ? Set(first(split(l, '\t')) for l in eachline(DONE) if !isempty(l)) : Set{String}()

function references()
    mpcorb = try
        read_mpcorb(download_mpcorb())
    catch e
        @warn "no MPC orbit file; known objects from SkyBoT only" exception = e
        nothing
    end
    itf = try
        download_itf()
    catch e
        @warn "no ITF; candidates are not checked against it" exception = e
        nothing
    end
    return (day=Date(now(UTC)), mpcorb=mpcorb, itf=itf)
end

function analyze(source, refs)
    name = basename(source)
    t0 = time()
    r = analyze_set(source; workdir=WORK, extract_to=joinpath(WORK, "extracted"), observatory=CODE,
                    mpcorb=refs.mpcorb, itf=refs.itf, digest2=DIGEST2)
    write(joinpath(FOLDER, "$(r.name)_MPCReport.txt"), r.report)
    verdict = r.report_kind == :unreliable ? "damaged image set" :
              r.report_kind == :blank ? "no new objects" : "CANDIDATES TO CHECK"
    reported = count(id -> haskey(r.itf, id), r.unknown_ids)
    neo = [id for id in r.unknown_ids if haskey(r.digest2, id) && r.digest2[id].neo_score >= 65]
    return (name=name, verdict=verdict, candidates=length(r.unknown_ids), in_itf=reported, neo=neo,
            known=length(r.known), seconds=round(Int, time() - t0))
end

function record(line)
    day = joinpath(FOLDER, "campaign_$(Date(now(UTC))).tsv")
    isfile(day) || write(day, "time\tset\tresult\tcandidates\tin ITF\tNEO digest2>=65\tknown\tseconds\n")
    open(io -> println(io, line), day, "a")
end

refs = references()
seen = Dict{String,Int}()          # size at the last look, of sets not yet analyzed
println("watching $FOLDER for $CODE", ONCE ? " (once)" : ", every $(round(Int, EVERY)) s")
flush(stdout)
while true
    global refs
    Date(now(UTC)) != refs.day && (refs = references())
    now_sizes = sets_now()
    finished = done()
    for (source, size) in sort(collect(now_sizes))
        basename(source) in finished && continue
        if !ONCE && get(seen, source, -1) != size     # still copying, or new: look again
            seen[source] = size
            continue
        end
        delete!(seen, source)
        stamp = Dates.format(now(UTC), "HH:MM:SS")
        line = try
            s = analyze(source, refs)
            @printf("%s %-28s %-20s %d candidates (%d in the ITF), %d known, %d s\n", stamp, s.name, s.verdict,
                    s.candidates, s.in_itf, s.known, s.seconds)
            isempty(s.neo) || println("         digest2 NEO score 65 or more: tracklets ", join(s.neo, ", "))
            join([stamp, s.name, s.verdict, s.candidates, s.in_itf, join(s.neo, ","), s.known, s.seconds], '\t')
        catch e
            msg = first(sprint(showerror, e), 200)
            println(stamp, " ", basename(source), ": FAILED: ", msg)
            join([stamp, basename(source), "FAILED: " * replace(msg, r"\s+" => " "), "", "", "", "", ""], '\t')
        end
        record(line)
        flush(stdout)
        open(io -> println(io, basename(source), '\t', stamp), DONE, "a")
    end
    ONCE && break
    sleep(EVERY)
end
