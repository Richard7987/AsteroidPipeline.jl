#=
Whether scaling a position's uncertainty by the frames' own stars
(_star_error_scales in src/calibrated_photometry.jl) makes it the size of
the errors made, on ZTF, where catalogued asteroids against JPL ran 1.84
times theirs (docs/src/validation/telescopes.md), and elsewhere:

    julia --project=. examples/position_uncertainty_test.jl data
    julia --project=. examples/position_uncertainty_test.jl run [set ...]
    julia --project=. examples/position_uncertainty_test.jl report

Declared before running, 2026-12-16, after developing the scaling on the 14
sets of data/real/telescopes/ (ZTF, Las Cumbres, DECam r): on their isolated
Gaia stars, measured as a candidate is, errors over the uncertainty had a
deviation of 0.8-1.1 where the astrometric fit's term dominates, 1.1-1.5
where it and the Cramér-Rao bound are alike, and 0.35-1.1 where the bound
dominates. The deviation of each of five groups (the bound over the fit's
error: under 0.5, 0.5-0.8, 0.8-1.25, 1.25-2, over 2), never below 1, scales
a candidate's uncertainty in it. On those sets' catalogued asteroids it
would take the deviation against JPL on ZTF from 1.84 to 1.47 (23 points),
on Las Cumbres from 1.05 to 0.86 (31), and leave DECam's (12). The errors on
ZTF were as large along the motion as across it (1.75 and 1.89).

Sets. ZTF, chosen as examples/telescope_data.jl chooses them but on the
nights of November 2023 (JD 2460249.5 to 2460279.5, none used before): a
field in one filter on one night with 4 or more exposures spanning 10 min
to 3 h, within 15 deg of the ecliptic, |b| >= 20 deg; 20 sequences drawn with
Xoshiro(21), and for each a quadrant (CCD 1-16, quadrant 1-4) drawn with the
same generator; 5 exposures by number as there. Kept in
data/real/position_uncertainty/ztf/.

Search. analyze_set with its defaults (stacking on), MPC code I41, the MPC's
orbits; then the same with the scaling off, to measure what it changes on
the same points; then with 100 synthetic asteroids injected (V uniform in
L - 2 to L + 0.5, 5-100"/h, seed 300 plus the set's place), scaling on. A
set analyze_set marks unreliable, or that fails, is reported and left out.

Measured. Every point of every catalogued asteroid identified, against JPL
Horizons' astrometric position from I41, over pos_err, with and without
the scaling; every point of an injected asteroid found, against its true
position, over pos_err.

Expected:
1. catalogued against JPL with the scaling: deviation at most 1.5, and
   closer to 1 than without on the same points; judged only on 40 points
   or more, else reported as too few;
2. injected: deviation at most 1.5 and 90% or more within 2;
3. examples/telescope_test.jl run again on its 15 sets (a tenth run, cache
   data/real/telescope_test10, seeds as in the ninth): its expectations 4
   and 5 met on every instrument, and none of those deviations below 0.8;
4. examples/uncertainty_test.jl run again on its Pan-STARRS1 sets (cache
   data/real/uncertainty_test8): the positions' deviation and robust
   deviation between 0.8 and 1.25.

Result, 2026-12-17. Of the 20 sequences, 2 (f0472_c03_q1, f0369_c05_q3)
were left out because IRSA served fewer than 4 exposures; 18 were searched,
none marked unreliable.
1. met: 150 points of 33 catalogued asteroids, deviation 1.00 (robust
   0.83); without the scaling 1.23 (robust 0.94).
2. met: 2587 injected points, deviation 1.16 (robust 0.84), 92% within 2.
3. met: injected ZTF 1.09 (93% within 2), Las Cumbres 1.19 (92%), DECam
   1.24 (92%); catalogued against JPL ZTF 1.44 (23 points), Las Cumbres
   0.87 (31), DECam 1.33 (8).
4. met: 1906 points, deviation 1.16, robust 0.87, 94% within 2.
Not expected: without the scaling the new ZTF sets ran 1.23, not the 1.84
of the 23 points that motivated the change (6 objects). DECam had 8
catalogued points against JPL where the ninth run had 12; the scaling does
not change what is identified, and why was not traced.

How it was run: two sets (f0421_c06_q2, f0472_c01_q4) failed in the first
pass when Gaia's TAP service answered with a web page instead of a table;
both ran again unchanged at their first retry, after the other sets.
=#
using AsteroidPipeline, CSV, Dates, FITSIO, HTTP, Printf, Random, Serialization, Statistics
const P = AsteroidPipeline

const ROOT = joinpath(@__DIR__, "..", "data", "real", "position_uncertainty")
const DATA = joinpath(ROOT, "ztf")
const IRSA = "https://irsa.ipac.caltech.edu/ibe"
const CODE = "I41"
const PROGRESS = joinpath(homedir(), ".claude", "progress", "p4-ztf")

galactic_latitude(ra, dec) = asind(sind(dec) * sind(27.12825) + cosd(dec) * cosd(27.12825) * cosd(ra - 192.85948))
ecliptic_latitude(ra, dec) = asind(sind(dec) * cosd(23.4393) - cosd(dec) * sind(23.4393) * sind(ra))
spread(v, n) = length(v) <= n ? v : v[unique(round.(Int, range(1, length(v); length=n)))]
fits_in(dir) = sort(filter(f -> occursin(r"\.fits(\.fz)?$"i, f), readdir(dir; join=true)))
robust(z) = 1.4826 * median(abs.(z .- median(z)))

function irsa_query(where; columns="ra,dec,field,ccdid,qid,filtercode,obsjd,filefracday,maglimit")
    url = IRSA * "/search/ztf/products/sci?" *
          HTTP.URIs.escapeuri(Dict("WHERE" => where, "COLUMNS" => columns, "ct" => "csv"))
    body = String(HTTP.get(url; retry=true, retries=6, readtimeout=600).body)
    startswith(body, "<?xml") && error("IRSA: " * first(body, 300))
    CSV.File(IOBuffer(body))
end

function data()
    rows = NamedTuple[]
    for jd in 2460249.5:1:2460279.5
        for r in irsa_query("obsjd BETWEEN $jd AND $(jd + 1) AND ccdid=1 AND qid=1")
            push!(rows, (night=jd, field=r.field, filter=String(r.filtercode), obsjd=r.obsjd, ra=r.ra, dec=r.dec))
        end
    end
    groups = Dict{Tuple,Vector{NamedTuple}}()
    for r in rows
        push!(get!(groups, (r.night, r.field, r.filter), NamedTuple[]), r)
    end
    pool = NamedTuple[]
    for (key, g) in sort(collect(groups); by=first)
        t = sort([r.obsjd for r in g])
        span = (t[end] - t[1]) * 24
        (length(t) >= 4 && 1 / 6 <= span <= 3) || continue
        ra, dec = g[1].ra, g[1].dec
        (abs(ecliptic_latitude(ra, dec)) <= 15 && abs(galactic_latitude(ra, dec)) >= 20) || continue
        push!(pool, (night=key[1], field=key[2], filter=key[3], n=length(t), span=span))
    end
    println(length(pool), " sequences")
    rng = Xoshiro(21)
    chosen = [merge(s, (ccd=rand(rng, 1:16), qid=rand(rng, 1:4))) for s in pool[randperm(rng, length(pool))[1:20]]]
    mkpath(DATA)
    open(joinpath(DATA, "selection.txt"), "w") do io
        for s in chosen
            q = irsa_query("obsjd BETWEEN $(s.night) AND $(s.night + 1) AND field=$(s.field) AND ccdid=$(s.ccd) " *
                           "AND qid=$(s.qid) AND filtercode='$(s.filter)'")
            exposures = spread(sort(collect(q); by=r -> r.obsjd), 5)
            name = @sprintf("f%04d_c%02d_q%d_%s_%d", s.field, s.ccd, s.qid, s.filter, Int(s.night - 0.5))
            @printf(io, "%s night %.1f n %d span %.2f h\n", name, s.night, s.n, s.span)
            dir = mkpath(joinpath(DATA, name))
            for r in exposures
                ffd = string(r.filefracday)
                file = @sprintf("ztf_%s_%06d_%s_c%02d_o_q%d_sciimg.fits", ffd, s.field, s.filter, s.ccd, s.qid)
                out = joinpath(dir, file)
                isfile(out) && continue
                url = "$IRSA/data/ztf/products/sci/$(ffd[1:4])/$(ffd[5:8])/$(ffd[9:end])/$file"
                try
                    write(out * ".part", HTTP.get(url; retry=true, retries=6, readtimeout=600).body)
                    mv(out * ".part", out)
                catch e
                    e isa HTTP.StatusError && e.status == 404 || rethrow()
                    println(io, "  not served: ", file)
                end
            end
            if length(fits_in(dir)) < 4
                rm(dir; recursive=true)
                println(io, "  left out: fewer than 4 exposures served")
            end
            println(name)
        end
    end
end

function jpl_radec(object, jds)
    m = match(r"^\((\d+)\)", object)
    command = m !== nothing ? "'$(m[1]);'" : occursin(r"^\d{4} ", object) ? "'DES=$(strip(object));'" : "'$(strip(object));'"
    q = Dict("COMMAND" => command, "EPHEM_TYPE" => "OBSERVER", "CENTER" => "'$CODE@399'",
             "QUANTITIES" => "'1'", "ANG_FORMAT" => "DEG", "TIME_TYPE" => "UT", "CSV_FORMAT" => "YES",
             "OBJ_DATA" => "NO", "EXTRA_PREC" => "YES")
    out = Tuple{Float64,Float64}[]
    for result in P._horizons(q, [@sprintf("%.7f", jd) for jd in jds])
        for line in split(strip(P._horizons_table(result)), '\n')
            f = strip.(split(line, ','))
            push!(out, (parse(Float64, f[4]), parse(Float64, f[5])))
        end
    end
    length(out) == length(jds) || error("Horizons gave $(length(out)) positions for $(length(jds)) times")
    out
end

function search(paths, orbits, name; scaled=true)
    P._STAR_SCALED[] = scaled
    work = mktempdir()
    try
        analyze_set(paths; workdir=work, extract_to=work, observatory=CODE, mpcorb=orbits, name=name)
    finally
        P._STAR_SCALED[] = true
    end
end

function measure(k, name, orbits)
    paths = fits_in(joinpath(DATA, name))
    r = search(paths, orbits, name)
    (r.reliable && isfinite(r.limiting_mag)) || return (name=name, reliable=false)
    u = search(paths, orbits, name; scaled=false)
    unscaled = Dict((c.id, c.epoch) => c.pos_err for c in u.candidates)
    known = NamedTuple[]
    for object in unique(values(r.known))
        rows = sort([c for c in r.candidates if get(r.known, c.id, nothing) == object]; by=c -> c.epoch)
        isempty(rows) && continue
        truth = try
            jpl_radec(object, [c.epoch for c in rows])
        catch e
            println(name, " ", object, ": no ephemeris, ", first(sprint(showerror, e), 120))
            continue
        end
        for (c, (ra, dec)) in zip(rows, truth)
            push!(known, (object=object, dra=(c.ra - ra) * cosd(dec) * 3600, ddec=(c.dec - dec) * 3600,
                          pos_err=c.pos_err, unscaled=get(unscaled, (c.id, c.epoch), NaN)))
        end
    end
    L = r.limiting_mag
    work = mktempdir()
    injected, truth = inject_movers(paths, mkpath(joinpath(work, "injected")); n=100, mag_range=(L - 2, L + 0.5),
                                    speed_range=(5.0, 100.0), rng=Xoshiro(300 + k))
    ri = search(injected, orbits, name)
    rec = injection_recovery(ri.candidates, truth)
    rows = collect(ri.candidates)
    points = NamedTuple[]
    for o in filter(o -> o.recovered, collect(rec)), t in filter(t -> t.object == o.object, collect(truth))
        i = findfirst(c -> c.id == o.tracklet && abs(c.epoch - t.epoch) < 1e-6, rows)
        i === nothing && continue
        c = rows[i]
        push!(points, (dra=(c.ra - t.ra) * cosd(t.dec) * 3600, ddec=(c.dec - t.dec) * 3600, pos_err=c.pos_err))
    end
    (name=name, reliable=true, limit=L, known=known, points=points)
end

function run(only)
    sets = sort(filter(d -> isdir(joinpath(DATA, d)), readdir(DATA)))
    mkpath(dirname(PROGRESS))
    orbits = read_mpcorb(download_mpcorb())
    for (k, name) in enumerate(sets)
        write(PROGRESS, "$(k - 1) $(length(sets)) p4 ztf sets\n")
        cache = joinpath(ROOT, name * ".jls")
        (isfile(cache) || !(isempty(only) || name in only)) && continue
        result = try
            measure(k, name, orbits)
        catch e
            (name=name, failed=first(sprint(showerror, e), 300))
        end
        serialize(cache, result)
        println(name, ": ", hasproperty(result, :failed) ? result.failed :
                result.reliable ? "$(length(result.known)) catalogued points, $(length(result.points)) injected" : "unreliable")
    end
    write(PROGRESS, "$(length(sets)) $(length(sets)) p4 ztf sets\n")
end

function report()
    rs = [deserialize(joinpath(ROOT, f)) for f in sort(readdir(ROOT)) if endswith(f, ".jls")]
    for r in rs
        @printf("%-26s %s\n", r.name, hasproperty(r, :failed) ? "failed: " * r.failed : !r.reliable ? "unreliable" :
                @sprintf("L %.2f, %d catalogued points, %d injected", r.limit, length(r.known), length(r.points)))
    end
    good = filter(r -> !hasproperty(r, :failed) && r.reliable, rs)
    known = filter(p -> isfinite(p.pos_err) && isfinite(p.unscaled), reduce(vcat, [r.known for r in good]; init=NamedTuple[]))
    z = vcat([p.dra / p.pos_err for p in known], [p.ddec / p.pos_err for p in known])
    zu = vcat([p.dra / p.unscaled for p in known], [p.ddec / p.unscaled for p in known])
    if length(known) < 40
        @printf("1. %d catalogued points: too few to judge\n", length(known))
    else
        @printf("1. %d catalogued points (%d objects), deviation %.2f (robust %.2f), without the scaling %.2f (robust %.2f): %s\n",
                length(known), length(unique(p.object for p in known)), std(z), robust(z), std(zu), robust(zu),
                std(z) <= 1.5 && abs(std(z) - 1) < abs(std(zu) - 1) ? "met" : "not met")
    end
    pts = filter(p -> isfinite(p.pos_err), reduce(vcat, [r.points for r in good]; init=NamedTuple[]))
    zi = vcat([p.dra / p.pos_err for p in pts], [p.ddec / p.pos_err for p in pts])
    @printf("2. %d injected points, deviation %.2f (robust %.2f), %.0f%% within 2: %s\n", length(pts), std(zi), robust(zi),
            100 * mean(abs.(zi) .<= 2), std(zi) <= 1.5 && mean(abs.(zi) .<= 2) >= 0.9 ? "met" : "not met")
end

mode = get(ARGS, 1, "")
mode == "data" ? data() : mode == "run" ? run(ARGS[2:end]) : mode == "report" ? report() :
    error("usage: position_uncertainty_test.jl data | run [set ...] | report")
