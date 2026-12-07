#=
fit_orbit against Find_Orb on the arcs of orbit_test.jl, both against JPL:

    julia --project=. examples/find_orb_test.jl <path of fo> <Find_Orb's home>

Declared before running (2026-12-06):

fit_orbit is a two-body orbit, meant as a first orbit for a new object.
Find_Orb (Bill Gray), the program the community uses for that and more,
integrates the planets. This measures how far fit_orbit falls short of it
on the same observations, and whether each one's stated uncertainty holds.

Arcs: those of orbit_test.jl, as docs/src/validation/orbits.md reports
them: 15 asteroids, the MPC's CCD observations from 2024-01-01 on (cached
in data/real/orbits), cut at the first 3 nights, 10 days and 30 days from
the first night; an arc of fewer than 3 nights left out (40 arcs).

fit_orbit: as in orbit_test.jl, 0.5" per observation. Find_Orb: fo built
from lunar 110ab53, jpl_eph a73f25e, sat_code 2814ea0 and find_orb dc55f7c,
its configuration as installed with JPL's DE440 named in it, through
find_orb_fit: the planets and the Moon integrated, every fit from scratch,
its own weights and catalogue debiasing.

Measured on each arc: a against JPL Horizons' osculating a at each orbit's
own epoch; the geocentric position 30 days after the arc's last
observation (at the second Find_Orb rounds to, for both) against Horizons'
astrometric one, in arcsec and in each orbit's own 1-sigma there.

Expected, for fit_orbit to serve as the first orbit it is meant to be:
1. on each arc length, fit_orbit's median position error at +30 days at
   most twice Find_Orb's;
2. fit_orbit's position at +30 days within its own 2 sigma on at least 90%
   of the arcs (36 of 40).
Reported, not judged: the same for Find_Orb; the median error in a.

Each arc's result is cached in data/real/find_orb_test.

Result (all 40 arcs): both met. Medians at +30 d, fit_orbit and Find_Orb:
37″ and 36″ from 3 nights, 15″ and 14″ from 10 days, 1.3″ and 1.2″ from 30
days; within 2σ, 40 and 39 of 40. The run also showed orbits.md measured
before fit_orbit's change of 2026-11-10; orbit_test.jl was run again.
=#
using AsteroidPipeline, Printf, Serialization, Statistics
const P = AsteroidPipeline

const FO, FO_HOME = ARGS[1], ARGS[2]
const OBJECTS = vcat(string.(1000:1000:10000), ["433", "1036", "1627", "588", "624"])
const START = 2460310.5                      # 2024-01-01 UTC
const DATA_DIR = joinpath(@__DIR__, "..", "data", "real", "orbits")
const CACHE = joinpath(@__DIR__, "..", "data", "real", "find_orb_test")

function observations(number)
    lines = String[]
    for line in eachline(joinpath(DATA_DIR, "$number.obs80"))
        length(line) == 80 && line[15] == 'C' || continue
        o = P._parse_mpc80_line(line)
        o === nothing || o.jd < START || push!(lines, line)
    end
    obs = [P._parse_mpc80_line(l) for l in lines]
    order = sortperm([o.jd for o in obs])
    return obs[order], lines[order]
end

function jpl_a(number, jd)
    q = Dict("COMMAND" => "'$number;'", "EPHEM_TYPE" => "ELEMENTS", "CENTER" => "'500@10'", "REF_PLANE" => "ECLIPTIC",
             "REF_SYSTEM" => "ICRF", "TIME_TYPE" => "TDB", "OUT_UNITS" => "AU-D", "CSV_FORMAT" => "YES", "OBJ_DATA" => "NO")
    f = strip.(split(strip(match(r"\$\$SOE(.*)\$\$EOE"s, only(P._horizons(q, [@sprintf("%.6f", jd)])))[1]), ','))
    return parse(Float64, f[12])
end

function jpl_radec(number, jd)
    q = Dict("COMMAND" => "'$number;'", "EPHEM_TYPE" => "OBSERVER", "CENTER" => "'500@399'", "QUANTITIES" => "'1'",
             "ANG_FORMAT" => "DEG", "TIME_TYPE" => "UT", "CSV_FORMAT" => "YES", "OBJ_DATA" => "NO", "EXTRA_PREC" => "YES")
    f = strip.(split(strip(match(r"\$\$SOE(.*)\$\$EOE"s, only(P._horizons(q, [@sprintf("%.7f", jd)])))[1]), ','))
    return (parse(Float64, f[4]), parse(Float64, f[5]))
end

off(ra, dec, r, d) = 3600 * hypot((ra - r) * cosd(d), dec - d)

function measure(number, label, arc, lines)
    fo = find_orb_fit(lines; fo_path=FO, config_home=FO_HOME, ephemeris=(start=arc[end].jd + 30, step=1 / 86400, n=1))
    jd = only(fo.ephemeris.jd)
    f = fit_orbit([o.ra for o in arc], [o.dec for o in arc], [o.jd for o in arc], [o.station for o in arc])
    pred = orbit_ephemeris(f, [jd], "500")
    ra, dec = jpl_radec(number, jd)
    return (object=number, arc=label, n=length(arc), jd=jd,
            fit=(a=f.elements.a, a_jpl=jpl_a(number, f.epoch), off=off(pred.ra[1], pred.dec[1], ra, dec), sigma=pred.sigma[1], rms=f.rms),
            fo=(a=fo.elements.a, a_jpl=jpl_a(number, fo.epoch), off=off(only(fo.ephemeris.ra), only(fo.ephemeris.dec), ra, dec),
                sigma=only(fo.ephemeris.sigma_pos), rms=fo.rms, perturbers=fo.perturbers))
end

mkpath(CACHE)
results = []
for number in OBJECTS
    obs, lines = observations(number)
    night = cumsum([true; diff([o.jd for o in obs]) .> 0.5])
    for (label, keep) in (("3 nights", night .<= 3), ("10 days", [o.jd - obs[1].jd <= 10 for o in obs]),
                          ("30 days", [o.jd - obs[1].jd <= 30 for o in obs]))
        length(unique(night[keep])) >= 3 || continue
        cache = joinpath(CACHE, "$(number)_$(replace(label, ' ' => '_')).jls")
        r = isfile(cache) ? deserialize(cache) : try
            x = measure(number, label, obs[keep], lines[keep]); serialize(cache, x); x
        catch e
            @printf("(%s) %-8s failed: %s\n", number, label, first(sprint(showerror, e), 200)); continue
        end
        @printf("(%s) %-8s %3d obs; a %.4f / %.4f (JPL %.4f); +30 d %7.1f\" (%5.1fσ) / %7.1f\" (%5.1fσ); %s\n", number, label, r.n,
                r.fit.a, r.fo.a, r.fo.a_jpl, r.fit.off, r.fit.off / r.fit.sigma, r.fo.off, r.fo.off / r.fo.sigma, r.fo.perturbers)
        flush(stdout)
        push!(results, r)
    end
end

println("\narc        n   a off, median: fit_orbit  Find_Orb   +30 d, median: fit_orbit  Find_Orb   within 2σ: fit_orbit  Find_Orb")
for label in ("3 nights", "10 days", "30 days")
    s = filter(r -> r.arc == label, results)
    isempty(s) && continue
    @printf("%-8s %3d   %22.2f%%  %7.2f%%   %21.1f\"  %7.1f\"   %18d  %8d\n", label, length(s),
            100median(abs(r.fit.a - r.fit.a_jpl) / r.fit.a_jpl for r in s), 100median(abs(r.fo.a - r.fo.a_jpl) / r.fo.a_jpl for r in s),
            median(r.fit.off for r in s), median(r.fo.off for r in s),
            count(r -> r.fit.off <= 2r.fit.sigma, s), count(r -> r.fo.off <= 2r.fo.sigma, s))
end
ok1 = all(label -> (s = filter(r -> r.arc == label, results); isempty(s) || median(r.fit.off for r in s) <= 2median(r.fo.off for r in s)),
          ("3 nights", "10 days", "30 days"))
n2 = count(r -> r.fit.off <= 2r.fit.sigma, results)
@printf("1. fit_orbit's median at +30 d at most twice Find_Orb's on every arc length: %s\n", ok1 ? "met" : "not met")
@printf("2. fit_orbit within its 2σ on %d of %d arcs (at least 90%%): %s\n", n2, length(results), n2 >= 0.9length(results) ? "met" : "not met")
