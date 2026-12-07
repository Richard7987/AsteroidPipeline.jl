"""
    find_orb_fit(observations; fo_path="fo", config_home=homedir(), perturbers=true,
                 ephemeris=nothing, ephemeris_code="500") -> NamedTuple
    find_orb_fit(candidates, station; trksub_prefix="", kwargs...) -> NamedTuple

An orbit from Find\\_Orb, by Bill Gray (`https://github.com/Bill-Gray/find_orb`),
run through its command-line program `fo`: the standard tool, with
planetary perturbations, debiasing of the star catalogues and its own
weighting of each station; the two-body orbit of [`fit_orbit`](@ref) can
be checked against it.

`observations` are the 80-column MPC lines of one object, from any
stations (a file's lines, or [`mpc80_report`](@ref)'s); the second form
writes them from an [`astrometric_calibrate`](@ref) table of one tracklet,
measured at `station`.

`fo` is a separate program: build it (with its `lunar`, `jpl_eph` and
`sat_code` libraries) and pass its path as `fo_path` or put it on `PATH`.
It keeps its configuration in `config_home/.find_orb`, where `make install`
puts it; its `environ.dat` there is used, and with `perturbers` the planets
and the Moon are always integrated (`PERTURBERS=7fe`), from the JPL
ephemeris named there if any. Every fit starts afresh (`-i`) and ends with
a full least-squares fit (`-j`).

`ephemeris` asks for positions too: `(start=jd, step=days, n=count)`, UTC,
seen from MPC site `ephemeris_code` (`"500"`, the geocentre); Find\\_Orb
rounds the start to a whole step.

Returns `epoch` (JD TT), `elements` (`a`, `e`, `i`, `node`, `peri`, `M`,
`q`: heliocentric ecliptic J2000, degrees), `sigma_elements` (their 1σ),
`rms` (arcsec), `n_used`, `n_obs`, `perturbers` (Find\\_Orb's description
of them) and `ephemeris` (a table: `jd`, `ra`, `dec` in degrees and
`sigma_pos`, the 1σ of the position in arcsec; empty without `ephemeris`).
The command is built from an argument vector, never a shell string.
"""
function find_orb_fit(observations::AbstractVector{<:AbstractString}; fo_path::AbstractString="fo",
                      config_home::AbstractString=homedir(), perturbers::Bool=true,
                      ephemeris=nothing, ephemeris_code::AbstractString="500")
    resolved = isfile(fo_path) ? fo_path : Sys.which(fo_path)
    resolved === nothing && throw(ArgumentError(
        "Find_Orb's fo not found at or on PATH as \"$fo_path\": build it from " *
        "https://github.com/Bill-Gray/find_orb and pass its path as fo_path"))
    lines = [rpad(l, 80) for l in observations if !isempty(strip(l))]
    length(lines) >= 3 || throw(ArgumentError("an orbit needs at least 3 observations"))
    mktempdir() do tmp
        write(joinpath(tmp, "obs.txt"), join(lines, "\n") * "\n")
        mkpath(joinpath(tmp, "out"))           # fo writes into it but does not make it
        environ = joinpath(config_home, ".find_orb", "environ.dat")
        # -D replaces the whole configuration: the person's, then ours
        settings = isfile(environ) ? readlines(environ) : String[]
        perturbers && push!(settings, "PERTURBERS=7fe")
        args = [resolved, "obs.txt", "-O", "out", "-i", "-j", "-q"]
        if ephemeris !== nothing
            push!(settings, @sprintf("EPHEM_START=JD %.7f", ephemeris.start),
                  @sprintf("EPHEM_STEPS=%d %ds", ephemeris.n, max(1, round(Int, ephemeris.step * 86400))))
            append!(args, ["-C", ephemeris_code, "-e", "ephemeris.txt"])
        end
        write(joinpath(tmp, "environ.txt"), join(settings, "\n") * "\n")
        append!(args, ["-D", "environ.txt"])
        out = IOBuffer()
        ok = success(pipeline(Cmd(Cmd(args); dir=tmp, env=merge(ENV, Dict("HOME" => config_home))); stdout=out, stderr=out))
        file = joinpath(tmp, "out", "elements.json")
        (ok && isfile(file)) || error("Find_Orb gave no orbit: ", first(String(take!(out)), 500))
        objects = JSON.parsefile(file)["objects"]
        length(objects) == 1 || throw(ArgumentError("the observations are of $(length(objects)) objects, not one"))
        obj = only(values(objects))
        el = obj["elements"]
        names = (a="a", e="e", i="i", node="asc_node", peri="arg_per", M="M", q="q")
        elements = map(k -> Float64(el[k]), names)
        sigmas = map(k -> Float64(get(el, k * " sigma", NaN)), names)
        text = read(joinpath(tmp, "out", "elements.txt"), String)
        m = match(r"# Perturbers: ([^\n]*)", text)
        eph = (jd=Float64[], ra=Float64[], dec=Float64[], sigma_pos=Float64[])
        efile = joinpath(tmp, "out", "ephemeri.json")
        if ephemeris !== nothing && isfile(efile)
            entries = JSON.parsefile(efile)["ephemeris"]["entries"]
            for k in sort(collect(keys(entries)); by=x -> parse(Int, x))
                e = entries[k]
                push!(eph.jd, e["JD"]); push!(eph.ra, e["RA"]); push!(eph.dec, e["Dec"])
                push!(eph.sigma_pos, Float64(get(e, "sigPos", NaN)))
            end
        end
        return (epoch=Float64(el["epoch"]), elements=elements, sigma_elements=sigmas,
                rms=Float64(el["rms_residual"]), n_used=Int(obj["observations"]["used"]),
                n_obs=Int(obj["observations"]["count"]), perturbers=m === nothing ? "" : String(m[1]),
                ephemeris=Table(eph))
    end
end

find_orb_fit(candidates, station::AbstractString; trksub_prefix::AbstractString="", kwargs...) =
    find_orb_fit(split(mpc80_report(sort(candidates; by=r -> r.epoch), station; trksub_prefix), '\n'); kwargs...)
