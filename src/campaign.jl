#=
One image set end to end — a same-field sequence of frames, as a .zip, a
folder or a list of FITS files — to the MPC report that is submitted for it.
=#

"""
    pipeline_config(pixel_scale_arcsec; n_frames=4, image_size=nothing, epochs=nothing) -> NamedTuple

[`run_pipeline`](@ref) keywords for a same-field sequence of frames at this
pixel scale (arcsec/pixel): the configuration validated against every local
IASC set (see the IASC validation page of the docs), with its tolerances kept
in arcseconds and converted to this scale's pixels — a 2" linking radius,
speeds of 3"/h to ~210"/h (but see below). Detection on each frame minus the sequence's
median at 6σ, fill-value gaps masked, single-pixel spikes, hot pixels,
bright-star light and badly subtracted stars (a negative as deep as the
detection threshold beside the detection) dropped, each frame's WCS refit to Gaia DR3, tracklets held
to straight-line, constant-brightness tests. A tracklet needs half of the
sequence's `n_frames`, and at least 3 (3 for a 4-frame IASC set): in a long
sequence a real object is in most frames, while a few frames' noise can
line up by chance.

With the frames' `image_size` (ny, nx) and `epochs` (days), the fastest speed
is the one at which an object still crosses the field's shorter side within
the shortest stretch of the sequence holding that many frames: faster, it
is not in enough of them to be linked. A tracklet fast enough to trail by
2 FWHM or more in an exposure must look like that trail in the differences
(`trail_test`): chance alignments of point-like peaks do not. One faster than
~210″/h, the fastest validated without that test, whose trail is too short
to test is dropped (`max_untrailed_speed`, pixels per day).
"""
function pipeline_config(pixel_scale_arcsec::Real; n_frames::Integer=4, image_size=nothing, epochs=nothing)
    min_frames = max(3, cld(n_frames, 2))
    max_speed = 5050.0 / pixel_scale_arcsec
    if image_size !== nothing && epochs !== nothing && length(epochs) >= min_frames
        t = sort(epochs)
        window = minimum(t[i+min_frames-1] - t[i] for i in 1:length(t)-min_frames+1)
        window > 0 && (max_speed = minimum(image_size) / window)
    end
    return (threshold=6.0, match_radius=2.0 / pixel_scale_arcsec, max_speed,
            mask_fill_values=true, refine_astrometry=true, difference_stack=true, min_sharpness=0.3,
            min_speed=3.0 * 24 / pixel_scale_arcsec, max_flux_ratio=2.5, max_residual=1.0, min_frames,
            max_background_excess=1.0, detector_artifact_radius=2.0, max_negative=6.0, trail_test=true,
            max_untrailed_speed=5050.0 / pixel_scale_arcsec)
end

"""
    IASC_PS1_CONFIG

[`pipeline_config`](@ref) for Pan-STARRS1's IASC frames (0.2563"/pixel).
"""
const IASC_PS1_CONFIG = pipeline_config(0.2563)

# Arcsec per pixel at the image's centre, through `wcs`.
function _pixel_scale_arcsec(wcs, image_size)
    ny, nx = image_size
    a = pix_to_world(wcs, Float64[nx / 2, ny / 2])
    b = pix_to_world(wcs, Float64[nx / 2 + 1, ny / 2])
    return _angular_distance_arcsec(a..., b...)
end

const _FITS_EXTENSIONS = (".fits", ".fit", ".fts", ".fz")

"""
    extract_set(zip_path, dest_dir) -> (name, paths)

Unpack an image set (an IASC one: `ps1-20261005_9_XY45_p01.zip`) into
`dest_dir/<set name>/` and return the set's name (the folder inside the
archive, `XY45_p01`, or the archive's own name if it has none) and its FITS
paths, sorted. An already-extracted set is reused, not overwritten; a
folder of that name holding other files (another archive's, inside a
folder of the same name) is left alone, and the set goes by the archive's
name instead, with `-2`, `-3`… if that is taken too.

The archive is unpacked into a scratch directory first, and only its
regular FITS files are moved out, by base name — so a crafted entry name or
a symbolic link inside it can't place anything else in `dest_dir`.
"""
function extract_set(zip_path::AbstractString, dest_dir::AbstractString)
    isfile(zip_path) || throw(ArgumentError("no such archive: $zip_path"))
    mkpath(dest_dir)
    scratch = mktempdir(dest_dir; prefix=".extract-")
    try
        run(pipeline(`$(p7zip_jll.p7zip()) x -y -bd -o$scratch $zip_path`; stdout=devnull, stderr=devnull))
        fits = String[]
        for (root, _, files) in walkdir(scratch), f in files
            p = joinpath(root, f)
            (!islink(p) && isfile(p) && _is_frame_name(f)) && push!(fits, p)
        end
        isempty(fits) && throw(ArgumentError("no FITS files in $zip_path"))
        parent = dirname(first(fits))
        archive = first(splitext(basename(zip_path)))
        # the folder's files, or none, are this set's: the same names and sizes
        holds_this(dir) = !isdir(dir) || isempty(_fits_in(dir)) ||
                          sort(basename.(_fits_in(dir))) == sort(basename.(fits)) &&
                          all(f -> filesize(joinpath(dir, basename(f))) == filesize(f), fits)
        names = Iterators.flatten(((parent == scratch ? archive : basename(parent), archive),
                                   ("$archive-$k" for k in Iterators.countfrom(2))))
        name = first(n for n in names if holds_this(joinpath(dest_dir, n)))
        target = joinpath(dest_dir, name)
        if isempty(isdir(target) ? _fits_in(target) : String[])
            mkpath(target)
            for f in fits
                mv(f, joinpath(target, basename(f)); force=true)
            end
        end
        return (name=name, paths=_fits_in(target))
    finally
        rm(scratch; recursive=true, force=true)
    end
end

_fits_in(dir) = sort([joinpath(dir, f) for f in readdir(dir) if _is_frame_name(f) && isfile(joinpath(dir, f))])

# Hidden files aren't frames: macOS writes "._frame.fits" beside each file it
# zips or copies to a foreign disk, metadata with a FITS name.
_is_frame_name(f) = !startswith(f, ".") && any(e -> endswith(lowercase(f), e), _FITS_EXTENSIONS)

# Where analyze_set keeps a set's cleaned copies: by its name and its frames,
# so another set of the same name, in the same workdir, never reuses them
_cleaned_dir(workdir, name, paths) =
    joinpath(workdir, "cleaned", name * "-" * string(hash(sort(abspath.(paths))); base=16))

"""
    clean_blank_pixels(path; outdir) -> String

Write a copy of the FITS file at `path` with `BLANK`-sentinel pixels replaced
by the frame's own valid-region median, into `outdir`, header untouched (WCS
and epochs stay exact), and return the copy's path — or `path` itself if the
frame has no `BLANK` pixels. An existing copy is reused.

PS1's IASC frames mark invalid pixels with the `BLANK` keyword (scaled
through `BZERO`/`BSCALE`), which FITSIO.jl doesn't turn into `NaN`: left in,
one real frame read 158,443 sentinel pixels as bright flux and gave 176,165
spurious detections at 8σ (176 once cleaned).
"""
function clean_blank_pixels(path::AbstractString; outdir::AbstractString)
    out = joinpath(outdir, basename(path))
    isfile(out) && return out
    cleaned = FITS(path, "r") do fin
        hdu = fin[1]
        h = read_header(hdu)
        haskey(h, "BLANK") || return false
        bzero = haskey(h, "BZERO") ? h["BZERO"] : 0.0
        bscale = haskey(h, "BSCALE") ? h["BSCALE"] : 1.0
        sentinel = h["BLANK"] * bscale + bzero
        img = Float64.(read(hdu))
        is_blank = img .== sentinel
        any(is_blank) || return false
        img[is_blank] .= median(img[.!is_blank])
        mkpath(outdir)
        FITS(out, "w") do fout
            write(fout, img; header=h)
        end
        return true
    end
    return cleaned ? out : path
end

const MPCORB_URL = "https://minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz"

"""
    default_mpcorb_path() -> String

Where [`download_mpcorb`](@ref) keeps its copy: `\$XDG_CACHE_HOME`
(default `~/.cache`) `/AsteroidPipeline/MPCORB.DAT`.
"""
default_mpcorb_path() = joinpath(get(ENV, "XDG_CACHE_HOME", joinpath(homedir(), ".cache")),
                                 "AsteroidPipeline", "MPCORB.DAT")

"""
    download_mpcorb(path=default_mpcorb_path(); max_age_hours=24, url=MPCORB_URL) -> String

A current copy of the MPC's orbit file at `path`: downloaded (gzipped, ~70 MB)
and unpacked if the file is missing or older than `max_age_hours`, kept as
is otherwise. If the download fails and an older copy exists, that copy is
returned with a warning; with no copy at all, the error propagates.

The MPC's current orbits identify recently linked or poorly observed
objects that SkyBoT's older ones place far off, so the copy is kept fresh.
"""
function download_mpcorb(path::AbstractString=default_mpcorb_path(); max_age_hours::Real=24,
                         url::AbstractString=MPCORB_URL)
    isfile(path) && (time() - mtime(path)) < max_age_hours * 3600 && return path
    part = path * ".part"
    try
        mkpath(dirname(path))
        body = HTTP.get(url; read_idle_timeout=_CATALOG_IDLE_TIMEOUT).body
        open(part, "w") do io
            write(io, GzipDecompressorStream(IOBuffer(body)))
        end
        # a truncated or HTML error body must not replace a good copy
        n = countlines(part)
        n > 100_000 || error("downloaded MPCORB.DAT has only $n lines")
        mv(part, path; force=true)
    catch e
        rm(part; force=true)
        isfile(path) || rethrow()
        @warn "could not refresh MPCORB.DAT; using the existing copy" path exception=e
    end
    return path
end

"""
    astrometrica_settings(cfg_path) -> NamedTuple

The observing-site fields of an Astrometrica settings file (`Settings/PS1.cfg`
in IASC's installer): `code` (MPC observatory code), `observers`,
`measurers`, `telescope`, `contact`, and `net` — the reference catalog's name
as Astrometrica writes it in a report's `NET` line, for the catalog codes
seen in real reports (`10`, "Gaia DR1"), else `""`.
"""
function astrometrica_settings(cfg_path::AbstractString)
    kv = Dict{String,String}()
    for line in eachline(cfg_path)
        line = strip(rstrip(line, '\r'))
        (isempty(line) || startswith(line, '[')) && continue
        k, sep, v = partition_first(line, '=')
        sep && (kv[k] = v)
    end
    nets = Dict("10" => "Gaia DR1")
    return (code=get(kv, "MPCCode", ""), observers=get(kv, "Observer", ""), measurers=get(kv, "Measurer", ""),
            telescope=get(kv, "Telescope", ""), contact=get(kv, "Contact1", ""),
            net=get(nets, get(kv, "Catalog", ""), ""))
end

function partition_first(s::AbstractString, c::Char)
    i = findfirst(c, s)
    i === nothing && return (String(s), false, "")
    return (String(strip(s[1:prevind(s, i)])), true, String(strip(s[nextind(s, i):end])))
end

"""
    mpc_report_header(code; observers="", measurers="", telescope="", net="",
                      contact="", ack_time=Dates.now()) -> Vector{String}

The header lines of an MPC 80-column report, in the order Astrometrica writes
them: `COD` first (IASC's portal rejects a report that doesn't start with
it), then `CON`, `OBS`, `MEA`, `TEL`, `ACK`, `NET` — each only if given.
Accented letters are written in TeX notation, as the MPC asks of names
(`Pérez` becomes `P\\'{e}rez`).
"""
function mpc_report_header(code::AbstractString; observers::AbstractString="", measurers::AbstractString="",
                           telescope::AbstractString="", net::AbstractString="", contact::AbstractString="",
                           ack_time::DateTime=Dates.now())
    length(code) == 3 || throw(ArgumentError("code must be a 3-character MPC observatory code"))
    lines = ["COD $code"]
    for (key, value) in (("CON", contact), ("OBS", observers), ("MEA", measurers), ("TEL", telescope))
        isempty(value) || push!(lines, "$key $(_tex_ascii(value))")
    end
    push!(lines, "ACK MPCReport file updated " * Dates.format(ack_time, "yyyy.mm.dd HH:MM:SS"))
    isempty(net) || push!(lines, "NET $net")
    return lines
end

const _TEX_ACCENTS = Dict('\u0301' => "'", '\u0300' => "`", '\u0308' => "\"", '\u0302' => "^", '\u0303' => "~",
                          '\u0304' => "=", '\u0327' => "c", '\u030C' => "v", '\u030A' => "r", '\u0306' => "u",
                          '\u030B' => "H", '\u0328' => "k")
const _TEX_LETTERS = Dict('ø' => "{\\o}", 'Ø' => "{\\O}", 'æ' => "{\\ae}", 'Æ' => "{\\AE}", 'œ' => "{\\oe}",
                          'Œ' => "{\\OE}", 'ß' => "{\\ss}", 'ł' => "{\\l}", 'Ł' => "{\\L}", 'å' => "{\\aa}", 'Å' => "{\\AA}")

# `s` in TeX notation, letter by letter; what has no such notation stays as it is
function _tex_ascii(s::AbstractString)
    isascii(s) && return String(s)
    chars = collect(Unicode.normalize(replace(s, pairs(_TEX_LETTERS)...); decompose=true))
    out = IOBuffer()
    k = 1
    while k <= length(chars)
        accent = k < length(chars) ? get(_TEX_ACCENTS, chars[k+1], nothing) : nothing
        if accent === nothing
            write(out, chars[k])
            k += 1
        else
            write(out, "\\", accent, "{", chars[k], "}")
            k += 2
        end
    end
    return String(take!(out))
end

const _MPC_REPORT_END = "----- end -----"

"""
    blank_mpc_report(code; header...) -> String

The report for a set with no moving objects: header and end line, no
observations — what Astrometrica writes after a reduction once the image has
been clicked, and what IASC's portal expects for "no moving objects
detected". Keywords as for [`mpc_report_header`](@ref).
"""
blank_mpc_report(code::AbstractString; header...) =
    join([mpc_report_header(code; header...); _MPC_REPORT_END], "\n") * "\n"

"""
    mpc_report(candidates, code; trksub_prefix="", designations=nothing, header...) -> String

[`mpc80_report`](@ref)'s observation lines for `candidates`, between a
[`mpc_report_header`](@ref) and the end line: a whole report, in the form
Astrometrica produces.
"""
function mpc_report(candidates, code::AbstractString; trksub_prefix::AbstractString="", designations=nothing,
                    header...)
    obs = isempty(candidates) ? String[] : split(chomp(mpc80_report(candidates, code; trksub_prefix, designations)), '\n')
    return join([mpc_report_header(code; header...); obs; _MPC_REPORT_END], "\n") * "\n"
end

const _BASE62 = ['0':'9'; 'A':'Z'; 'a':'z']

"""
    pack_designation(name) -> Union{String,Nothing}

The MPC packed form of a minor-planet designation, as columns 1-12 of an
80-column report carry it: a number (`"(656932) 2016 FA12"` or `"656932"`
-> `"~09bg"`, `"433"` -> `"00433"`), else a provisional designation
(`"2016 SB115"` -> `"K16SB5B"`) or a survey one (`"4311 T-1"` ->
`"T1S4311"`). `nothing` for a name it can't pack (a bare proper name).
"""
function pack_designation(name::AbstractString)
    s = strip(name)
    m = match(r"^\((\d+)\)", s)
    m === nothing && (m = match(r"^(\d+)$", s))
    m === nothing || return _pack_number(parse(Int, m[1]))
    m = match(r"^(\d{4}) ([A-HJ-Y])([A-HJ-Z])(\d*)$", s)
    if m !== nothing
        year = parse(Int, m[1]); cycle = isempty(m[4]) ? 0 : parse(Int, m[4])
        century = get(Dict(18 => 'I', 19 => 'J', 20 => 'K'), year ÷ 100, nothing)
        (century === nothing || cycle >= 620) && return nothing
        c = cycle < 100 ? lpad(cycle, 2, '0') : string(_BASE62[cycle ÷ 10 + 1], cycle % 10)
        return string(century, lpad(year % 100, 2, '0'), m[2], c, m[3])
    end
    m = match(r"^(\d{4}) (P-L|T-1|T-2|T-3)$", s)
    m === nothing || return string(Dict("P-L" => "PL", "T-1" => "T1", "T-2" => "T2", "T-3" => "T3")[m[2]], 'S', m[1])
    return nothing
end

function _pack_number(n::Integer)
    n < 100_000 && return lpad(n, 5, '0')
    n < 620_000 && return string(_BASE62[n ÷ 10_000 + 1], lpad(n % 10_000, 4, '0'))
    k = n - 620_000
    k < 62^4 || return nothing
    return "~" * join(_BASE62[(k ÷ 62^p) % 62 + 1] for p in 3:-1:0)
end

# One 80-column observation line -> designation fields, epoch (JD UTC), RA/Dec
# (degrees) and station; `nothing` if it isn't one.
function _parse_mpc80_line(line::AbstractString)
    line = rstrip(line, ['\r', '\n'])
    (length(line) == 80 && isascii(line)) || return nothing
    m = match(r"^(\d{4}) (\d\d) (\d\d\.\d+)\s*$", line[16:32])
    m === nothing && return nothing
    t = match(r"^(\d\d) (\d\d) (\d\d\.?\d*)\s*$", line[33:44])
    d = match(r"^([+-])(\d\d) (\d\d) (\d\d\.?\d*)\s*$", line[45:56])
    (t === nothing || d === nothing) && return nothing
    jd = datetime2julian(DateTime(parse(Int, m[1]), parse(Int, m[2]), 1)) + parse(Float64, m[3]) - 1
    ra = 15 * (parse(Float64, t[1]) + parse(Float64, t[2]) / 60 + parse(Float64, t[3]) / 3600)
    dec = (d[1] == "-" ? -1 : 1) * (parse(Float64, d[2]) + parse(Float64, d[3]) / 60 + parse(Float64, d[4]) / 3600)
    return (number=strip(line[1:5]), provisional=strip(line[6:12]), jd=jd, ra=ra, dec=dec, station=line[78:80])
end

const _MPC_HEADER_KEYS = ("COD", "CON", "OBS", "MEA", "TEL", "NET", "ACK", "AC2", "COM", "NUM", "BND")

"""
    check_mpc_report(text; observatory, epochs=nothing, field=nothing, known=nothing,
                     epoch_tolerance=120.0, position_tolerance=10.0)
        -> (ok, issues, cleaned)

Check an MPC 80-column report — normally Astrometrica's `MPCReport.txt` —
before it's submitted, for the mistakes made on a real campaign, and return a
corrected version.

`issues` is a vector of `(code, line, detail)` named tuples (`line` is
the 1-based line number, `0` for the report as a whole); `ok` is `false` if
any of them is an error. Codes:

- `:empty` — nothing in it. *Error.*
- `:missing_cod` — no `COD` line: IASC's portal answers "No Telescope Code
  found at start of MPC Report", as it did for a report copied before the
  image was clicked once in Astrometrica. *Error.*
- `:cod_not_first` — a `COD` line, but not first. *Error.*
- `:wrong_code` — `COD` isn't `observatory` (`detail`: the code found; `XXX`
  is Astrometrica's default settings, not the PS1 ones). *Error.*
- `:station_mismatch` — an observation's columns 78-80 aren't
  `observatory`. *Error.*
- `:malformed_line` — neither a header line, an 80-column observation, nor
  the end line. *Error.*
- `:other_set` — an observation more than `epoch_tolerance` seconds from
  every one of `epochs` (the set's frame epochs, JD UTC mid-exposure), or
  off the set's frames (`field(ra, dec)` false): another set's line still in
  Astrometrica's report file. Both tests are needed — IASC's sets from one
  night come from the same exposures (`XY45_p01` and `XY45_p10` share their
  epochs to the second), so only the position tells them apart. *Error.*
- `:known_object` — an observation of a known object (`detail`: its name):
  its packed designation is one of `known`'s, or it lies within
  `position_tolerance` arcsec of one's position at that epoch. Clicking on a
  known asteroid by mistake put such a line into a "no moving objects"
  report. *Warning* — a known object may be reported on purpose.
- `:single_observation` — an object with one observation only; the MPC
  needs at least two. *Warning.*
- `:missing_end` — no `----- end -----` line. *Warning.*
- `:not_ascii` — a header line with accented letters (`detail`: the line),
  which the MPC asks for in TeX notation, as the cleaned report has them.
  *Warning.*

`known` is a vector of named tuples with `name` and optionally `packed`, and
`epochs`/`ra`/`dec` vectors (as [`known_objects_in_field`](@ref) returns).
`cleaned` is the report with every observation flagged `:other_set` or
`:known_object` and every malformed line removed, `COD` (`observatory`)
first and the end line last — a blank report if nothing is left.
"""
function check_mpc_report(text::AbstractString; observatory::AbstractString, epochs=nothing,
                          field=nothing, known=nothing, epoch_tolerance::Real=120.0, position_tolerance::Real=10.0)
    issues = NamedTuple{(:code, :line, :detail),Tuple{Symbol,Int,String}}[]
    flag(code, line=0, detail="") = push!(issues, (code=code, line=line, detail=String(detail)))
    lines = [rstrip(l, ['\r']) for l in split(text, '\n')]
    while !isempty(lines) && isempty(strip(lines[end]))
        pop!(lines)
    end
    if all(l -> isempty(strip(l)), lines)
        flag(:empty)
        return (ok=false, issues=issues, cleaned=blank_mpc_report(observatory))
    end

    header = String[]; kept = String[]; obs_by_object = Dict{String,Vector{Int}}()
    cod_line = 0; has_end = false; first_content = 0
    known_keys = Dict{String,String}()
    if known !== nothing
        for k in known
            for key in (hasproperty(k, :packed) ? k.packed : "", something(pack_designation(k.name), ""))
                isempty(key) || (known_keys[key] = k.name)
            end
        end
    end
    for (i, raw) in enumerate(lines)
        l = String(raw)
        isempty(strip(l)) && continue
        first_content == 0 && (first_content = i)
        if strip(l) == _MPC_REPORT_END
            has_end = true
            continue
        end
        key = length(l) >= 3 ? l[1:3] : ""
        if key in _MPC_HEADER_KEYS && (length(l) == 3 || l[4] == ' ')
            if key == "COD"
                cod_line = i
                code = strip(l[4:end])
                code == observatory || flag(:wrong_code, i, code)
                i == first_content || flag(:cod_not_first, i)
            else
                isascii(l) || flag(:not_ascii, i, l)
                push!(header, _tex_ascii(l))
            end
            continue
        end
        obs = _parse_mpc80_line(l)
        if obs === nothing
            flag(:malformed_line, i, l)
            continue
        end
        obs.station == observatory || flag(:station_mismatch, i, obs.station)
        if (epochs !== nothing && !isempty(epochs) &&
            minimum(abs(obs.jd - e) for e in epochs) * 86400 > epoch_tolerance) ||
           (field !== nothing && !field(obs.ra, obs.dec))
            flag(:other_set, i, isempty(obs.number) ? obs.provisional : obs.number)
            continue
        end
        name = get(known_keys, obs.number, get(known_keys, obs.provisional, nothing))
        if name === nothing && known !== nothing
            for k in known
                hasproperty(k, :epochs) || continue
                j = findfirst(e -> abs(e - obs.jd) * 86400 <= epoch_tolerance, k.epochs)
                j === nothing && continue
                _angular_distance_arcsec(obs.ra, obs.dec, k.ra[j], k.dec[j]) <= position_tolerance && (name = k.name; break)
            end
        end
        if name !== nothing
            flag(:known_object, i, name)
            continue
        end
        push!(kept, l)
        push!(get!(obs_by_object, obs.number * "|" * obs.provisional, Int[]), i)
    end
    cod_line == 0 && flag(:missing_cod)
    for (object, idx) in obs_by_object
        length(idx) == 1 && flag(:single_observation, idx[1], strip(replace(object, '|' => ' ')))
    end
    has_end || flag(:missing_end)
    sort!(issues; by=x -> x.line)

    errors = (:empty, :missing_cod, :cod_not_first, :wrong_code, :station_mismatch, :malformed_line, :other_set)
    cleaned = join(["COD $observatory"; header; kept; _MPC_REPORT_END], "\n") * "\n"
    return (ok=!any(x -> x.code in errors, issues), issues=issues, cleaned=cleaned)
end

# "(656932) 2016 FA12" and "2016 FA12", "(1234) Hasslacher" and "Hasslacher":
# the same object as MPCORB and SkyBoT name it.
_bare_name(name::AbstractString) = String(strip(replace(name, r"^\(\d+\)\s*" => "")))

"""
    known_objects_in_field(wcs_per_frame, epochs, image_size; mpcorb=nothing,
                           observatory, skybot=true) -> (objects, warnings)

Every catalogued minor planet whose predicted position falls on the frames at
any of `epochs` (JD UTC, one per frame), whether or not the pipeline detected
it: what Astrometrica's known-object overlay shows, for checking a set by eye
and for not measuring a known asteroid by mistake.

`image_size` is `(ny, nx)`. Positions come from `mpcorb` (what
[`read_mpcorb`](@ref) returns, propagated as in [`crossmatch_catalog`](@ref)'s
`:mpcorb`; observer positions from JPL Horizons) and, with `skybot`, from a
SkyBoT cone search at each epoch; an object both know keeps MPCORB's
position, the more current one. Each object is a named tuple: `name`,
`packed` (MPCORB's packed designation, `""` if SkyBoT only), `mag`
(predicted V), `source`, and per-frame vectors `epochs`, `ra`, `dec`, `x`,
`y` (pixels of each frame's own `wcs`). A network failure leaves that
source out and adds a line to `warnings` instead of failing.
"""
function known_objects_in_field(wcs_per_frame::AbstractVector, epochs::AbstractVector{<:Real}, image_size;
                                mpcorb=nothing, observatory::AbstractString, skybot::Bool=true)
    ny, nx = image_size
    w1 = wcs_per_frame[1]
    centre = pix_to_world(w1, Float64[nx / 2, ny / 2])
    radius = maximum(_angular_distance_arcsec(centre..., pix_to_world(w1, Float64[x, y])...)
                     for (x, y) in ((1, 1), (nx, 1), (1, ny), (nx, ny))) / 3600
    onframe(x, y) = 1 <= x <= nx && 1 <= y <= ny
    objects = NamedTuple[]
    warnings = String[]
    function add!(name, packed, mag, source, ras, decs)
        px = [world_to_pix(w, Float64[r, d]) for (w, r, d) in zip(wcs_per_frame, ras, decs)]
        any(p -> onframe(p...), px) || return
        push!(objects, (name=String(name), packed=String(packed), mag=Float64(mag), source=source,
                        epochs=collect(Float64, epochs), ra=collect(Float64, ras), dec=collect(Float64, decs),
                        x=first.(px), y=last.(px)))
    end

    if mpcorb !== nothing
        try
            orbits = mpcorb isa AbstractString ? read_mpcorb(mpcorb) : mpcorb
            observers = _observer_heliocentric(collect(Float64, epochs), observatory)
            for o in orbits
                p = _mpcorb_radec(o, epochs[1], observers[1])
                _angular_distance_arcsec(p.ra, p.dec, centre...) <= (radius + 0.1) * 3600 || continue
                ps = [_mpcorb_radec(o, e, obs) for (e, obs) in zip(epochs, observers)]
                mag = _hg_magnitude(o.H, o.G, ps[1].r, ps[1].Δ, hypot(observers[1]...))
                add!(o.name, o.packed, mag, "MPCORB", [q.ra for q in ps], [q.dec for q in ps])
            end
        catch e
            _is_unavailable(e) || rethrow()
            push!(warnings, "MPCORB positions unavailable (JPL Horizons): $(sprint(showerror, e))")
        end
    end

    if skybot
        try
            per_epoch = [Dict(m.name => m for m in _known_objects_near((ra=centre[1], dec=centre[2], epoch=e),
                                                                       radius + 0.02; observatory))
                         for e in epochs]
            have = Set(_bare_name(o.name) for o in objects)
            for name in keys(per_epoch[1])
                _bare_name(name) in have && continue
                all(d -> haskey(d, name), per_epoch) || continue
                add!(name, "", per_epoch[1][name].mv, per_epoch[1][name].source, [d[name].ra for d in per_epoch],
                     [d[name].dec for d in per_epoch])
            end
        catch e
            _is_unavailable(e) || rethrow()
            push!(warnings, "SkyBoT unavailable: $(sprint(showerror, e))")
        end
    end
    sort!(objects; by=o -> o.mag)
    return (objects=objects, warnings=warnings)
end

"""
    analyze_set(source; workdir, observatory, mpcorb=nothing, header=(;), name=nothing,
                extract_to=dirname(source), config=nothing, reference_stars=nothing,
                extension=nothing, offline=false, star_test=true, faint_test=true,
                progress=(stage, fraction) -> nothing) -> NamedTuple

Everything [`run_pipeline`](@ref) and the checks around it do for one image
set — a same-field sequence of at least 3 frames — `source` being its `.zip`,
its directory of FITS frames, or a vector of FITS paths; a frame may be
tile-compressed (`.fz`) or one image of a multi-extension file, `extension`
(an HDU number or `EXTNAME`) choosing which for a mosaic camera's
([`image_extensions`](@ref)). `observatory` is the
MPC code of the site that took them (`"F51"` for Pan-STARRS1).

1. unpack a `.zip` ([`extract_set`](@ref)) into `extract_to`, next to it by
   default, where Astrometrica can open it too; frames are taken in time
   order, whatever order they were given in;
2. copy every frame that is not a plain FITS image into one
   ([`plain_frame`](@ref)) and clean `BLANK` pixels
   ([`clean_blank_pixels`](@ref)), copies under `workdir`;
3. refine every frame's WCS against Gaia DR3, the frames together
   ([`refine_wcs_set`](@ref)), and
   measure its quality — sources at 10σ per reference star, as
   [`set_quality`](@ref) does. A frame above the limit (30), or with next to no
   valid pixels (all of one value), is left out if at least 3 others remain;
   with fewer than 3 good frames the set is `reliable = false` and not searched;
4. search the remaining frames with `config` — by default
[`pipeline_config`](@ref) at the frames' own pixel scale;
5. identify tracklets with SkyBoT (5") and, given `mpcorb`, the MPC's orbits
   (15"), confirmed in at least 3 frames (all, with 3 frames). `mpcorb` is
   used only for images within a year of its orbits' epoch: propagated
   two-body further than that they drift by arcminutes, and SkyBoT's
   integrated orbits are used instead (JPL's, while SkyBoT is unavailable);
6. check every candidate left against the known objects within 10' of it
   ([`nearby_known_objects`](@ref)): one there moving the same way is
   most likely a known object with a poor orbit — and, for recent images,
   against the MPC's NEO Confirmation Page ([`neocp_check`](@ref)); and, given
   `itf` (the file [`download_itf`](@ref) keeps, or [`read_itf`](@ref)'s
   observations), against the MPC's Isolated Tracklet File: one there was
   most likely reported already, by Pan-STARRS's own pipeline for an IASC set
   ([`itf_check`](@ref)); and, given `digest2` (the path of the MPC's `digest2`
   program), the likelihood that each is a near-Earth object
   ([`digest2_score`](@ref)), noting those at 65 or more, the score at which
   the MPC posts a tracklet to its NEO Confirmation Page;
7. list the known objects expected in the field
   ([`known_objects_in_field`](@ref)), marking which were detected;
8. write the report: the unidentified tracklets' observations (for vetting in
   Astrometrica — never to submit unchecked), or, with none, the blank report
   for "no moving objects detected" ([`blank_mpc_report`](@ref)). `header`
   holds [`mpc_report_header`](@ref)'s keywords (e.g. from
   [`astrometrica_settings`](@ref)).

`progress(stage, fraction)` is called as it goes (`stage` a `Symbol`:
`:extract`, `:clean`, `:refine`, `:search`, `:identify`, `:nearby`, `:field`,
`:report`, `:done`). `name` names a set given as files (default: their
folder's name). `reference_stars` (a table with `ra`, `dec` and, for
magnitudes, `gmag`, as [`gaia_reference_stars`](@ref) returns)
replaces the Gaia DR3 query for the astrometry and photometry: a catalogue of
one's own, or work without the network. With `offline=true` no service is asked:
Gaia DR3, SkyBoT and JPL answer as they answered before ([`answers_dir`](@ref)),
a query never answered throwing (Gaia) or leaving a warning (the known
objects), and the NEO Confirmation Page is not checked; with the frames,
`mpcorb` and `itf` as files, the same analysis then gives the same result
whether the services are down or have changed. Returns a named tuple: `name`, `paths` (the original
frames), `epochs`, `wcs` (refined, per frame), `image_size`, `ratios`,
`frames_used`, `dropped`, `reliable`, `candidates` (an
[`astrometric_calibrate`](@ref) table with `frame` indexing `paths`, and
`mag`, its 1σ `mag_err`, and `pos_err`, a position's 1σ per axis in arcsec:
the Cramér–Rao bound for the frame's point spread and noise with the error of
its astrometric fit, scaled by how far isolated Gaia stars on the frames,
measured the same way, fall from theirs at the same share of the two (never
less), which [`ades_psv`](@ref) writes as `rmsRA` and `rmsDec`),
`limiting_mag` (the magnitude of a source 5σ above the frames'
sky noise in an aperture of their FWHM, `NaN` for an unreliable set or
when no frame has a zero point: see
[`below_limit`](@ref); when only 3 frames are searched, candidates fainter
than it or with no magnitude are left out, with a warning, and with more,
the tracklets of the frame-by-frame search fainter than it unless
`faint_test=false`: a single exposure does not show them, and those found
are noise lined up), `known`
(`Dict` tracklet id => name), `stacked` (the ids found only by
[`stack_search`](@ref), which `stack=false` turns off), `unknown_ids`, `nearby`
(`nearby_known_objects`'s check of each unknown tracklet), `neocp`
(`neocp_check`'s), `itf` (`itf_check`'s, empty without `itf`),
`digest2` (tracklet id => `digest2_score`'s row, empty without `digest2`),
`expected` (from `known_objects_in_field`, each with a `detected` flag),
`report`, `report_kind` (`:blank`, `:candidates` or `:unreliable`) and
`warnings`.

`reference_frames`, paths to frames of the same field and band from other
nights, gives the frame-by-frame search a deep reference to difference
against ([`deep_reference`](@ref), [`stack_difference`](@ref)'s `reference`);
the stacked search keeps the sequence's own template: on the reference's
ZOGY significance images it found 1 synthetic asteroid of the 27 it found
without (examples/deep_reference_test.jl).

With `star_test` (the default), the points of the frame-by-frame search
that lie within their frame's FWHM of a Gaia star as bright as they are
or brighter are taken out, as what the subtraction left of that star, and a
tracklet left with fewer than 3 goes, with a warning; in a crowded field such
points line up by chance. Tracklets found by stacking are not tested.
"""
analyze_set(source; offline::Bool=false, kwargs...) =
    Base.ScopedValues.with(() -> _analyze_set(source; kwargs...), _OFFLINE => offline)

function _analyze_set(source; workdir::AbstractString, observatory::AbstractString, mpcorb=nothing, itf=nothing, digest2=nothing,
                     header=(;), name=nothing,
                     extract_to::AbstractString=dirname(abspath(source isa AbstractString ? source : first(source))),
                     config=nothing, reference_stars=nothing, stack::Bool=true, extension=nothing,
                     star_test::Bool=true, faint_test::Bool=true, progress=(stage, fraction) -> nothing, reference_frames=nothing)
    warnings = String[]
    _KNOWN_FROM_JPL[] = false
    progress(:extract, 0.0)
    set_name, paths = if source isa AbstractVector
        (basename(dirname(abspath(first(source)))), collect(String, source))
    elseif isdir(source)
        (basename(rstrip(abspath(source), '/')), _fits_in(source))
    else
        extract_set(source, extract_to)
    end
    name = something(name, set_name)
    length(paths) >= 3 || throw(ArgumentError("$name: $(length(paths)) frame(s); a set needs at least 3"))

    progress(:clean, 0.05)
    cleaned_dir = _cleaned_dir(workdir, name, paths)
    cleaned = [plain_frame(p; outdir=cleaned_dir, extension) for p in paths]
    order = sortperm([FITS(f -> frame_epoch(read_header(f[1])), p, "r") for p in cleaned])
    paths, cleaned = paths[order], cleaned[order]

    header_wcs = WCSTransform[]; epochs = Float64[]; image_size = (0, 0)
    images = Matrix{Float64}[]; masks = BitMatrix[]
    stars = reference_stars
    solve_cache = _SolveCache()
    for (k, p) in enumerate(cleaned)
        progress(:refine, 0.05 + 0.2 * (k - 1) / length(cleaned))
        image, hstr, hdr = FITS(p, "r") do f
            permutedims(Float64.(read(f[1]))), read_header(f[1], String), read_header(f[1])
        end
        image_size = size(image)
        epoch = frame_epoch(hdr)
        w, solved = _header_or_solved_wcs(image, hstr, hdr, epoch, solve_cache; reference_stars)
        # run_pipeline reads the WCS from the frame's file
        solved && (cleaned[k] = _copy_with_wcs(p, w, cleaned_dir))
        stars === nothing && (stars = _field_reference_stars(image, w, epoch))
        push!(images, image); push!(masks, fill_value_mask(image))
        push!(header_wcs, w); push!(epochs, epoch)
    end
    progress(:refine, 0.25)
    _warn_short_sequence!(warnings, images[1], masks[1], header_wcs[1], epochs)
    has_pixels = [count(.!m) >= 0.01 * length(m) for m in masks]
    refined = refine_wcs_set(images, header_wcs, stars; masks)
    images = masks = nothing
    for (k, r) in enumerate(refined)
        r.shift_only && push!(warnings, "frame $k: too few Gaia stars; only the header WCS's offset corrected")
        r.refined || r.shift_only || push!(warnings, "frame $k: astrometric refinement failed; header WCS kept")
    end
    wcs = [r.wcs for r in refined]
    ratios = [r.n_detections / max(length(stars), 1) for r in refined]
    mpcorb = _mpcorb_for(mpcorb, epochs, warnings)
    good = findall(k -> ratios[k] <= _MAX_DETECTIONS_PER_REFERENCE_STAR && has_pixels[k], eachindex(ratios))
    reliable = length(good) >= 3
    used = reliable ? good : collect(eachindex(paths))
    dropped = setdiff(eachindex(paths), used)
    _warn_dropped_frames!(warnings, dropped, used)

    candidates = Table(id=Int[], frame=Int[], x=Int[], y=Int[], ra=Float64[], dec=Float64[], epoch=Float64[],
                       mag=Float64[], mag_err=Float64[], pos_err=Float64[])
    known = Dict{Int,String}()
    stacked = Set{Int}()
    limiting_mag = NaN
    if reliable
        progress(:search, 0.3)
        cfg = something(config, pipeline_config(_pixel_scale_arcsec(wcs[used[1]], image_size); n_frames=length(used),
                                                      image_size, epochs=epochs[used]))
        deep = reference_frames === nothing ? nothing :
               deep_reference(reference_frames, wcs[used[1]], image_size; reference_stars=stars,
                              outdir=mkpath(joinpath(cleaned_dir, "reference")), extension)
        found = run_pipeline(cleaned[used]; cfg..., reference_stars=stars, difference_reference=deep)
        if stack
            progress(:stack, 0.6)
            extra = _stacked_tracklets(cleaned[used], wcs[used], epochs[used], found, cfg.match_radius,
                                       get(cfg, :max_negative, Inf))
            stacked = Set(extra.id)
            found = vcat(found, extra)
        end
        # per axis, the scatter of a star about the fit; unknown where only an offset was fitted
        fit_err = [r.refined ? r.rms_arcsec / sqrt(2) : NaN for r in refined[used]]
        measured = _measure_candidates(cleaned[used], found; reference_stars=stars, wcs=wcs[used], wcs_err=fit_err)
        limiting_mag = measured.limit
        if !isempty(found)
            mags = measured.mags
            candidates = Table(id=collect(found.id), frame=used[found.frame], x=collect(found.x), y=collect(found.y),
                               ra=collect(found.ra), dec=collect(found.dec), epoch=collect(found.epoch), mag=mags,
                               mag_err=measured.mag_errs, pos_err=measured.pos_errs)
            star_test && (candidates = _without_stars(candidates, measured.fwhms, stars, stacked, min(3, length(used)), warnings))
            if length(used) == 3
                candidates = _without_faint(candidates, limiting_mag, warnings)
            elseif faint_test
                candidates = _without_faint(candidates, limiting_mag, warnings; spare=stacked,
                                            why="a single exposure does not show them")
            end
            progress(:identify, 0.75)
            known = _identify_tracklets(candidates, mpcorb, observatory, min(3, length(used)), warnings)
        end
    end

    # every candidate left: is a known object near it, moving the same way?
    nearby = Dict{Int,Any}()
    neocp = Dict{Int,Any}()
    in_itf = Dict{Int,Vector{NamedTuple}}()
    scores = Dict{Int,NamedTuple}()
    unknown_rows = filter(r -> !haskey(known, r.id), collect(candidates))
    if !isempty(unknown_rows)
        progress(:nearby, 0.8)
        check = nearby_known_objects(unknown_rows; observatory, mpcorb)
        nearby = check.checks
        append!(warnings, check.warnings)
        on_neocp = neocp_check(unknown_rows; observatory)
        neocp = on_neocp.checks
        append!(warnings, on_neocp.warnings)
        if itf !== nothing
            in_itf = itf_check(unknown_rows, itf isa AbstractString ? read_itf(itf, epochs) : itf)
            isempty(in_itf) || push!(warnings, "$(length(in_itf)) of the unidentified tracklets are already in the MPC's Isolated Tracklet File: " *
                                            join(sort(unique(m.trksub for ms in values(in_itf) for m in ms)), ", "))
        end
        if digest2 !== nothing
            for s in digest2_score(unknown_rows, observatory; digest2_path=digest2)
                scores[s.id] = (rms=s.rms, int_score=s.int_score, neo_score=s.neo_score, n22_score=s.n22_score, n18_score=s.n18_score)
            end
            neo = sort([id for (id, s) in scores if s.neo_score >= 65])
            isempty(neo) || push!(warnings, "tracklets with a digest2 NEO score of 65 or more, the MPC's threshold for its NEO Confirmation Page: " * join(neo, ", "))
        end
    end

    progress(:field, 0.85)
    field = known_objects_in_field(wcs, epochs, image_size; mpcorb, observatory)
    append!(warnings, field.warnings)
    detected_names = Set(_bare_name(n) for n in values(known))
    expected = [merge(o, (detected=_bare_name(o.name) in detected_names,)) for o in field.objects]

    progress(:report, 0.95)
    unknown_ids = sort(setdiff(unique(candidates.id), keys(known)))
    report, report_kind = if !reliable
        blank_mpc_report(observatory; header...), :unreliable
    elseif isempty(unknown_ids)
        blank_mpc_report(observatory; header...), :blank
    else
        mpc_report(Table(filter(r -> r.id in unknown_ids, collect(candidates))), observatory;
                   trksub_prefix="P", header...), :candidates
    end
    _KNOWN_FROM_JPL[] && pushfirst!(warnings, "SkyBoT unavailable: known objects from JPL's Small-Body Identification service")
    progress(:done, 1.0)
    return (name=name, paths=paths, epochs=epochs, wcs=wcs, image_size=image_size, ratios=ratios,
            frames_used=used, dropped=dropped, reliable=reliable, candidates=candidates, limiting_mag=limiting_mag,
            known=known, stacked=stacked,
            unknown_ids=unknown_ids, nearby=nearby, neocp=neocp, itf=in_itf, digest2=scores, expected=expected, report=report, report_kind=report_kind,
            warnings=warnings)
end

# With three frames no further frame can confirm a tracklet: noise lines up
# by the thousand on dense fields, each one a query to the catalogues. A
# tracklet with no magnitude in any frame shows no light above the sky in them.
function _without_faint(candidates, limiting_mag, warnings; spare=Set{Int}(),
                        why="with 3 frames, nothing can confirm them")
    isfinite(limiting_mag) || return candidates
    faint = below_limit(candidates, limiting_mag)
    for id in unique(candidates.id)
        all(isnan, candidates.mag[candidates.id .== id]) && push!(faint, id)
    end
    setdiff!(faint, spare)
    isempty(faint) && return candidates
    n = length(unique(candidates.id))
    push!(warnings, "$(length(faint)) of $n candidates left out, fainter than this set's limit " *
                    "(V $(round(limiting_mag; digits=1))): $why")
    return candidates[findall(id -> !(id in faint), candidates.id)]
end

# Points within their frame's FWHM of a Gaia star no more than 0.5 mag fainter
# (G against the frame's band) are that star, left by the subtraction.
function _without_stars(candidates, fwhms, stars, spare, min_points, warnings)
    (stars === nothing || isempty(stars) || !hasproperty(stars, :gmag)) && return candidates
    by_dec = sortperm(stars.dec)
    decs = stars.dec[by_dec]
    on_star = falses(length(candidates))
    for i in eachindex(on_star)
        m, r = candidates.mag[i], fwhms[i] / 3600
        (candidates.id[i] in spare || !isfinite(m) || !isfinite(r)) && continue
        ra, dec = candidates.ra[i], candidates.dec[i]
        for k in by_dec[searchsortedfirst(decs, dec - r):searchsortedlast(decs, dec + r)]
            if stars.gmag[k] <= m + 0.5 && hypot((stars.ra[k] - ra) * cosd(dec), stars.dec[k] - dec) < r
                on_star[i] = true
                break
            end
        end
    end
    any(on_star) || return candidates
    kept = candidates[.!on_star]
    counts = Dict{Int,Int}()
    foreach(id -> counts[id] = get(counts, id, 0) + 1, kept.id)
    gone = Set(id for id in unique(candidates.id) if get(counts, id, 0) < min_points && !(id in spare))
    push!(warnings, "$(count(on_star)) points on Gaia stars as bright as they are left out, and with them " *
                    "$(length(gone)) of $(length(unique(candidates.id))) candidates: what the subtraction left of stars")
    return kept[findall(id -> !(id in gone), kept.id)]
end

# stack_search's tracklets that the frame-by-frame search didn't find: none
# with a point within `radius` pixels of one of `found`'s in the same frame.
function _stacked_tracklets(paths, wcss, epochs, found, radius, max_negative)
    images = [FITS(f -> permutedims(Float64.(read(f[1]))), p, "r") for p in paths]
    masks = [fill_value_mask(img) for img in images]
    new = stack_search(images, wcss, epochs; masks, max_negative).tracklets
    rows = collect(found)
    seen(r) = any(f -> f.frame == r.frame && hypot(f.x - r.x, f.y - r.y) <= radius, rows)
    ids = [id for id in unique(new.id) if !any(seen, filter(r -> r.id == id, collect(new)))]
    first_id = maximum(found.id; init=0)
    renumber = Dict(id => first_id + i for (i, id) in enumerate(ids))
    keep = findall(id -> haskey(renumber, id), new.id)
    return Table(id=[renumber[i] for i in new.id[keep]], frame=new.frame[keep], x=new.x[keep], y=new.y[keep],
                 ra=new.ra[keep], dec=new.dec[keep], epoch=new.epoch[keep])
end

# Three frames are the fewest a tracklet can be seen in, and their median
# removes less: noise lines up far more often.
function _warn_dropped_frames!(warnings, dropped, used)
    isempty(dropped) && return
    push!(warnings, "$(length(dropped)) of $(length(dropped) + length(used)) frames left out as bad ($(join(dropped, ", "))): " *
                    "$(length(used)) searched" * (length(used) <= 3 ? "; with so few, expect many false candidates" : ""))
end

# The difference images subtract the sequence's median: an object moving
# less than about 4 times the seeing across all the frames is in that median
# and subtracts itself away. Warned past 10"/h, which IASC sets (~50 min,
# ~1" seeing: 4-5"/h) don't reach.
function _warn_short_sequence!(warnings, image, mask, wcs, epochs)
    fwhm = try
        _measure_fwhm(image, mask) * _pixel_scale_arcsec(wcs, size(image))
    catch
        return
    end
    hours = (maximum(epochs) - minimum(epochs)) * 24
    slowest = 4 * fwhm / hours
    slowest > 10.0 || return
    push!(warnings, "the frames span $(round(Int, 60hours)) min: objects slower than $(round(Int, slowest))\"/h " *
                    "move less than 4 times the seeing ($(round(fwhm; digits=1))\") across them and are subtracted with the stars")
end

# MPCORB's orbits osculate at one epoch; propagated two-body further than
# this from it they drift by arcminutes, so the file is set aside.
const _MPCORB_MAX_DAYS = 365

function _mpcorb_for(mpcorb, epochs, warnings)
    mpcorb === nothing && return nothing
    orbits = mpcorb isa AbstractString ? read_mpcorb(mpcorb) : mpcorb
    isempty(orbits) && return orbits
    epoch = median(o.epoch for o in Iterators.take(orbits, 1000))
    days = maximum(abs(e - epoch) for e in epochs)
    days <= _MPCORB_MAX_DAYS && return orbits
    push!(warnings, "MPC orbit file not used: its orbits are for $(round(Int, days)) days from these " *
                    "images, too far for two-body propagation; known objects from SkyBoT")
    return nothing
end

# Tracklet id => known object's name, matched in at least `min_frames` rows (a star
# near a track matches in one); MPCORB's name wins, as it carries the number.
function _identify_tracklets(candidates, mpcorb, observatory, min_frames, warnings)
    rows = collect(candidates)
    sources = Any[(:skybot, (; radius=5.0, observatory))]
    mpcorb === nothing || pushfirst!(sources, (:mpcorb, (; radius=15.0, mpcorb, observatory)))
    known = Dict{Int,String}()
    for (catalog, kw) in sources
        matches = try
            crossmatch_catalog(rows, catalog; kw...)
        catch e
            _is_unavailable(e) || rethrow()
            push!(warnings, "$catalog unavailable: $(sprint(showerror, e))")
            continue
        end
        hits = Dict{Tuple{Int,String},Int}()
        for m in matches                        # one match per row and object
            hits[(m.id, m.name)] = get(hits, (m.id, m.name), 0) + 1
        end
        for ((id, name), n) in sort(collect(hits); by=first)
            n >= min_frames && !haskey(known, id) && (known[id] = name)
        end
    end
    return known
end

"""
    frame_footprint(wcs_per_frame, image_size; margin=0) -> Function

`(ra, dec) -> Bool`: whether a sky position falls on any of the frames
(`image_size = (ny, nx)`, `margin` pixels of slack) — the `field` test
[`check_mpc_report`](@ref) takes.
"""
function frame_footprint(wcs_per_frame::AbstractVector, image_size; margin::Real=0)
    ny, nx = image_size
    return function (ra, dec)
        any(wcs_per_frame) do w
            x, y = world_to_pix(w, Float64[ra, dec])
            1 - margin <= x <= nx + margin && 1 - margin <= y <= ny + margin
        end
    end
end
