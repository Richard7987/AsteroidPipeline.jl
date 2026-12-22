const _SIMBAD_TAP_URL = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
const _VIZIER_TAP_URL = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
const _SIMBAD_CFA_TAP_URL = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
const _AAVSO_VSX_URL = "https://vsx.aavso.org/index.php"

# The SkyBoT service moved here from vo.imcce.fr, which now answers 403.
const _SKYBOT_URL = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"

# Candidates per TAP request for :vsx/:simbad: kept small on these shared,
# anonymous CDS services, not measured against their limit.
const _CDS_BATCH_SIZE = 50

"""
    crossmatch_catalog(candidates, catalog::Symbol; radius::Real,
                       observatory::Union{Nothing,AbstractString}=nothing, mpcorb=nothing)

Cross-match candidate tracklets against a known-object catalog
(`:skybot`, `:mpcorb`, `:vsx` or `:simbad`) within `radius` arcseconds, to
separate known objects from candidates warranting human verification.

`candidates` is an iterable of rows with `id`, `ra`, `dec` fields (degrees,
J2000), such as the table returned by [`astrometric_calibrate`](@ref);
`:skybot` and `:mpcorb` also need each row's `epoch` (Julian Date).

- `:skybot` asks IMCCE's SkyBoT for the solar-system objects at each row's
  epoch, or, while SkyBoT is unavailable, JPL's Small-Body Identification
  service (see [`_known_objects_near`](@ref)).
- `:mpcorb` propagates the Minor Planet Center's orbits in an `MPCORB.DAT`
  file (`mpcorb`: its path, or [`read_mpcorb`](@ref)'s result) to each
  row's epoch (see [`_crossmatch_mpcorb`](@ref)); same columns as `:skybot`.
- `:vsx` and `:simbad` query each CDS TAP service with one `OR`-chained
  ADQL cone per candidate, `_CDS_BATCH_SIZE` (50) per request, and assign
  each returned row to its candidates client-side. (TAP `UPLOAD` and ADQL
  `UNION` don't work on these services.) VSX rows carry variability class,
  magnitudes and period. While the CDS is down, SIMBAD's copy at Harvard
  and AAVSO's VSX answer instead, with a warning.

Every result has `id`, `ra`, `dec` and `distance_arcsec`, one row per
(candidate, match) pair; a candidate `id` absent from it has no known
counterpart in `catalog`.

For `:skybot` and `:mpcorb`, `observatory` (an MPC code, e.g. `"F51"` for
Pan-STARRS1, `"I41"` for ZTF) computes each position from that site rather
than the Earth's centre. Leave it unset only for distant objects: parallax
moves a near one by many arcseconds (~15" for a Mars-crosser seen from F51).

Each row is matched at its own `epoch`, so passing *every* row of a
tracklet and counting matches per `(id, name)` checks that the tracklet
follows the object frame by frame. One matched point is a weak test: a
static star near a known asteroid's track matches once.
"""
function crossmatch_catalog(candidates, catalog::Symbol; radius::Real,
                            observatory::Union{Nothing,AbstractString}=nothing, mpcorb=nothing)
    observatory === nothing || catalog in (:skybot, :mpcorb) ||
        throw(ArgumentError("observatory only applies to :skybot and :mpcorb"))
    observatory === nothing || length(observatory) == 3 ||
        throw(ArgumentError("observatory must be a 3-character MPC observatory code"))
    if catalog === :skybot
        return _crossmatch_skybot(candidates, radius; observatory)
    elseif catalog === :mpcorb
        mpcorb === nothing && throw(ArgumentError(":mpcorb needs `mpcorb`, a path to MPCORB.DAT or read_mpcorb's result"))
        return _crossmatch_mpcorb(candidates, radius; mpcorb, observatory)
    elseif catalog === :simbad
        return _crossmatch_simbad(candidates, radius)
    elseif catalog === :vsx
        return _crossmatch_vsx(candidates, radius)
    else
        throw(ArgumentError("unknown catalog $(repr(catalog)); expected :skybot, :mpcorb, :vsx, or :simbad"))
    end
end

"""
    _tap_query(url, query) -> CSV.File

Run `query` (an ADQL string) as a synchronous TAP query against `url`,
returning the CSV response parsed by `CSV.File`. Shared by
`_crossmatch_simbad`, `_crossmatch_vsx` and [`gaia_reference_stars`](@ref).

A request that stops receiving data for `_CATALOG_IDLE_TIMEOUT` seconds
is abandoned (`HTTP.TimeoutError`) instead of waiting forever. Retried
`_TAP_ATTEMPTS` tries in all on a failure of the service itself (see
[`_is_service_failure`](@ref)), never on a 4xx answer.
"""
_tap_query(url::AbstractString, query::AbstractString) = CSV.File(IOBuffer(_tap_csv(url, query)))

# The query's answer as CSV text
function _tap_csv(url::AbstractString, query::AbstractString)
    respond = _TAP_RESPONSES[]
    return respond === nothing ? _tap_text(url, query) : respond(url, query)
end

function _tap_text(url::AbstractString, query::AbstractString)
    make_body() = HTTP.Form(Dict(
        "REQUEST" => "doQuery", "LANG" => "ADQL", "FORMAT" => "csv", "QUERY" => query))
    retryable(e) = _is_service_failure(e) && !_is_query_timeout(e)
    return _with_retries(_TAP_ATTEMPTS; retryable, backoff=_TAP_BACKOFF) do
        _tap_answered(String(HTTP.post(url, [], make_body(); read_idle_timeout=_CATALOG_IDLE_TIMEOUT).body))
    end
end

# A TAP service's CSV, or a TAPServiceError for a page in its place: the ESA
# archive, down for maintenance on 2026-11-23, answered with status 200 and an
# HTML page, which would otherwise be kept as the answer.
function _tap_answered(text::AbstractString)
    startswith(lstrip(text), "<") && throw(TAPServiceError(first(strip(text), 120)))
    return text
end

# A TAP service answering with a page (HTML or XML) behind a success status:
# the service failing, so the next copy of the catalogue is asked.
struct TAPServiceError <: Exception
    message::String
end
Base.showerror(io::IO, e::TAPServiceError) = print(io, "TAP service answered with a page, not CSV: ", e.message)

# `(url, query) -> CSV text` answering every TAP query in place of the
# services, when set: the tests' recorded answers
const _TAP_RESPONSES = Ref{Any}(nothing)

# `(key, request) -> body` answering astrometry.net's, the NEOCP's and AAVSO's requests
# in place of the services, when set: the tests' recorded answers. `request()`
# makes the request; `key` names it without what differs between runs.
const _WEB_RESPONSES = Ref{Any}(nothing)

function _web_body(request, key::AbstractString)
    respond = _WEB_RESPONSES[]
    return respond === nothing ? request() : respond(key, request)
end

# When each service last failed
const _SERVICE_DOWN = Dict{String,Float64}()
const _SERVICE_DOWN_LOCK = ReentrantLock()
const _SERVICE_DOWN_SECONDS = 900

# The answer of the first of `services`, `(url, name, ask)`, that gives one. A
# service that failed a moment ago is tried last, so an outage costs its
# timeouts once, not at every query.
function _first_answer(services)
    down = lock(() -> Set(u for (u, t) in _SERVICE_DOWN if time() - t < _SERVICE_DOWN_SECONDS), _SERVICE_DOWN_LOCK)
    order = sort(collect(services); by=s -> s[1] in down)
    for (k, (url, name, ask)) in enumerate(order)
        try
            answer = ask()
            lock(() -> delete!(_SERVICE_DOWN, url), _SERVICE_DOWN_LOCK)
            return answer
        catch e
            ((_is_service_failure(e) || _is_access_refused(e)) && k < length(order)) || rethrow()
            lock(() -> _SERVICE_DOWN[url] = time(), _SERVICE_DOWN_LOCK)
            @warn "$name unavailable; trying $(order[k+1][2])" reason = _brief(e)
        end
    end
end

# `f()`, tried up to `attempts` times while `retryable(e)`, waiting `backoff`
# seconds and doubling it each time; the last failure propagates.
function _with_retries(f, attempts::Integer; retryable=_is_service_failure, backoff::Real=2.0)
    for attempt in 1:attempts
        try
            return f()
        catch e
            (retryable(e) && attempt < attempts) || rethrow()
            sleep(backoff * 2.0^(attempt - 1))
        end
    end
end

# `f()` given at most `seconds`, else an HTTP.TimeoutError, which is retried.
# HTTP.jl's read_idle_timeout did not end a TLS read that SkyBoT left
# waiting for hours; this deadline does. The stalled task is left behind.
function _with_deadline(f, seconds::Real)
    t = @async f()
    timedwait(() -> istaskdone(t), seconds; pollint=0.5) === :ok ||
        throw(HTTP.TimeoutError("request", round(Int64, seconds * 1e9)))
    istaskfailed(t) && throw(_task_root(TaskFailedException(t)))
    return fetch(t)
end

const _TAP_ATTEMPTS = 3
const _TAP_BACKOFF = 10.0

# A query the service gave up on as too long (408): asked again whole it
# would fail again, so it is split instead (_complete_answer).
_is_query_timeout(e) = e isa HTTP.StatusError && e.status == 408

"""
    _is_service_failure(e) -> Bool

Whether `e` is the catalog *service* failing — unreachable, reset, TLS
or protocol trouble, a timeout (408 among them), a 5xx status — which a
retry (or another copy of the catalog) can get past, as opposed to another
4xx status, which means the query itself is wrong and would fail anywhere.
"""
_is_service_failure(e) = e isa Base.IOError || e isa TAPServiceError ||
                         (e isa HTTP.HTTPError && !(e isa HTTP.StatusError && e.status < 500 && e.status != 408))

# An error in one line for a warning: a service's answer can be a whole page
function _brief(e; limit::Integer=160)
    shown = try
        sprint(showerror, e)
    catch                      # an error built without its request can't be shown
        e isa HTTP.StatusError ? "HTTP status $(e.status)" : string(typeof(e))
    end
    lines = filter(!isempty, strip.(split(shown, '\n')))
    text = isempty(lines) ? string(typeof(e)) : String(first(lines))
    length(text) <= limit ? text : first(text, limit - 1) * "…"
end

# A public catalogue copy refusing an anonymous query (401, 403, 429: the ESA
# archive answered 401 to a cone search on 2026-11-23): that copy failing, not
# the query, so the next copy is asked.
_is_access_refused(e) = e isa HTTP.StatusError && e.status in (401, 403, 429)

# Seconds a catalog request may go without receiving data: an idle limit,
# so a large result that keeps streaming is never cut off.
const _CATALOG_IDLE_TIMEOUT = 60

"""
    _cds_batch_query(select, table, ra_col, dec_col, batch, radius_deg) -> String

An ADQL synchronous query matching rows of `table` against *any* member
of `batch` (an iterable of rows with `ra`/`dec` fields): one
`CONTAINS(...) = 1` cone-search clause per candidate, `OR`-chained into a
single request (see [`crossmatch_catalog`](@ref)). Shared by
`_crossmatch_simbad` and `_crossmatch_vsx`; which candidate a row matched
is resolved client-side.
"""
function _cds_batch_query(select::AbstractString, table::AbstractString,
                           ra_col::AbstractString, dec_col::AbstractString,
                           batch, radius_deg::Real)
    point = "POINT('ICRS', $ra_col, $dec_col)"
    conditions = ["CONTAINS($point, CIRCLE('ICRS', $(c.ra), $(c.dec), $radius_deg)) = 1" for c in batch]
    return "SELECT $select FROM $table WHERE " * join(conditions, " OR ")
end

"""
    _angular_distance_arcsec(ra1, dec1, ra2, dec2) -> Float64

Great-circle angular distance (haversine formula — accurate at any
declination, including near the poles, unlike a flat small-angle
approximation) between two `(ra, dec)` points in degrees, returned in
arcseconds. Used to resolve which candidate in a
[`_cds_batch_query`](@ref) batch each returned row actually matches,
since ADQL's own `DISTANCE` needs one fixed reference point per query and
a batch has several.
"""
function _angular_distance_arcsec(ra1::Real, dec1::Real, ra2::Real, dec2::Real)
    deg2rad = pi / 180
    phi1, phi2 = dec1 * deg2rad, dec2 * deg2rad
    dphi = (dec2 - dec1) * deg2rad
    dlambda = (ra2 - ra1) * deg2rad
    a = sin(dphi / 2)^2 + cos(phi1) * cos(phi2) * sin(dlambda / 2)^2
    return 2 * asin(min(1.0, sqrt(a))) / deg2rad * 3600
end

_nan_if_missing(x) = x === missing ? NaN : Float64(x)

function _crossmatch_simbad(candidates, radius::Real)
    0 < radius <= 180 || throw(ArgumentError("radius must be in (0, 180] arcsec"))
    radius_deg = radius / 3600

    id = Int[]; name = String[]; ra = Float64[]; dec = Float64[]; distance_arcsec = Float64[]
    for batch in Iterators.partition(collect(candidates), _CDS_BATCH_SIZE)
        query = _cds_batch_query("main_id, ra, dec", "basic", "ra", "dec", batch, radius_deg)
        text = _first_answer(((_SIMBAD_TAP_URL, "SIMBAD", () -> _tap_csv(_SIMBAD_TAP_URL, query)),
                              (_SIMBAD_CFA_TAP_URL, "SIMBAD's copy at Harvard", () -> _tap_csv(_SIMBAD_CFA_TAP_URL, query))))
        for row in CSV.File(IOBuffer(text))
            for c in batch
                d = _angular_distance_arcsec(c.ra, c.dec, row.ra, row.dec)
                d > radius && continue
                push!(id, c.id)
                push!(name, String(row.main_id))
                push!(ra, row.ra)
                push!(dec, row.dec)
                push!(distance_arcsec, d)
            end
        end
    end

    return Table(; id, name, ra, dec, distance_arcsec)
end

function _crossmatch_vsx(candidates, radius::Real)
    0 < radius <= 180 || throw(ArgumentError("radius must be in (0, 180] arcsec"))
    radius_deg = radius / 3600

    id = Int[]; name = String[]; class = String[]; ra = Float64[]; dec = Float64[]
    mag_max = Float64[]; mag_min = Float64[]; period = Float64[]; distance_arcsec = Float64[]
    for batch in Iterators.partition(collect(candidates), _CDS_BATCH_SIZE)
        rows = _first_answer(((_VIZIER_TAP_URL, "VizieR", () -> _vsx_from_vizier(batch, radius_deg)),
                              (_AAVSO_VSX_URL, "AAVSO's VSX", () -> _vsx_from_aavso(batch, radius_deg))))
        for row in rows
            for c in batch
                d = _angular_distance_arcsec(c.ra, c.dec, row.ra, row.dec)
                d > radius && continue
                push!(id, c.id)
                push!(name, row.name)
                push!(class, row.class)
                push!(ra, row.ra)
                push!(dec, row.dec)
                push!(mag_max, row.mag_max)
                push!(mag_min, row.mag_min)
                push!(period, row.period)
                push!(distance_arcsec, d)
            end
        end
    end

    return Table(; id, name, class, ra, dec, mag_max, mag_min, period, distance_arcsec)
end

function _vsx_from_vizier(batch, radius_deg)
    query = _cds_batch_query("Name, Type, RAJ2000, DEJ2000, max, min, Period", "\"B/vsx/vsx\"",
                             "RAJ2000", "DEJ2000", batch, radius_deg)
    # VizieR pads Name/Type with spaces; unstripped, every comparison fails.
    return [(name=String(strip(row.Name)), class=String(strip(row.Type)), ra=row.RAJ2000, dec=row.DEJ2000,
             mag_max=_nan_if_missing(row.max), mag_min=_nan_if_missing(row.min), period=_nan_if_missing(row.Period))
            for row in _tap_query(_VIZIER_TAP_URL, query)]
end

# One request per candidate: AAVSO's API has only single cones. A magnitude is
# written "16.98 G", "<18.5 V", or as an amplitude, "(0.30) V", as VizieR's are.
function _vsx_from_aavso(batch, radius_deg)
    number(s) = (m = match(r"\d+(\.\d+)?", s); m === nothing ? NaN : parse(Float64, m.match))
    rows = Dict{String,NamedTuple}()
    for c in batch
        url = @sprintf("%s?view=api.list&format=json&ra=%.6f&dec=%.6f&radius=%.6f", _AAVSO_VSX_URL, c.ra, c.dec, radius_deg)
        body = _web_body(url) do
            _with_retries(_TAP_ATTEMPTS) do
                HTTP.get(url; read_idle_timeout=_CATALOG_IDLE_TIMEOUT).body
            end
        end
        found = JSON.parse(String(body))["VSXObjects"]
        isempty(found) && continue
        for o in found["VSXObject"]
            rows[o["Name"]] = (name=String(o["Name"]), class=String(get(o, "VariabilityType", "")),
                               ra=parse(Float64, o["RA2000"]), dec=parse(Float64, o["Declination2000"]),
                               mag_max=number(get(o, "MaxMag", "")), mag_min=number(get(o, "MinMag", "")),
                               period=number(get(o, "Period", "")))
        end
    end
    return collect(values(rows))
end

"""
    _skybot_matches(c, radius_deg) -> Vector{NamedTuple}

One SkyBoT cone-search request for a single candidate `c`, run one task
per candidate by [`_crossmatch_skybot`](@ref).

Up to `_SKYBOT_ATTEMPTS` tries on any `HTTP.HTTPError` or
[`SkyBoTServiceError`](@ref) (SkyBoT failing server-side behind HTTP 200,
which clears on a resend). `fetch` is the HTTP call itself, injectable so
the retries can be tested without the network.

At some epochs (2009 in Pan-STARRS1's archive, on 2026-11-12 in half the
tries) SkyBoT answers "comet conesearch -> Bad request: Epoch … not
available" for the whole cone; it is then asked again without comets
(`-objFilter=110`), and its asteroids are found.

The cone asked of SkyBoT is never smaller than `_SKYBOT_MIN_CONE` (2′),
and matches beyond `radius_deg` are dropped here: asked for 5″, SkyBoT
missed a known asteroid 0.94″ from the centre in two of four ZTF frames.
"""
function _skybot_matches(c, radius_deg::Real;
                         observatory::Union{Nothing,AbstractString}=nothing,
                         fetch=query -> _kept_answer(() -> _skybot_text(_with_deadline(_SKYBOT_DEADLINE) do
                                                         HTTP.get(_SKYBOT_URL; query=query, read_idle_timeout=_CATALOG_IDLE_TIMEOUT)
                                                     end),
                                                     "skybot", _answer_key(_SKYBOT_URL, query); keep=_skybot_answered),
                         backoff_seconds::Real=1.0)
    query = Dict(
        "-ra" => string(c.ra), "-dec" => string(c.dec), "-rd" => string(max(radius_deg, _SKYBOT_MIN_CONE)),
        # SkyBoT reads a JD in scientific notation ("2.4592886174e6") as no epoch.
        "-ep" => @sprintf("%.6f", c.epoch), "-mime" => "text", "-output" => "object",
    )
    # this service ignores the old `-loc` and computes geocentric positions
    observatory === nothing || (query["-observer"] = observatory)
    retryable(e) = e isa HTTP.HTTPError || e isa SkyBoTServiceError
    return _with_retries(_SKYBOT_ATTEMPTS; retryable, backoff=backoff_seconds) do
        text = fetch(query)
        # at some epochs SkyBoT has no comets and fails the whole cone; asked again without them
        if occursin(r"comet.*not available"i, text)
            query["-objFilter"] = "110"
            text = fetch(query)
        end
        filter(m -> m.distance_arcsec <= radius_deg * 3600, _parse_skybot(text))
    end
end

# Whether SkyBoT answered (objects, none, or no comets at that epoch), not failed
_skybot_answered(text) = occursin(r"comet.*not available"i, text) ||
                         (try _parse_skybot(text); true catch e; e isa SkyBoTServiceError || rethrow(); false end)

# The smallest cone _skybot_matches asks for, in degrees (see its docstring).
const _SKYBOT_MIN_CONE = 2 / 60

"""
    _known_objects_near(c, radius_deg; observatory=nothing) -> Vector{NamedTuple}

The known solar-system objects within `radius_deg` of `c` (`ra`, `dec`,
`epoch`), as [`_skybot_matches`](@ref) returns them plus a `source` field:
from SkyBoT, or, while SkyBoT is unavailable, from JPL's Small-Body
Identification service ([`_jpl_field`](@ref)). Once SkyBoT fails it is not
asked again for `_SKYBOT_RETRY_AFTER` seconds, so a list of candidates doesn't
wait out its retries one by one. Throws only if both services fail.
"""
function _known_objects_near(c, radius_deg::Real; observatory::Union{Nothing,AbstractString}=nothing)
    if _OFFLINE[] || time() >= _SKYBOT_DOWN_UNTIL[]
        try
            return [merge(m, (source="SkyBoT",)) for m in _skybot_matches(c, radius_deg; observatory)]
        catch e
            _is_unavailable(e) || rethrow()
            # concurrent searches can fail together; one log line is enough
            if !(e isa OfflineAnswerMissing)
                time() >= _SKYBOT_DOWN_UNTIL[] && @warn "SkyBoT unavailable; known objects from JPL" reason = _brief(e)
                _SKYBOT_DOWN_UNTIL[] = time() + _SKYBOT_RETRY_AFTER
            end
        end
    end
    field = _jpl_field(c, radius_deg, something(observatory, "500"))
    _KNOWN_FROM_JPL[] = true
    hours = (c.epoch - field.epoch) * 24
    matches = NamedTuple[]
    for o in field.objects
        dec = o.dec + o.dec_rate * hours / 3600
        ra = o.ra + o.ra_rate * hours / 3600 / cosd(o.dec)
        d = _angular_distance_arcsec(c.ra, c.dec, ra, dec)
        d <= radius_deg * 3600 &&
            push!(matches, (name=o.name, ra=mod(ra, 360), dec=dec, class="", mv=o.mv, distance_arcsec=d, source="JPL"))
    end
    return matches
end

const _SKYBOT_RETRY_AFTER = 600
const _SKYBOT_DOWN_UNTIL = Ref(0.0)
const _JPL_DOWN_UNTIL = Ref(0.0)
const _JPL_LAST_ERROR = Ref{Any}(nothing)
# Set when a search fell back to JPL, so analyze_set can say so once.
const _KNOWN_FROM_JPL = Ref(false)

"""
    _jpl_field(c, radius_deg, observatory) -> (ra, dec, half_width, epoch, observatory, objects)

The objects JPL's Small-Body Identification service places in a square field
around `c` at `c.epoch`, seen from `observatory` (an MPC code), with their
positions (degrees) and rates (″/h, the RA rate times cos Dec): a field
already fetched is reused when it covers the cone and lies within
`_JPL_MAX_HOURS` of `c.epoch`, where its objects are moved along their rates.
Its second pass, the one with precise positions, takes a minute or more,
hence one query per field rather than one per candidate. Once it fails
(on 2026-11-11 it answered HTTP 504 after 6 minutes, three times over), it
is not asked again for `_SKYBOT_RETRY_AFTER` seconds: the same error is
thrown at once.
"""
function _jpl_field(c, radius_deg::Real, observatory::AbstractString)
    lock(_JPL_LOCK) do
        for f in _JPL_FIELDS
            f.observatory == observatory && abs(c.epoch - f.epoch) * 24 <= _JPL_MAX_HOURS || continue
            Δra = abs(mod(c.ra - f.ra + 180, 360) - 180) * cosd(c.dec)
            (Δra + radius_deg <= f.half_width && abs(c.dec - f.dec) + radius_deg <= f.half_width) && return f
        end
        # once it fails, the candidates waiting here fail at once rather than in turn
        !_OFFLINE[] && time() < _JPL_DOWN_UNTIL[] && throw(_JPL_LAST_ERROR[])
        half_width = max(_JPL_HALF_WIDTH, 1.2 * radius_deg)
        query = Dict("mpc-code" => observatory, "obs-time" => @sprintf("%.6f", c.epoch),
                     "fov-ra-center" => _jpl_sexagesimal(c.ra / 15, "-"),
                     "fov-dec-center" => _jpl_sexagesimal(c.dec, "M"),
                     "fov-ra-hwidth" => string(half_width), "fov-dec-hwidth" => string(half_width),
                     "two-pass" => "true", "suppress-first-pass" => "true")
        body = try
            _kept_answer("jpl-sbident", _answer_key(_JPL_SBIDENT_URL, query)) do
                _with_retries(_TAP_ATTEMPTS) do
                    String(_with_deadline(() -> HTTP.get(_JPL_SBIDENT_URL; query, read_idle_timeout=_JPL_TIMEOUT), 2_JPL_TIMEOUT).body)
                end
            end
        catch e
            _is_unavailable(e) && !(e isa OfflineAnswerMissing) && (_JPL_DOWN_UNTIL[] = time() + _SKYBOT_RETRY_AFTER; _JPL_LAST_ERROR[] = e)
            rethrow()
        end
        field = (ra=Float64(c.ra), dec=Float64(c.dec), half_width=half_width, epoch=Float64(c.epoch),
                 observatory=String(observatory), objects=_parse_jpl_sbident(body))
        push!(_JPL_FIELDS, field)
        return field
    end
end

const _JPL_SBIDENT_URL = "https://ssd-api.jpl.nasa.gov/sb_ident.api"
const _JPL_HALF_WIDTH = 0.5      # degrees: a whole chip, and the candidates' surroundings
const _JPL_MAX_HOURS = 2
const _JPL_TIMEOUT = 600         # seconds; the precise second pass answers only when done
const _JPL_FIELDS = NamedTuple[]
const _JPL_LOCK = ReentrantLock()

# "-10.78" -> "M10-46-52.80"; `minus` is what the API takes for a negative sign.
function _jpl_sexagesimal(x::Real, minus::AbstractString)
    s = round(Int, abs(x) * 360_000)              # hundredths of a second
    d, r = divrem(s, 360_000)
    m, r = divrem(r, 6000)
    return @sprintf("%s%02d-%02d-%05.2f", x < 0 ? minus : "", d, m, r / 100)
end

"""
    _parse_jpl_sbident(json) -> Vector{NamedTuple}

The objects of a Small-Body Identification answer's second pass: `name` as
SkyBoT gives it (a numbered object's name, else its designation: "610588 (2006
CX81)" is "2006 CX81"), `ra`, `dec` (degrees), `mv`, and `ra_rate`
(dRA·cos Dec), `dec_rate` in ″/h. Throws an `ErrorException` with the
service's message if it reports one.
"""
function _parse_jpl_sbident(text::AbstractString)
    d = JSON.parse(text)
    haskey(d, "message") && error("JPL Small-Body Identification: $(d["message"])")
    fields = get(d, "fields_second", String[])
    col(prefix) = findfirst(f -> startswith(f, prefix), fields)
    i_name, i_ra, i_dec, i_mag = col("Object name"), col("Astrometric RA"), col("Astrometric Dec"), col("Visual magnitude")
    i_rar, i_decr = col("RA rate"), col("Dec rate")
    objects = NamedTuple[]
    for row in get(d, "data_second_pass", Any[])
        h, m, s = parse.(Float64, split(row[i_ra], ':'))
        dm = match(r"([+-]?)(\d+) (\d+)'([\d.]+)", row[i_dec])
        dec = (dm[1] == "-" ? -1 : 1) * (parse(Float64, dm[2]) + parse(Float64, dm[3]) / 60 + parse(Float64, dm[4]) / 3600)
        push!(objects, (name=_jpl_name(row[i_name]), ra=15 * (h + m / 60 + s / 3600), dec=dec,
                        mv=something(tryparse(Float64, row[i_mag]), NaN),
                        ra_rate=parse(Float64, row[i_rar]), dec_rate=parse(Float64, row[i_decr])))
    end
    return objects
end

# JPL's "610588 (2006 CX81)", "433 Eros (A898 PA)", "(2018 LT)" -> SkyBoT's
# "2006 CX81", "Eros", "2018 LT"; comets ("29P/...", "C/2020 F3 (NEOWISE)") as given.
function _jpl_name(s::AbstractString)
    occursin('/', s) && return String(s)
    m = match(r"^\s*(\d+)\s*(.*?)\s*\((.+)\)\s*$", s)
    m === nothing || return String(isempty(m[2]) ? m[3] : m[2])
    m = match(r"^\s*\((.+)\)\s*$", s)
    return String(m === nothing ? strip(s) : m[1])
end

# A request to an online service that failed: callers leave a warning instead.
_is_unavailable(e) = e isa HTTP.HTTPError || e isa Base.IOError || e isa SkyBoTServiceError || e isa OfflineAnswerMissing

# The exception at the root of a failed @sync/@async block.
_task_root(e) = e isa CompositeException && !isempty(e.exceptions) ? _task_root(first(e.exceptions)) :
                e isa TaskFailedException ? _task_root(e.task.exception) : e

# Tries per candidate in _skybot_matches (1/2/4 s backoff): enough for a short
# burst of server errors, without stalling long on a real outage.
const _SKYBOT_ATTEMPTS = 4
const _SKYBOT_DEADLINE = 5_CATALOG_IDLE_TIMEOUT   # seconds for a whole SkyBoT request

"""
    SkyBoTServiceError(message)

SkyBoT answered, but with a server-side failure instead of a result — a
`# Flag:` status other than `1` (objects found) or `0` (none found), or
no status line at all. Thrown by [`crossmatch_catalog`](@ref)`(...;
:skybot)` once retries are exhausted, rather than reporting the
candidate as having no known counterpart: a silently empty match would
make every known object look like a new discovery.
"""
struct SkyBoTServiceError <: Exception
    message::String
end

Base.showerror(io::IO, e::SkyBoTServiceError) = print(io, "SkyBoTServiceError: ", e.message)

# Concurrent SkyBoT requests: it has no batch mode, and requests are mostly
# waiting on the network. Up to 60 ran clean; gains flatten past ~20.
const _SKYBOT_CONCURRENCY = 20

"""
    _crossmatch_skybot(candidates, radius; observatory=nothing) -> Table

Query SkyBoT once per candidate, concurrently (up to
`_SKYBOT_CONCURRENCY` requests in flight at a time via Julia
`Task`s, not extra threads — this is a network-latency-bound workload,
not a CPU-bound one, so cooperative concurrency on however many threads
Julia was started with is enough to see the full speedup). Order of
results does not depend on request completion order: each candidate's
matches are collected into their own slot and the final table is built
from those slots in `candidates`' original order, not arrival order.
"""
function _crossmatch_skybot(candidates, radius::Real;
                            observatory::Union{Nothing,AbstractString}=nothing)
    radius_deg = radius / 3600
    candidates_vec = collect(candidates)
    per_candidate = Vector{Vector{NamedTuple}}(undef, length(candidates_vec))

    semaphore = Base.Semaphore(_SKYBOT_CONCURRENCY)
    try
        @sync for (i, c) in enumerate(candidates_vec)
            @async begin
                Base.acquire(semaphore)
                try
                    per_candidate[i] = _known_objects_near(c, radius_deg; observatory)
                finally
                    Base.release(semaphore)
                end
            end
        end
    catch e
        # Callers recognise the request's own error, not @sync's wrapping of it.
        throw(_task_root(e))
    end

    id = Int[]
    name = String[]
    ra = Float64[]
    dec = Float64[]
    class = String[]
    mv = Float64[]
    distance_arcsec = Float64[]
    for (c, matches) in zip(candidates_vec, per_candidate)
        for match in matches
            push!(id, c.id)
            push!(name, match.name)
            push!(ra, match.ra)
            push!(dec, match.dec)
            push!(class, match.class)
            push!(mv, match.mv)
            push!(distance_arcsec, match.distance_arcsec)
        end
    end

    return Table(; id, name, ra, dec, class, mv, distance_arcsec)
end

"""
    _parse_skybot(text) -> Vector{NamedTuple}

Parse one SkyBoT text-mode cone-search response. Its first line is a
status, `# Flag: <n>`: `1` means a result table follows, `0` means no
object in the field (verified against the live service: a short "No
solar system object was found" message, still HTTP 200). Anything else
— `-1`, or no status line — is SkyBoT failing server-side, and throws a
[`SkyBoTServiceError`](@ref): before this check, a `-1` response's body
(a crash backtrace, no `|`-delimited rows) parsed as zero matches, so an
outage looked exactly like an empty field.
"""
function _parse_skybot(text::AbstractString)
    m = match(r"^#\s*Flag:\s*(-?\d+)", lstrip(text))
    flag = m === nothing ? nothing : parse(Int, m[1])
    if flag != 0 && flag != 1
        detail = first(strip(text), 200)
        throw(SkyBoTServiceError(flag === nothing ?
            "response has no '# Flag:' status line: $(repr(detail))" :
            "server reported Flag $flag: $(repr(detail))"))
    end

    matches = NamedTuple[]
    for line in eachline(IOBuffer(text))
        (isempty(line) || startswith(line, '#')) && continue
        fields = strip.(split(line, '|'))
        length(fields) < 8 && continue
        push!(matches, (
            name=String(fields[2]),
            ra=_skybot_hms_to_deg(fields[3]),
            dec=_skybot_dms_to_deg(fields[4]),
            class=String(fields[5]),
            mv=parse(Float64, fields[6]),
            distance_arcsec=parse(Float64, fields[8]),
        ))
    end
    return matches
end

# SkyBoT's answer as text: it says "no objects in the field" with HTTP 204 and
# no body, where an empty body with HTTP 200 is a failure.
_skybot_text(r::HTTP.Response) = r.status == 204 ? "# Flag: 0\n" : String(r.body)

function _skybot_hms_to_deg(s::AbstractString)
    h, m, sec = parse.(Float64, split(s))
    return 15 * (h + m / 60 + sec / 3600)
end

function _skybot_dms_to_deg(s::AbstractString)
    sign = startswith(s, '-') ? -1.0 : 1.0
    d, m, sec = parse.(Float64, split(lstrip(s, ['+', '-'])))
    return sign * (d + m / 60 + sec / 3600)
end
