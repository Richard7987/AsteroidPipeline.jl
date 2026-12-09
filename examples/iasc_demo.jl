#=
Runs the pipeline against real IASC (International Astronomical Search
Collaboration) practice campaign data — the one usage pattern documented
in the wiki's "Using real IASC campaign data" section but never actually
attempted, until now: local FITS files the user already has, not a
public URL this repo can fetch on its own (IASC campaign/practice
material isn't public the way the ZTF demo data is), so unlike
fetch_data.sh there is no download step here — place your own IASC
practice set(s) under data/real/iasc/<set name>/*.fits (one subdirectory
per set) before running this.

Data used to build and validate this script: 5 real Pan-STARRS1 (PS1)
practice sets (IASC's "Practice Image Sets", 2019-08-28/09-04/09-24),
each 4 exposures of the same field spanning ~40-70 min — no deep
reference stack is provided with these sets, so this only exercises the
raw (no-ZOGY) detection path, unlike real_data_demo.jl.

Three real bugs surfaced getting this far, all fixed and covered by
regression tests (see the Investigation Log):

- `load_wcs` raised "Linear transformation matrix is singular" on every
  one of these real headers — PS1's `CNPIX1`/`CNPIX2` legacy keywords
  make wcslib build a separate, degenerate implicit WCS description
  alongside the header's real, valid one. Fixed in `load_wcs` itself
  (see its docstring), since this could affect any survey using the same
  legacy convention, not just this dataset.
- PS1's pixel scale (~0.256"/px) is ~4x finer than ZTF's (~1.01"/px, used
  to calibrate real_data_demo.jl's `match_radius`/`max_speed`). Reusing
  those pixel-space defaults unchanged would silently apply a ~4x
  tighter angular tolerance than intended. Converted below from the same
  angular tolerances real_data_demo.jl uses, not copied as raw numbers.
- These FITS files mark invalid/masked pixels using the standard `BLANK`
  header keyword (scaled through `BZERO`/`BSCALE`) rather than `NaN` —
  `FITSIO.jl` does not convert these automatically. Left alone,
  `detect_sources` reads a masked region as enormous real flux: one real
  frame had 158,443 BLANK-sentinel pixels (2.7% of the image) and
  produced 176,165 spurious "detections" at `threshold=8.0`, which then
  made `run_pipeline`'s pairwise star-matching (quadratic in
  detections/frame) impractically slow — confirmed directly, not
  guessed: cleaning the same frame's BLANK pixels dropped it to 176. This
  is a general real-FITS-data concern, not specific to any one frame
  here, so it's handled as a preprocessing step below, before any frame
  reaches `run_pipeline`.

Run again at version 1.8.0 (2026-12-09), unchanged: since the run reported,
the search's defaults changed (the speed searched is set by the field and the
sequence, with a test of the trail a fast tracklet must leave; the stacked
search scores a track near a mask on the other frames, and its threshold is
measured on the scrambled tracks that pass its tests), and the FWHM is
measured with Gaussian-weighted moments (2026-11-28). The expectations are
not changed.
=#
using AsteroidPipeline
using FITSIO, Statistics, Printf, Dates
using TypedTables: Table

const DATA_DIR = joinpath(@__DIR__, "..", "data", "real", "iasc")
const PS1_ARCSEC_PER_PIXEL = 0.2563   # measured from these sets' own CDELT1 (~7.118e-5 deg/px)
const ZTF_ARCSEC_PER_PIXEL = 1.01     # real_data_demo.jl's own field, for reference

# First attempt reused real_data_demo.jl's match_radius=10.0 px at ZTF's
# pixel scale, converted to keep the same ~10.1" angular tolerance — a
# real, measured mistake: PS1's own headers report each frame's actual
# astrometric solution quality directly (PERROR, the per-star positional
# RMS residual — 0.20-0.23 *pixels* across the fields checked here, i.e.
# ~0.06", matching the separate CERROR keyword, which states it in
# arcsec; this comment originally misread PERROR as arcsec — the
# header's own comment says "(pixels)"), far tighter than that 10"
# tolerance. On the densest field tested, the 10" version produced
# 10,422 tracklets from ~500 detections/frame — almost certainly distinct
# real stars within 10" of each other getting cross-linked as spurious
# tracklets. 2" (~35x PERROR, a comfortable margin for real motion and
# centroiding noise, not just the bare residual) is measured directly
# to still recover every
# known object the looser radius did, at a fraction of the tracklet
# count — see the Investigation Log for the before/after.
const MATCH_RADIUS = 2.0 / PS1_ARCSEC_PER_PIXEL
const MAX_SPEED = 5000.0 * ZTF_ARCSEC_PER_PIXEL / PS1_ARCSEC_PER_PIXEL
# 3"/h, in pixels/day: slower "tracklets" are static sources matched to
# themselves. Main-belt asteroids move ~20-40"/h, Jupiter Trojans ~10-15"/h;
# slower solar-system objects (TNOs, ~3"/h) need this lowered.
const MIN_SPEED = 3.0 / PS1_ARCSEC_PER_PIXEL * 24
const MAX_NEGATIVE = parse(Float64, get(ENV, "MAX_NEGATIVE", "6.0"))   # Inf: without the dipole test

isdir(DATA_DIR) || error("no $DATA_DIR — place your own IASC practice FITS sets there first " *
                          "(one subdirectory per set, e.g. data/real/iasc/XY25_p10/*.fits)")
# All set subdirectories by default, or just the ones named on the command
# line: julia --project=. examples/iasc_demo.jl XY72_p01 XY73_p00
sets = isempty(ARGS) ? sort(filter(isdir, readdir(DATA_DIR, join=true))) : joinpath.(DATA_DIR, ARGS)
isempty(sets) && error("no set subdirectories found in $DATA_DIR")
foreach(s -> isdir(s) || error("no set directory $s"), sets)

const CLEANED_DIR = joinpath(@__DIR__, "..", "data", "real", "iasc_cleaned")

"""
    clean_blank_pixels(path) -> String

Write a copy of the FITS file at `path` with `BLANK`-sentinel pixels (see
the header comment above) replaced by the frame's own valid-region
median, to `CLEANED_DIR`, preserving the original header exactly (so WCS
and `MJD-OBS` are untouched) — returns the cleaned copy's path, reusing
an existing one if already written. A no-op (returns `path` unchanged)
if the header has no `BLANK` keyword.
"""
function clean_blank_pixels(path)
    out = joinpath(CLEANED_DIR, basename(path))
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
        mkpath(CLEANED_DIR)
        FITS(out, "w") do fout
            write(fout, img; header=h)
        end
        return true
    end
    return cleaned ? out : path
end

# A known object counts as recovered only if one tracklet *follows* it:
# every row is matched against SkyBoT at its own epoch, from Pan-STARRS1's
# own site (MPC code F51), and the same object must match in at least
# MIN_CONFIRMING_FRAMES of them. This replaced matching each tracklet's
# first point within 15", which counted static stars near a known asteroid
# as recoveries — 7 of the 9 first reported on these sets — and, being
# geocentric, put a nearby Mars-crosser (2018 LT) ~15" off its real track.
const MIN_CONFIRMING_FRAMES = 3

# The MPC's own current orbits, as Astrometrica uses them: a recently
# re-linked object (2019 UA185 on a 2026-10-04 set) can be degrees off in
# SkyBoT. Two-body propagation from MPCORB's epoch is only good for recent
# data, so both catalogues are checked. Set MPCORB_DAT to use another copy.
const MPCORB_PATH = get(ENV, "MPCORB_DAT",
                        joinpath(homedir(), ".wine-astrometrica", "drive_c", "Astrometrica", "Catalogs", "MPCORB.DAT"))
const MPCORB = isfile(MPCORB_PATH) ? read_mpcorb(MPCORB_PATH) : nothing

function summarize(label, candidates)
    n_tracklets = length(unique(candidates.id))
    println("-- $label: $n_tracklets tracklet(s) from $(length(candidates)) detections --")
    n_tracklets == 0 && return Set{Int}()

    rows = collect(candidates)
    frames_matched = Dict{Tuple{Int,String},Int}()
    sources = [("SkyBoT", crossmatch_catalog(rows, :skybot; radius=5.0, observatory="F51"))]
    MPCORB === nothing ||
        push!(sources, ("MPCORB", crossmatch_catalog(rows, :mpcorb; radius=15.0, mpcorb=MPCORB, observatory="F51")))
    for (src, matches) in sources, m in matches
        key = (m.id, "$(m.name) [$src]")
        frames_matched[key] = get(frames_matched, key, 0) + 1
    end
    known = Set{String}()
    known_ids = Set{Int}()
    for ((id, name), n) in sort(collect(frames_matched))
        n >= MIN_CONFIRMING_FRAMES || continue
        push!(known, name)
        push!(known_ids, id)
        println("  id=$id: $name, followed in $n frame(s)")
    end
    println("  $(length(known_ids)) tracklet(s) confirmed as known objects, frame by frame; the other tracklets ",
            "are candidates for human vetting (measure them in Astrometrica before reporting).")
    return known_ids
end

const REPORT_DIR = joinpath(@__DIR__, "..", "data", "real", "iasc_reports")

# Every tracklet not confirmed as a known object, as an MPC 80-column report
# with Gaia-calibrated magnitudes (the format IASC's submission portal takes)
# — for vetting, never for submitting unchecked. If an Astrometrica report
# for the same set sits next to the set's directory
# (`<set>_MPCReport_astrometrica.txt`), every object in it is compared line
# by line with the pipeline's nearest measurement at the same epoch.
function report_candidates(set_dir, paths, candidates, known_ids)
    set = basename(set_dir)
    unknown = Table(filter(r -> !(r.id in known_ids), collect(candidates)))
    isempty(unknown) && return
    unknown = Table(unknown; mag=candidate_magnitudes(paths, unknown))
    mkpath(REPORT_DIR)
    out = joinpath(REPORT_DIR, "$(set)_pipeline_MPCReport.txt")
    write(out, mpc80_report(unknown, "F51"; trksub_prefix="P"))
    println("  wrote $(length(unique(unknown.id))) candidate tracklet(s) to $(relpath(out))")

    if Sys.which("digest2") !== nothing
        scores = digest2_score(unknown, "F51"; trksub_prefix="P")
        for sc in sort(collect(scores), by=sc -> -sc.neo_score)[1:min(end, 5)]
            @printf("  digest2: tracklet %d  NEO %3.0f  (RMS %.2f\")\n", sc.id, sc.neo_score, sc.rms)
        end
    end

    astro_file = joinpath(dirname(set_dir), "$(set)_MPCReport_astrometrica.txt")
    isfile(astro_file) && compare_with_astrometrica(astro_file, unknown)
end

function compare_with_astrometrica(astro_file, measured)
    println("  vs Astrometrica ($(basename(astro_file))):")
    for line in eachline(astro_file)
        line = rstrip(line, ['\r'])
        (length(line) == 80 && occursin(r"^\d{4} \d\d \d\d\.\d+$", line[16:32])) || continue
        y, mo, d = parse.(Float64, split(line[16:32]))
        jd = datetime2julian(DateTime(Int(y), Int(mo), 1)) + d - 1
        h, m, sec = parse.(Float64, split(line[33:44]))
        ra = 15 * (h + m / 60 + sec / 3600)
        sign = line[45] == '-' ? -1 : 1
        dd, dm, ds = parse.(Float64, split(line[46:56]))
        dec = sign * (dd + dm / 60 + ds / 3600)
        mag = tryparse(Float64, strip(line[66:70]))
        same_time = filter(r -> abs(r.epoch - jd) < 30 / 86400, collect(measured))
        if isempty(same_time)
            println("    $(strip(line[6:12])) $(line[16:32]): no pipeline detection at this epoch")
            continue
        end
        sep(r) = hypot((r.ra - ra) * cosd(dec), r.dec - dec) * 3600
        best = argmin(sep, same_time)
        @printf("    %s %s: pipeline tracklet %d is %.2f\" away, mag %.1f vs %s\n", strip(line[6:12]),
                line[16:32], best.id, sep(best), best.mag, mag === nothing ? "-" : string(mag))
    end
end

for set_dir in sets
    raw_paths = sort(filter(p -> endswith(p, ".fits"), readdir(set_dir, join=true)))
    isempty(raw_paths) && continue
    println("\n=== $(basename(set_dir)): $(length(raw_paths)) frames ===")
    paths = clean_blank_pixels.(raw_paths)
    # The configuration validated against every local IASC set (see the
    # IASC validation page of the docs): detect on each frame minus the
    # sequence's median at 6σ, with fill-value gaps masked, single-pixel
    # spikes dropped, each frame's WCS refit to Gaia DR3 (network), and
    # tracklets held to IASC's own "true signature" tests. min_frames=3
    # because a real object can spend one of four frames in a detector
    # gap or masked over a star (2018 LT in XY54_p10). Against SkyBoT
    # ephemerides at every frame's epoch, it recovers 7 real moving objects
    # in the six local sets — 6 known ones plus the unknown object later
    # reported to IASC from XY54_p10 (NHU0001) — against 3 for the original
    # threshold=8.0 raw-frame run, with 95 tracklets to vet instead of
    # 5,548. max_residual applies to tracklets missing a frame only (see
    # run_pipeline); examples/injection_test.jl measures completeness.
    candidates = run_pipeline(paths; threshold=6.0, match_radius=MATCH_RADIUS, max_speed=MAX_SPEED,
                              mask_fill_values=true, refine_astrometry=true, difference_stack=true,
                              min_sharpness=0.3, min_speed=MIN_SPEED, max_flux_ratio=2.5, max_residual=1.0, min_frames=3,
                              max_background_excess=1.0, detector_artifact_radius=2.0, max_negative=MAX_NEGATIVE)
    known_ids = summarize(basename(set_dir), candidates)
    # A set full of detector defects (a real 2026-10-04 set, XY73_p00, gave 26
    # spurious tracklets) gets no candidate report: say so instead.
    quality = set_quality(paths)
    if quality.reliable
        report_candidates(set_dir, paths, candidates, known_ids)
    else
        println("  SET UNRELIABLE: up to $(round(Int, maximum(quality.ratios))) sources per reference star ",
                "(detector defects?) — no candidate report written; check this set by eye in Astrometrica.")
    end
end
