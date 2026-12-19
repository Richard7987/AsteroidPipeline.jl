#=
Scores the test groups of cnn_dataset.jl with the networks of cnn_train.jl
and reports its expectations 1-3 (declared in cnn_dataset.jl):

    julia --project=<env with Lux> examples/cnn_test.jl

Counting, fixed with cnn_train.jl before any test set was scored:
- a synthetic asteroid is found if any tracklet is matched to it; by the
  production search with the network, if one found by stacking or scored at
  or above the threshold is;
- catalogued and unidentified (false) are counted in tracklets; tracklets
  found by stacking are always kept;
- the crowded test sets are bulge-d, bulge-e and bulge-f.
=#
include("cnn_common.jl")

const CROWDED = ("bulge-d", "bulge-e", "bulge-f")
const GROUP_OF = Dict("ps1" => "test-ps1", "ztf" => "test-ztf", "lco" => "test-lco", "decam" => "test-decam")

kept(t, thr) = t.stacked || t.score >= thr
found(ts) = length(unique((t.set, t.injected) for t in ts if t.label == :synthetic))
production_of(scored) = filter(t -> t.source == :production, scored)

# 1a on one group: synthetic asteroids found by the production search, and still found with the network
function synthetic(scored, thr)
    p = production_of(scored)
    (found(p), found(filter(t -> kept(t, thr), p)))
end

# unidentified tracklets of the production search, and those left with the network
unidentified(scored, thr) = (count(t -> t.label == :false, production_of(scored)),
                             count(t -> t.label == :false && kept(t, thr), production_of(scored)))

function report_filter(io, scored, thr)
    met = Dict{String,Bool}()
    for (inst, g) in sort(collect(GROUP_OF))
        a, b = synthetic(filter(t -> t.group == g, scored), thr)
        met["1a "*inst] = b >= 0.98a
        @printf(io, "1a %-6s synthetic %d -> %d (%.1f%%): %s\n", inst, a, b, 100b / max(a, 1), met["1a "*inst] ? "met" : "NOT met")
    end
    c = filter(t -> t.label == :catalogued, production_of(scored))
    nc, kc = length(c), count(t -> kept(t, thr), c)
    met["1b"] = kc >= 0.97nc
    @printf(io, "1b catalogued %d -> %d: %s\n", nc, kc, met["1b"] ? "met" : "NOT met")
    a, b = unidentified(filter(t -> t.set in CROWDED, scored), thr)
    met["1c"] = b <= a / 2
    @printf(io, "1c crowded unidentified %d -> %d: %s\n", a, b, met["1c"] ? "met" : "NOT met")
    a, b = unidentified(filter(t -> !(t.set in CROWDED), scored), thr)
    met["1d"] = b <= a
    @printf(io, "1d other unidentified %d -> %d: %s\n", a, b, met["1d"] ? "met" : "NOT met")
    for s in sort(unique(t.set for t in scored))
        q = filter(t -> t.set == s, scored)
        sa, sb = synthetic(q, thr); ua, ub = unidentified(q, thr)
        @printf(io, "   %-36s synthetic %3d -> %3d, unidentified %4d -> %4d\n", s, sa, sb, ua, ub)
    end
    met
end

function report_relaxed(io, scored, thr)
    sets = unique(t.set for t in scored if t.source == :relaxed)
    q = filter(t -> t.set in sets, scored)
    frame = filter(t -> t.source == :production && !t.stacked, q)
    relaxed = filter(t -> t.source == :relaxed && t.score >= thr, q)
    sf, sr = found(frame), found(relaxed)
    uf, ur = count(t -> t.label == :false, frame) / length(sets), count(t -> t.label == :false, relaxed) / length(sets)
    ok = sr >= 1.05sf && ur <= uf + 0.5
    @printf(io, "2  %d sets: synthetic %d (production frame by frame) vs %d (relaxed with the network, %+.1f%%); unidentified per set %.2f vs %.2f: %s\n",
            length(sets), sf, sr, 100 * (sr / max(sf, 1) - 1), uf, ur, ok ? "met" : "NOT met")
    ok
end

function main()
    data = Dict(g => load(g) for g in TEST)
    for g in TEST
        @printf("%s: %d sets\n", g, length(data[g]))
    end
    all_sets = vcat([data[g] for g in TEST]...)
    full = deserialize(model_path("all"))
    scored = tracklet_scores(all_sets, full.nets)
    println("\nTrained on all training groups; thresholds ", full.filter_threshold, ", ", full.relaxed_threshold)
    met = report_filter(stdout, scored, full.filter_threshold)
    met["2"] = report_relaxed(stdout, scored, full.relaxed_threshold)
    results = Dict{String,Any}("all" => (scored=scored, met=met))
    n3 = 0
    for inst in ("ps1", "ztf", "lco", "decam")
        path = model_path(inst)
        isfile(path) || (println("\n3 ", inst, ": no network"); continue)
        m = deserialize(path)
        g = GROUP_OF[inst]
        s = tracklet_scores(data[g], m.nets)
        a, b = synthetic(s, m.filter_threshold)
        crowded = any(t -> t.set in CROWDED, s)
        ua, ub = unidentified(filter(t -> crowded ? t.set in CROWDED : true, s), m.filter_threshold)
        ok = b >= 0.98a && (crowded ? ub <= ua / 2 : ub <= ua)
        n3 += ok
        @printf("\n3 %-6s trained without it: synthetic %d -> %d (%.1f%%), %s unidentified %d -> %d: %s\n", inst, a, b,
                100b / max(a, 1), crowded ? "crowded" : "all", ua, ub, ok ? "met" : "NOT met")
        results[inst] = (scored=s, met=ok)
    end
    @printf("3  met on %d of 4 (expected at least 3): %s\n", n3, n3 >= 3 ? "met" : "NOT met")
    serialize(joinpath(CNN, "test_results.jls"), results)
end

main()
