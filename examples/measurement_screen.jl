# The screen declared in measurement_residuals.jl, on what its `gather` saved:
#     julia --project=<env with AsteroidPipeline, EvoTrees, TypedTables> examples/measurement_screen.jl
using EvoTrees, Printf, Serialization, Statistics, TypedTables

const OUT = joinpath(@__DIR__, "..", "data", "real", "measurement_residuals")
const INSTRUMENT = Dict("train-ps1" => "Pan-STARRS1", "train-ztf" => "ZTF", "train-lco" => "Las Cumbres",
                        "train-decam" => "DECam", "train-crowded" => "DECam")
const FEATURES = [:snr, :above_limit, :pos_err, :fwhm, :rate, :edge, :centre, :place, :points, :stacked,
                  :star_distance, :star_dmag, :stars_near, :star_flux]
const TARGETS = [:along, :across, :dmag]

robust(z) = 1.4826 * median(abs.(z .- median(z)))

function load()
    rs = []
    for g in sort(collect(keys(INSTRUMENT))), f in sort(readdir(joinpath(OUT, g); join=true))
        endswith(f, ".jls") || continue
        r = deserialize(f)
        haskey(r, :failed) ? println(r.name, ": left out, ", r.failed) : push!(rs, r)
    end
    rs
end

ok(p) = all(isfinite(getproperty(p, f)) for f in FEATURES) && isfinite(p.along) && isfinite(p.across)

function rows(rs, field)
    out = NamedTuple[]
    for r in rs, p in getproperty(r, field)
        ok(p) || continue
        push!(out, merge(NamedTuple{(FEATURES..., :along, :across)}(Tuple(Float64(getproperty(p, f)) for f in (FEATURES..., :along, :across))),
                         (dmag=hasproperty(p, :dmag) ? p.dmag : NaN, set=r.name, instrument=INSTRUMENT[r.group])))
    end
    Table(out)
end

config() = EvoTreeRegressor(; loss=:mse, metric=:mse, max_depth=4, eta=0.05, nrounds=2000,
                              early_stopping_rounds=50, seed=1)

# trained without `left`; early stopping on every fifth of the other sets
function predict_left_out(t, target, left)
    others = sort(unique(t.set[t.set .!= left]))
    evalsets = Set(others[1:5:end])
    keep = isfinite.(getproperty(t, target))
    tr = t[keep .& (t.set .!= left) .& .!in.(t.set, Ref(evalsets))]
    ev = t[keep .& in.(t.set, Ref(evalsets))]
    m = EvoTrees.fit(config(), tr; target_name=target, feature_names=FEATURES, deval=ev, verbosity=0)
    m
end

function crossval(t, target)
    pred = fill(NaN, length(t))
    for s in unique(t.set)
        idx = findall(==(s), t.set)
        m = predict_left_out(t, target, s)
        pred[idx] = EvoTrees.predict(m, t[idx])
    end
    pred
end

function gain(y, p)
    k = isfinite.(y) .& isfinite.(p)
    y, p = y[k], p[k]
    (n=length(y), mse=1 - mean((y .- p) .^ 2) / mean(y .^ 2), robust=1 - robust(y .- p) / robust(y))
end

function main()
    rs = load()
    inj = rows(rs, :injected)
    known = rows(rs, :known)
    @printf("%d sets, %d injected points, %d catalogued points\n", length(rs), length(inj), length(known))
    println("\nMean errors by instrument (injected; along, across in arcsec, magnitude)")
    for i in sort(unique(inj.instrument))
        q = inj[inj.instrument .== i]
        @printf("  %-12s %5d points: along %+.3f, across %+.3f, mag %+.3f (robust deviations %.3f, %.3f, %.3f)\n", i, length(q),
                mean(q.along), mean(q.across), mean(filter(isfinite, q.dmag)), robust(q.along), robust(q.across), robust(filter(isfinite, q.dmag)))
    end
    met = Dict{Symbol,Bool}()
    for target in TARGETS
        p = crossval(inj, target)
        y = getproperty(inj, target)
        g = gain(y, p)
        insts = String[]
        println("\n", target, ": share taken out, one set left out at a time")
        @printf("  all          %5d points: squared error %5.1f%%, robust deviation %5.1f%%\n", g.n, 100g.mse, 100g.robust)
        for i in sort(unique(inj.instrument))
            k = inj.instrument .== i
            gi = gain(y[k], p[k])
            @printf("  %-12s %5d points: squared error %5.1f%%, robust deviation %5.1f%%\n", i, gi.n, 100gi.mse, 100gi.robust)
            gi.mse >= 0.1 && gi.robust >= 0.1 && push!(insts, i)
        end
        met[target] = g.mse >= 0.1 && g.robust >= 0.1 && length(insts) >= 2
        if target != :dmag && length(known) > 0
            m = predict_left_out(inj, target, "")
            gk = gain(getproperty(known, target), EvoTrees.predict(m, known))
            @printf("  catalogued against JPL, trained on every injected point: %d points, squared error %5.1f%%, robust deviation %5.1f%%\n",
                    gk.n, 100gk.mse, 100gk.robust)
        end
    end
    pos = met[:along] || met[:across]
    @printf("\nPosition: %s; magnitude: %s. A learned correction: %s\n", pos ? "met" : "not met", met[:dmag] ? "met" : "not met",
            pos || met[:dmag] ? "go on to a declared test" : "not built")
end

main()
