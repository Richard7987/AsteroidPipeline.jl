# Shared by cnn_train.jl and cnn_test.jl: the network, its training and its
# scores. Needs an environment with AsteroidPipeline, Lux, Optimisers, Zygote
# and TypedTables.
using AsteroidPipeline, Lux, Optimisers, Zygote, Random, Serialization, Statistics, Printf, TypedTables

const CNN = joinpath(@__DIR__, "..", "data", "real", "cnn")
const MODELS = joinpath(CNN, "models")
const TRAIN = ["train-ps1", "train-ztf", "train-lco", "train-decam", "train-crowded"]
const TEST = ["test-ps1", "test-ztf", "test-lco", "test-decam"]
const SEEDS = 1:5
const EPOCHS = 8

# an instrument's training groups, left out together
const INSTRUMENT = Dict("ps1" => ["train-ps1"], "ztf" => ["train-ztf"], "lco" => ["train-lco"],
                        "decam" => ["train-decam", "train-crowded"])

function load(group)
    dir = joinpath(CNN, group)
    isdir(dir) || return []
    rs = [deserialize(joinpath(dir, f)) for f in readdir(dir) if endswith(f, ".jls")]
    filter(r -> !haskey(r, :failed), rs)
end

# along the 4th dimension, without splatting thousands of arrays
function stack4(xs)
    out = Array{Float32,4}(undef, 21, 21, 2, sum(x -> size(x, 4), xs; init=0))
    i = 0
    for x in xs
        n = size(x, 4); out[:, :, :, i+1:i+n] = x; i += n
    end
    out
end

# every point of every tracklet not found by stacking, labelled real unless false
function points(sets)
    xs = Array{Float32,4}[]; ys = Float32[]
    for s in sets, ts in (s.production, s.relaxed)
        ts === nothing && continue
        for t in ts
            t.stacked && continue
            push!(xs, t.stamps); append!(ys, fill(Float32(t.label != :false), size(t.stamps, 4)))
        end
    end
    return (stack4(xs), ys)
end

model() = Chain(Conv((3, 3), 2 => 16, relu; pad=1), MaxPool((2, 2)),
                Conv((3, 3), 16 => 32, relu; pad=1), MaxPool((2, 2)),
                Conv((3, 3), 32 => 64, relu; pad=1), GlobalMeanPool(), FlattenLayer(), Dense(64 => 1))

# rotations, flips, and contrast and noise as another instrument would give them
function augment(x, rng)
    k = rand(rng, 0:3)
    y = k == 0 ? x : mapslices(s -> rotr90(s, k), x; dims=(1, 2))
    y = rand(rng, Bool) ? y[end:-1:1, :, :, :] : y
    a = exp.(Float32(log(2)) .* (2 .* rand(rng, Float32, 1, 1, 2, size(y, 4)) .- 1))
    s = 0.5f0 .* rand(rng, Float32, 1, 1, 2, size(y, 4))
    asinh.(a .* sinh.(y) .+ s .* randn(rng, Float32, size(y)))
end

function train(x, y, seed; epochs=EPOCHS, batch=256)
    rng = Xoshiro(seed)
    m = model()
    ps, st = Lux.setup(rng, m)
    w1 = Float32(length(y) / (2 * max(sum(y), 1))); w0 = Float32(length(y) / (2 * max(length(y) - sum(y), 1)))
    function loss(model, ps, st, (xb, yb))
        z, st = model(xb, ps, st)
        z = vec(z)
        l = @. -(w1 * yb * log(sigmoid(z) + 1f-7) + w0 * (1 - yb) * log(1 - sigmoid(z) + 1f-7))
        return mean(l), st, (;)
    end
    ts = Training.TrainState(m, ps, st, Adam(1f-3))
    n = length(y)
    for e in 1:epochs
        order = randperm(rng, n); total = 0.0
        for i in 1:batch:n
            idx = order[i:min(i + batch - 1, n)]
            _, l, _, ts = Training.single_train_step!(AutoZygote(), loss, (augment(x[:, :, :, idx], rng), y[idx]), ts)
            total += l * length(idx)
        end
        @printf("  seed %d epoch %d loss %.4f\n", seed, e, total / n); flush(stdout)
    end
    return (ps=ts.parameters, st=Lux.testmode(ts.states))
end

function logits(nets, x)
    m = model()
    z = zeros(Float32, size(x, 4))
    for net in nets, i in 1:1024:size(x, 4)
        r = i:min(i + 1023, size(x, 4))
        z[r] .+= vec(first(m(x[:, :, :, r], net.ps, net.st))) ./ length(nets)
    end
    z
end

# per tracklet: the mean of its points' logits, averaged over the networks;
# tracklets found by stacking are never scored (Inf)
function tracklet_scores(sets, nets)
    out = NamedTuple[]
    for s in sets, (src, ts) in ((:production, s.production), (:relaxed, s.relaxed))
        ts === nothing && continue
        live = [t for t in ts if !t.stacked]
        z = isempty(live) ? Float32[] : logits(nets, stack4([t.stamps for t in live]))
        i = 0
        for t in ts
            sc = t.stacked ? Inf : (n = size(t.stamps, 4); v = mean(z[i+1:i+n]); i += n; v)
            push!(out, (set=s.name, group=s.group, source=src, label=t.label, stacked=t.stacked,
                        injected=t.injected, score=sc))
        end
    end
    out
end

# expectation 1's threshold: keeps 99% of the production search's real tracklets
function filter_threshold(scored)
    real_ = [t.score for t in scored if t.source == :production && t.label != :false && !t.stacked]
    quantile(real_, 0.01)
end

# expectation 2's threshold: the relaxed search with the network leaves as many
# unidentified tracklets as the production search's frame-by-frame ones, over
# the sets with a relaxed search
function relaxed_threshold(scored)
    sets = Set(t.set for t in scored if t.source == :relaxed)
    target = count(t -> t.set in sets && t.source == :production && !t.stacked && t.label == :false, scored)
    fs = sort([t.score for t in scored if t.source == :relaxed && t.label == :false]; rev=true)
    target >= length(fs) ? -Inf : nextfloat(Float32(fs[target+1]))
end

model_path(name) = joinpath(MODELS, name * ".jls")
