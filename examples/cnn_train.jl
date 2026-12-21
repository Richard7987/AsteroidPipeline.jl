#=
Trains the real/false network of cnn_dataset.jl on its training groups:

    julia --project=<env with Lux> examples/cnn_train.jl [all|ps1|ztf|lco|decam]

`all` trains on every training group; an instrument's name trains without
that instrument's training groups (expectation 3; DECam leaves out
train-decam and train-crowded). Each is an ensemble of 5 networks (seeds
1-5) whose logits are averaged, saved with its two thresholds in
data/real/cnn/models/<name>.jls.

Fixed on the training groups only, 2026-12-19, before any test set was
scored (development in data/real/cnn_dev, leaving one training group out):
- input: the two channels of tracklet_stamps;
- network: three 3x3 convolutions (16, 32, 64) with max pooling, a global
  mean and one output;
- training: every point of the production and relaxed searches' tracklets
  not found by stacking, labelled real (synthetic or catalogued) or false;
  cross-entropy weighted to balance the two, Adam 1e-3, batches of 256,
  8 epochs; each batch rotated, flipped, and given a contrast of 0.5 to 2
  times and added noise (0 to 0.5 of the frame's scatter), in linear units;
- thresholds, from the ensemble's scores on the training groups: for
  expectation 1, the 1% quantile of the production search's real
  tracklets; for expectation 2, the one at which the relaxed search leaves
  as many false tracklets as the production search's frame-by-frame ones,
  over the training sets with a relaxed search.
What development showed (leaving one group out, one seed): synthetic kept
411/411 (Pan-STARRS1), 233-240/244 (ZTF), 177/177 (Las Cumbres), 134/143
(DECam with the crowded fields, where false 3993 -> 37-68); the 9 synthetic
asteroids found in the crowded bulge fields were all lost. Using the
difference alone kept more on ZTF before the crowded group was added, and
left ten times more false tracklets in the crowded fields; not chosen.
=#
include("cnn_common.jl")

function main(name)
    out = name == "all" ? String[] : INSTRUMENT[name]
    sets = vcat([load(g) for g in TRAIN if !(g in out)]...)
    x, y = points(sets)
    @printf("%s: %d sets, %d points, %.1f%% real\n", name, length(sets), length(y), 100 * mean(y)); flush(stdout)
    nets = [train(x, y, seed) for seed in SEEDS]
    scored = tracklet_scores(sets, nets)
    t1, t2 = filter_threshold(scored), relaxed_threshold(scored)
    @printf("%s: thresholds %.3f (filter), %.3f (relaxed search)\n", name, t1, t2)
    mkpath(MODELS)
    serialize(model_path(name), (name=name, left_out=out, nets=nets, filter_threshold=t1, relaxed_threshold=t2))
end

main(get(ARGS, 1, "all"))
