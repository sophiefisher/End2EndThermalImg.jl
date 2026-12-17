using End2EndThermalImg
using CUDA
using CSV
using DataFrames
using Dates
using Logging
using Statistics
const E = End2EndThermalImg

# Re-scores a finished baseline-library tuning on this GPU, to check it independently: every (α, β)
# point the tuning evaluated (its sweep and Nelder-Mead rows, from result.jld2) is reconstructed again
# on the same seeded tuning draws, with the same reconstruction settings, and each per-draw L is
# compared with the saved one. Two verdicts:
#   strict     every per-draw L within E2E_RTOL (1e-6). Expected for a tuning made with gpu_n2f_kernels
#              (deterministic n2f kernels) re-checked on the same node type.
#   practical  the chosen point's mean L within E2E_PRACTICAL_RTOL (2%) of its saved value and, with
#              E2E_POINTS=all, within 2% of the best re-scored point. Tunings made before gpu_n2f_kernels (the
#              kernels then differed by ~1e-15 between processes) fail the strict check by ~0.1-1% per
#              draw near the tuned point, because weakly regularized reconstructions amplify any
#              rounding-level difference (diagnose_tuning_determinism.jl, job 6523912); that is the
#              tuning's noise level, and such a tuning still passes this check.
# A tuning computed on a faulty GPU (e.g. node d-14-2-1's GPU 0, which gives intermittent garbage
# values) fails both. The library itself is never modified: the
# comparison goes to tuning_rechecks/<setup>_<lens>_<datetime>.csv. Submit with
# cluster_scripts/run_recheck_tuning_gpu.sh, e.g.
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_10-30cm.jl,E2E_LENS=monochromatic cluster_scripts/run_recheck_tuning_gpu.sh
#
# Env vars:
#   E2E_PARAMS   parameter-set file (default scripts/params/production_10-30cm.jl); its `tunehp`
#                selects the tuning folder
#   E2E_LENS     uniform or monochromatic (the lens whose tuning to re-check; default monochromatic)
#   E2E_POINTS   "all" (default: every evaluated point) or "chosen" (only the tuned α/β)
#   E2E_RTOL     strict check: relative tolerance on each per-draw L (default 1e-6)
#   E2E_PRACTICAL_RTOL  practical check: relative tolerance on the chosen point's mean L (default 0.02)
#   E2E_ZCHUNK   PSF depths per batched n2f FFT (default 9)
#   E2E_DEVICE   "cpu": run the GPU code on the CPU (device = Array), for testing on a small problem

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.functional() ? CUDA.name(CUDA.device()) : "none", "   host = ", gethostname())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
println("params_file = ", params_file)
include(params_file)
tunehp = @isdefined(tunehp) ? tunehp : TuneHyperParams()
lens_name = get(ENV, "E2E_LENS", "monochromatic")
spec = lens_name == "uniform" ? UniformLens() : lens_name == "monochromatic" ? MonochromaticLens() :
       error("E2E_LENS: unknown lens \"$lens_name\" (expected uniform or monochromatic)")
points = get(ENV, "E2E_POINTS", "all")
points in ("all", "chosen") || error("E2E_POINTS must be all or chosen")
rtol = parse(Float64, get(ENV, "E2E_RTOL", "1e-6"))
practical_rtol = parse(Float64, get(ENV, "E2E_PRACTICAL_RTOL", "0.02"))
zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9"))
device = get(ENV, "E2E_DEVICE", "gpu") == "cpu" ? Array : CuArray

@time g = E.gpu_setup(php, imghp; zchunk, device)
setup = E.baseline_setup(g, php, imghp, rechp)
lens_dir_before = readdir(setup.dir)
lens = E.library_lens(setup, spec, g, php, imghp; device)
readdir(setup.dir) == lens_dir_before || error("the library had no $(lens_name) lens for this setup -- nothing to re-check")
tdir = joinpath(lens.dir, E.tune_folder_name(tunehp))
E._complete(tdir) || error("no finished tuning at $tdir")
tuning = E._load_tuning(tdir)
println("tuning = ", tdir, "\n   computed on: ", replace(strip(read(joinpath(tdir, "tune.txt"), String)), "\n" => "\n   ")[1:min(end, 400)])
println("chosen α = ", tuning.α, "   β = ", tuning.β, "   mean L = ", tuning.mean_L)

rows = points == "all" ? tuning.rows : filter(r -> r.α == tuning.α && r.β == tuning.β, tuning.rows)
isempty(rows) && error("the chosen point is not among the saved rows")
K = tunehp.K
println("re-scoring ", length(rows), " points x ", K, " draws (rtol = ", rtol, ")")
flush(stdout)

E.gpu_set_PSF_scale!(g.pm, setup.PSF_scale)
E.gpu_compute_fftPSFs!(g.pm, g.gim, lens.geoms)
draws = E.tuning_set(imghp, tunehp)
noisy = [E.gpu_make_noisy_image(g.gim, o, n, imghp.noise_type) for (o, n) in draws]

out = NamedTuple[]
for (i, r) in enumerate(rows)
    s = E.score_αβ(g.gim, draws, noisy, r.α, r.β, jhp)
    saved = [getproperty(r, Symbol("L_$k")) for k in 1:K]
    rel = abs.(s.L .- saved) ./ abs.(saved)
    ok = all(rel .<= rtol)
    push!(out, (; stage = r.stage, α = r.α, β = r.β, saved_mean_L = r.mean_L, new_mean_L = s.mean_L,
                  max_rel_diff = maximum(rel), ok, chosen = (r.α == tuning.α && r.β == tuning.β)))
    println(i, "/", length(rows), "  ", r.stage, "  α = ", r.α, "  β = ", r.β, "  mean L saved = ", r.mean_L, "  now = ", s.mean_L,
            "  max rel. diff = ", maximum(rel), ok ? "  OK" : "  MISMATCH")
    flush(stdout)
end

mkpath("tuning_rechecks")
csv = joinpath("tuning_rechecks", "$(basename(setup.dir))_$(basename(lens.dir))_$(now()).csv")
CSV.write(csv, DataFrame(out))
nbad = count(r -> !r.ok, out)
chosen = filter(r -> r.chosen, out)
println("\n=== Summary ===")
println("points re-scored = ", length(out), "   mismatches (rel. diff > ", rtol, ") = ", nbad,
        "   largest rel. diff = ", maximum(r -> r.max_rel_diff, out))
isempty(chosen) || println("chosen point: saved mean L = ", chosen[1].saved_mean_L, "   now = ", chosen[1].new_mean_L, chosen[1].ok ? "   OK" : "   MISMATCH")
# practical check: the chosen point's mean L within practical_rtol of its saved value, and (all
# points) within practical_rtol of the best re-scored point -- near the optimum, Nelder-Mead's points
# differ by less than the tuning's noise, so which one is exactly best can change
chosen_rel = isempty(chosen) ? NaN : abs(chosen[1].new_mean_L - chosen[1].saved_mean_L) / abs(chosen[1].saved_mean_L)
best_now = points == "all" ? out[argmin([r.new_mean_L for r in out])] : nothing
gap_to_best = (best_now === nothing || isempty(chosen)) ? missing : (chosen[1].new_mean_L - best_now.new_mean_L) / best_now.new_mean_L
practical_ok = !isempty(chosen) && chosen_rel <= practical_rtol && (gap_to_best === missing || gap_to_best <= practical_rtol)
println("practical check: chosen point's mean L rel. diff = ", chosen_rel, " (tolerance ", practical_rtol, ")",
        gap_to_best === missing ? "" :
        "   chosen point vs the best re-scored point: $(gap_to_best) above it" *
        (best_now.chosen ? " (it is the best)" : " (best now: α = $(best_now.α), β = $(best_now.β), mean L = $(best_now.new_mean_L))"))
println(nbad == 0 ? "VERDICT: tuning reproduced exactly (strict) -- consistent with a healthy GPU" :
        practical_ok ? "VERDICT: not reproduced exactly at $nbad points, but within the tuning's noise level (practical check passed) -- " *
                       "expected for a tuning made before the deterministic n2f kernels or on another node type; the tuned α/β stands" :
        "VERDICT: tuning NOT reproduced (strict and practical checks failed) -- treat it as suspect and re-tune")
println("csv = ", csv)
