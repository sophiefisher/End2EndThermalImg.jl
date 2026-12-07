using End2EndThermalImg
using CUDA
using Logging
using Printf
using Dates
const E = End2EndThermalImg

# Runs the α/β pre-optimization (gpu_resolve_initial_α_β, src/gpu_tune_regularization.jl) on its
# own, on one GPU, to see what it does before using it in a production run. Writes
# convergence_studies/alpha_beta_tune_<datetime>/tune_regularization/ (results.jld2, history.csv,
# α/β and L history plots, reconstructions of the tuning draw at the start and at the result).
#
# Geoms, as in test_reconstruction_alpha_beta_gpu.jl:
#   - default: a parameter-set file (E2E_PARAMS, default scripts/params/production_10-30cm.jl), at
#     its initial geoms and with PSF_scale chosen as the production script does. Uses (and adds to)
#     the tune_regularization/ cache, unless E2E_USE_CACHE=0.
#   - E2E_SOURCE_RUN_FOLDER: a run folder's checkpoint -- its php/imghp/rechp/opthp and PSF_scale,
#     at its latest checkpoint geoms (E2E_GEOMS=checkpoint, default) or its initial geoms
#     (E2E_GEOMS=initial). Never uses the cache (checkpoint geoms aren't described by opthp).
# Env vars:
#   E2E_ALPHA_START / E2E_BETA_START  starting point (default: the parameter set's α_init/β_init,
#                                     or 1e-7 for one that is :auto)
#   E2E_TUNE                          "both" (default), "alpha" or "beta": which to search over
#   E2E_TUNE_MAXEVAL                  max evaluations (default 100)
#   E2E_ZCHUNK                        PSF depths per batched n2f FFT (default 9)
# Run via: sbatch cluster_scripts/run_tune_regularization_gpu.sh

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

source_run_folder = get(ENV, "E2E_SOURCE_RUN_FOLDER", "")
zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9"))
if !isempty(source_run_folder)
    isdir(source_run_folder) || error("E2E_SOURCE_RUN_FOLDER does not exist: $source_run_folder")
    state = E.load_checkpoint_state(source_run_folder)
    php, imghp, opthp, rechp = state.php, state.imghp, state.opthp, state.rechp
    which_geoms = get(ENV, "E2E_GEOMS", "checkpoint")
    which_geoms in ("checkpoint", "initial") || error("E2E_GEOMS must be checkpoint or initial, got $which_geoms")
    geoms = E.unflatten_square_matrix(which_geoms == "checkpoint" ? state.geoms_opt_flat : state.geoms_init_flat)
    PSF_scale = state.PSF_scale
    use_cache = false
    println("\n--- geoms: ", which_geoms, " geoms of ", source_run_folder, " (checkpoint iteration ", state.history[end].iteration,
            ", where α = ", state.α_opt, ", β = ", state.β_opt, ") ---")
    @time g = E.gpu_setup(php, imghp; zchunk)
else
    params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
    isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
    include(params_file)
    geoms = E.initialize_geoms(php, opthp; imghp)
    use_cache = get(ENV, "E2E_USE_CACHE", "1") != "0"
    println("\n--- geoms: initial geoms (", opthp.geoms_init_type, ") of ", params_file, " ---")
    @time g = E.gpu_setup(php, imghp; zchunk)
    PSF_scale, _ = E.gpu_choose_PSF_scale!(g, geoms, php, imghp)
end
println("PSF_scale = ", PSF_scale, "   use_cache = ", use_cache)
jhp = JobHyperParams(php = php, imghp = imghp, opthp = opthp, rechp = rechp)
for (label, x) in ((:php, php), (:imghp, imghp), (:rechp, rechp))
    E.write_param_lines(stdout, label, x)
    println()
end

default_start(x) = x === :auto ? 1e-7 : Float64(x)
α_start = parse(Float64, get(ENV, "E2E_ALPHA_START", string(default_start(rechp.α_init))))
β_start = parse(Float64, get(ENV, "E2E_BETA_START", string(default_start(rechp.β_init))))
tune = Dict("both" => (true, true), "alpha" => (true, false), "beta" => (false, true))[get(ENV, "E2E_TUNE", "both")]
maxeval = parse(Int, get(ENV, "E2E_TUNE_MAXEVAL", "100"))
println("\n--- pre-optimizing α/β: start α = $α_start, β = $β_start, tune (α, β) = $tune, maxeval = $maxeval ---")

t = @elapsed tune_out = E.gpu_find_or_resolve_initial_α_β(g, opthp, geoms, jhp, PSF_scale; α_start, β_start, tune, maxeval, use_cache)

println("\n--- search history ---")
@printf("%4s  %11s  %11s  %8s  %11s  %11s  %6s  %6s  %7s\n", "eval", "α", "β", "L", "dL/dlogα", "dL/dlogβ", "recon", "minres", "time_s")
for h in tune_out.history
    @printf("%4d  %11.4e  %11.4e  %8.5f  %11.3e  %11.3e  %6d  %6s  %7.1f\n", h.iteration, h.α, h.β, h.L,
            get(h, :dL_dlogα, NaN), get(h, :dL_dlogβ, NaN), get(h, :reconstruction_iterations, 0),
            string(get(h, :minres_iterations, "")), get(h, :time_s, NaN))
end
println("result: α = ", tune_out.α, "  β = ", tune_out.β, "  return_value = ", tune_out.return_value,
        "  cache_hit = ", tune_out.cache_hit, "  total time = ", round(t, digits = 1), " s")

root = "convergence_studies"
isdir(root) || mkdir(root)
run_folder = joinpath(root, "alpha_beta_tune_$(now())")
mkdir(run_folder)
E._write_backend_note(run_folder)
write(joinpath(run_folder, "source.txt"), isempty(source_run_folder) ? "params: $(abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl")))\n" :
      "run folder: $source_run_folder ($(get(ENV, "E2E_GEOMS", "checkpoint")) geoms)\n")
E.gpu_save_tune_regularization_state(g, run_folder, tune_out, geoms, jhp, PSF_scale)

println("\n=== Done ===")
println("run_folder = ", run_folder)
