using End2EndThermalImg
using CUDA
using Logging
using JLD2
using Dates
const E = End2EndThermalImg

# Single-GPU-node version of scripts/test_reconstruction_alpha_beta.jl: the same (α, β) grid sweep
# of the inner reconstruction (one fixed noisy image at fixed geoms, reconstructed at every (α, β)
# pair, L recorded against the true object), with the PSFs, image and every reconstruction computed
# on one GPU (src/gpu_psf.jl, src/gpu.jl) -- no Distributed workers. Same setup options, same seeded
# test draw (with_tuning_rng, untagged), same xtol_rel = 1e-5 / maxeval = 2000, same default grid,
# and the same convergence_studies/alpha_beta_sweep_<datetime>/results.jld2 contents, so existing
# analysis of the CPU sweeps reads these unchanged (plus backend.txt recording the device).
#
# Env vars, as in test_reconstruction_alpha_beta.jl:
#   E2E_PARAMS            parameter-set file (default scripts/params/production_10-30cm.jl); geoms
#                         and PSF_scale chosen exactly as endtoend_opt[_gpu].jl chooses them
#   E2E_SOURCE_RUN_FOLDER take php/imghp/opthp/rechp, PSF_scale and the initial geoms from an
#                         existing run folder's checkpoint instead
#   E2E_ALPHAS/E2E_BETAS  comma-separated grids
# Plus E2E_ZCHUNK (default 9): PSF depths per batched n2f FFT (bounds GPU memory).
#
# Run via: sbatch cluster_scripts/run_test_reconstruction_alpha_beta_gpu.sh
#   e.g. sbatch --export=ALL,E2E_PARAMS=scripts/params/production_1-2m.jl cluster_scripts/run_test_reconstruction_alpha_beta_gpu.sh

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

source_run_folder = get(ENV, "E2E_SOURCE_RUN_FOLDER", "")
if !isempty(source_run_folder)
    isdir(source_run_folder) || error("E2E_SOURCE_RUN_FOLDER does not exist: $source_run_folder")
    println("\n--- loading checkpoint from ", source_run_folder, " ---")
    state = E.load_checkpoint_state(source_run_folder)
    php, imghp, opthp, rechp = state.php, state.imghp, state.opthp, state.rechp
    PSF_scale = state.PSF_scale
    geoms_init = E.unflatten_square_matrix(state.geoms_init_flat)
    jhp = JobHyperParams(php = php, imghp = imghp, opthp = opthp, rechp = rechp)
    params_source = source_run_folder
else
    params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
    isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
    println("\n--- loading parameter set ", params_file, " ---")
    include(params_file)
    PSF_scale = nothing    # chosen below, once the GPU PSF model is set up
    geoms_init = E.initialize_geoms(php, opthp; imghp = imghp)
    params_source = params_file
end

for (label, x) in ((:php, php), (:imghp, imghp), (:opthp, opthp), (:rechp, rechp))
    E.write_param_lines(stdout, label, x)
    println()
end

println("\n--- setup ---")
@time g = E.gpu_setup(php, imghp; zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9")))

if PSF_scale === nothing
    println("\n--- choosing PSF_scale (same procedure as endtoend_opt.jl) ---")
    PSF_scale, mean_ref = E.gpu_choose_PSF_scale!(g, geoms_init, php, imghp)   # leaves kernels at (geoms_init, PSF_scale)
    println("chosen PSF_scale = ", PSF_scale, "  (mean(image) at reference_scale=1.0 was ", mean_ref, ")")
else
    E.gpu_set_PSF_scale!(g.pm, PSF_scale)
    E.gpu_compute_fftPSFs!(g.pm, g.gim, geoms_init)
end

println("\n--- forming noisy image (initial geoms, fixed throughout) ---")
# same deterministic draw as test_reconstruction_alpha_beta.jl / reconstruction_initial.png
test_object, test_noise = E.with_tuning_rng(php, imghp) do
    (E.get_object(imghp), E.generate_noise(imghp))
end
noisy_image = E.gpu_make_noisy_image(g.gim, test_object, test_noise, imghp.noise_type)

# same reconstruction settings as the CPU sweep (see test_reconstruction_xtol.jl for the helper)
with_xtol_rel(rechp, xtol_rel; maxeval = rechp.maxeval) = ReconstructionHyperParams(
    object_init_type = rechp.object_init_type,
    T_background = rechp.T_background,
    z_middle_μm = rechp.z_middle_μm,
    algorithm = rechp.algorithm,
    α_init = rechp.α_init,
    β_init = rechp.β_init,
    maxeval = maxeval,
    xtol_rel = xtol_rel,
    ftol_rel = rechp.ftol_rel,
    ftol_abs = rechp.ftol_abs,
    php = php
)
rechp_test = with_xtol_rel(rechp, 1e-5; maxeval = 2000)
jhp_test = JobHyperParams(jhp; rechp = rechp_test)

parse_float_list(s) = parse.(Float64, split(s, ","))
alphas = haskey(ENV, "E2E_ALPHAS") ? parse_float_list(ENV["E2E_ALPHAS"]) : [0.0, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4]
betas = haskey(ENV, "E2E_BETAS") ? parse_float_list(ENV["E2E_BETAS"]) : [0.0, 1e-14, 1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8]

println("\n--- running (α, β) sweep on the GPU: ", length(alphas), " x ", length(betas), " = ", length(alphas) * length(betas), " pairs ---")
summary_rows = NamedTuple[]
object_opts = Dict{Tuple{Float64,Float64}, Any}()

for α in alphas, β in betas
    local result, L, n_iterations, t
    try
        t = @elapsed result = E.gpu_reconstruct_Tmap_and_zmap(g.gim, noisy_image, α, β, jhp_test; objective_scale = :auto)
        L = E.L_reconstruction_error(test_object, result.object_opt)
        n_iterations = length(result.objective_history)
        object_opts[(α, β)] = result.object_opt
        push!(summary_rows, (; α, β, return_value = result.return_value, n_iterations, L, time_s = t))
        println("α=$α  β=$β  -> $(result.return_value) after $n_iterations iters, L=$(round(L, sigdigits=4)), $(round(t, digits=1))s")
    catch e
        @warn "Reconstruction failed" α β exception=(e, catch_backtrace())
        push!(summary_rows, (; α, β, return_value = :ERROR, n_iterations = 0, L = NaN, time_s = NaN))
    end
end

# --- Save results (same layout as the CPU sweep) ---

root = "convergence_studies"
isdir(root) || mkdir(root)
datetime = now()
run_folder = joinpath(root, "alpha_beta_sweep_$(datetime)")
mkdir(run_folder)
E._write_backend_note(run_folder)
results_file = joinpath(run_folder, "results.jld2")
@save results_file source_run_folder params_source alphas betas test_object noisy_image summary_rows object_opts php imghp rechp PSF_scale

println("\n=== Done ===")
println("run_folder   = ", run_folder)
println("results_file = ", results_file)
