using End2EndThermalImg
using CUDA
using LinearAlgebra
using Statistics
using Printf
using Logging
const E = End2EndThermalImg

# Times full outer iterations of the single-GPU-node pipeline (src/gpu.jl: gpu_outer_iteration /
# train_outer_optimization_gpu) -- PSFs and the outer geoms gradient on this process's CPU threads,
# reconstruction + Hessian + minres! on the GPU -- at the same parameter set and starting geoms as a
# production run, for direct comparison against that run's history.csv iteration_time (8 CPU nodes).
#
# Runs as ONE process on one GPU node (cluster_scripts/run_time_outer_iteration_gpu.sh), no
# Distributed workers.
#
#   1. one compile pass + E2E_N_PASSES (default 3) steady-state passes of gpu_outer_iteration at the
#      fixed starting geoms, each with a fresh random (object, noise) draw, with a per-step breakdown
#   2. a short train_outer_optimization_gpu run (E2E_N_TRAIN iterations, default 3; no checkpointing)
#      to check the full training loop (Adam update, history) runs end to end
#
# Env vars: E2E_PARAMS (default scripts/params/production_1-2m.jl), E2E_N_PASSES, E2E_N_TRAIN.

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional: ", CUDA.functional(), "   device: ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_1-2m.jl"))
println("params_file = ", params_file)
include(params_file)
n_passes = parse(Int, get(ENV, "E2E_N_PASSES", "3"))
n_train = parse(Int, get(ENV, "E2E_N_TRAIN", "3"))

# --- setup (not timed per iteration) ---
println("\n--- setup ---")
@time system_params = E.compute_system_parameters(php, imghp, rechp)
freqs = E.get_freq_chebpoints(php)
weights = E.get_clenshaw_curtis_quadrature_weights(php)
PSF_zcoords = E.get_PSF_zcoords(imghp)
surrogates = E.load_surrogate_models(php)
plans_n2f, plans_PSF = E.get_fft_plans(php, imghp)
@time n2f_kernels = E.get_n2f_kernels(freqs, plans_n2f, php, imghp)
@time incidents = E.get_incident_fields(freqs, PSF_zcoords, php)
cpu = (; freqs, weights, incidents, surrogates, n2f_kernels, plans_n2f, plans_PSF)

geoms = E.initialize_geoms(php, opthp; imghp = imghp)
println("geoms_init_type = ", opthp.geoms_init_type, "   extrema = ", extrema(geoms))

# PSF_scale chosen exactly as in scripts/endtoend_opt.jl (reference object image at scale 1 -> mean 1)
@time fftPSFs_unit = E.get_fftPSFs(freqs, incidents, surrogates, geoms, n2f_kernels, plans_n2f, plans_PSF, php, imghp, 1.0)
object_reference = E.with_tuning_rng(php, imghp) do
    E.get_object(imghp)
end
PSF_scale = E.choose_PSF_scale(E.make_image_from_3D(object_reference, fftPSFs_unit, weights, plans_PSF[1], php, imghp), 1.0; target_mean = 1.0)
println("PSF_scale = ", PSF_scale, "   nF x nZ = ", size(fftPSFs_unit))
@time gim = E.gpu_imager(fftPSFs_unit, weights, freqs, php, imghp)
fftPSFs_unit = nothing; GC.gc()

α, β = rechp.α_init, rechp.β_init
println("α = $α  β = $β")

# --- 1. timed outer iterations at fixed geoms ---
step_names = (:t_PSFs, :t_upload, :t_image, :t_reconstruct, :t_hessian, :t_minres, :t_outer_grad)
function print_pass(label, out, total)
    println("\n=== $label ===")
    t = out.timings
    for s in step_names
        @printf("  %-15s %9.2f s\n", s, getfield(t, s))
    end
    @printf("  %-15s %9.2f s\n", "TOTAL", total)
    println("  L = ", out.L, "   reconstruction: ", out.result.return_value, ", ", length(out.result.objective_history), " evals",
            "   minres: converged=", out.minres_hist.isconverged, ", iters=", out.minres_hist.iters,
            "   active T/z = ", out.n_active_T, "/", out.n_active_z)
    println("  |∇geoms| = ", norm(out.grad[1:end-2]), "   dL/dα = ", out.grad[end-1], "   dL/dβ = ", out.grad[end])
    flush(stdout)
end

results = []
for pass in 0:n_passes
    object = E.get_object(imghp)
    noise = E.generate_noise(imghp)
    total = @elapsed out = E.gpu_outer_iteration(gim, geoms, object, noise, α, β, cpu, jhp, PSF_scale)
    print_pass(pass == 0 ? "Pass 0 (includes compilation)" : "Pass $pass/$n_passes (steady state)", out, total)
    pass > 0 && push!(results, (; out.timings..., total, n_recon = length(out.result.objective_history)))
end

println("\n=== Summary: mean over $n_passes steady-state passes ===")
for s in (step_names..., :total)
    @printf("  %-15s %9.2f s\n", s, mean(getfield(r, s) for r in results))
end
@printf("  per reconstruction eval: %.4f s (incl. LBFGS overhead)\n",
        mean(r.t_reconstruct / r.n_recon for r in results))

# --- 2. short training-loop run ---
println("\n=== train_outer_optimization_gpu, $n_train iterations ===")
jhp_short = E.JobHyperParams(php = php, imghp = imghp, rechp = rechp, opthp = E.OptimizeHyperParams(opthp; maxeval = n_train))
t_train = @elapsed train_out = E.train_outer_optimization_gpu(gim, geoms, α, β, cpu, jhp_short, PSF_scale; verbose = true)
println("train wall-clock = $(t_train) s  ($(t_train / n_train) s/iteration)")
println("geoms changed by max ", maximum(abs.(train_out.geoms .- geoms)), "   final α = ", train_out.α, "   final β = ", train_out.β)
println("\nDone.")
