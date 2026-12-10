using End2EndThermalImg
using CUDA
using LinearAlgebra
using Statistics
using Random
using Printf
using Logging
const E = End2EndThermalImg

# Validates and times full outer iterations on one GPU node (single process, no Distributed), at the
# same parameter set and starting geoms as a production run, for comparison against that run's
# history.csv iteration_time (8 CPU nodes).
#
#   0. (E2E_VALIDATE=1, default) GPU PSFs (src/gpu_psf.jl) vs get_fftPSFs, and the GPU outer gradient
#      vs outer_gradient (Zygote, CPU threads) at the same (Λ, object, object_opt), at the starting
#      geoms and at random geoms
#   1. one compile pass + E2E_N_PASSES (default 3) steady-state passes of gpu_outer_iteration at the
#      fixed starting geoms, each with a fresh random (object, noise) draw, with a per-step breakdown
#   2. a short train_outer_optimization_gpu run (E2E_N_TRAIN iterations, default 3; no checkpointing)
#
# E2E_PSF_BACKEND: "gpu" (default; PSFs + outer gradient on the GPU) or "cpu" (on this process's
# CPU threads, the earlier hybrid). E2E_PARAMS: default scripts/params/production_1-2m.jl.

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional: ", CUDA.functional(), "   device: ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_1-2m.jl"))
println("params_file = ", params_file)
include(params_file)
n_passes = parse(Int, get(ENV, "E2E_N_PASSES", "3"))
n_train = parse(Int, get(ENV, "E2E_N_TRAIN", "3"))
backend = get(ENV, "E2E_PSF_BACKEND", "gpu")
validate = get(ENV, "E2E_VALIDATE", "1") == "1"
println("PSF backend = ", backend, "   validate = ", validate)
relerr(a, b) = norm(a .- b) / norm(b)
gpu_mem() = try
    @printf("GPU memory in use: %.2f GiB of %.2f GiB\n", (CUDA.total_memory() - CUDA.free_memory()) / 2^30, CUDA.total_memory() / 2^30)
catch err
    println("(GPU memory query failed: ", err, ")")
end

# --- setup ---
println("\n--- setup ---")
@time system_params = E.compute_system_parameters(php, imghp, rechp)
freqs = E.get_freq_chebpoints(php)
weights = E.get_clenshaw_curtis_quadrature_weights(php)
PSF_zcoords = E.get_PSF_zcoords(imghp)
surrogates = E.load_surrogate_models(php)
plans_n2f, plans_PSF = E.get_fft_plans(php, imghp)
@time n2f_kernels = E.get_n2f_kernels(freqs, plans_n2f, php, imghp)
need_cpu_psfs = backend == "cpu" || validate
incidents = need_cpu_psfs ? (@time E.get_incident_fields(freqs, PSF_zcoords, php)) : nothing
cpu = (; freqs, weights, incidents, surrogates, n2f_kernels, plans_n2f, plans_PSF)

geoms = E.initialize_geoms(php, opthp; imghp = imghp)
println("geoms_init_type = ", opthp.geoms_init_type, "   extrema = ", extrema(geoms))

# PSF_scale chosen exactly as in scripts/endtoend_opt.jl (reference object image at scale 1 -> mean 1),
# here via the GPU path
pm1 = E.gpu_psf_model(surrogates, n2f_kernels, freqs, php, imghp, 1.0)
gim = E.gpu_imager([zeros(ComplexF64, imghp.objN + imghp.imgN, imghp.objN + imghp.imgN) for _ in freqs, _ in 1:imghp.PSF_zlen],
                   weights, freqs, php, imghp)
E.gpu_compute_fftPSFs!(pm1, gim, geoms)
object_reference = E.with_tuning_rng(php, imghp) do
    E.get_object(imghp)
end
PSF_scale = E.choose_PSF_scale(E.gpu_make_image(gim, object_reference), 1.0; target_mean = 1.0)
println("PSF_scale = ", PSF_scale)
pm1 = nothing; GC.gc(); CUDA.reclaim()
@time pm = E.gpu_psf_model(surrogates, n2f_kernels, freqs, php, imghp, PSF_scale)
gpu_mem()

# α/β as numbers: :tuned (baseline library) isn't resolved here, so timing/validation falls back to
# the previous production values
α = rechp.α_init isa Real ? rechp.α_init : 1e-7
β = rechp.β_init isa Real ? rechp.β_init : 1e-12
(rechp.α_init isa Real && rechp.β_init isa Real) || println("α_init/β_init = :tuned -- using α = $α, β = $β")
println("α = $α  β = $β")

# --- 0. validation against the CPU / Zygote code ---
if validate
    println("\n=== 0. validation: GPU PSFs + outer gradient vs CPU (get_fftPSFs, outer_gradient via Zygote) ===")
    # stage-by-stage check at one (freq, z) pair, to localize any PSF discrepancy
    let iF = 1, iZ = 1
        E.gpu_compute_fftPSFs!(pm, gim, geoms)
        x0 = (geoms .- pm.lb) .* 2 ./ (pm.ub - pm.lb) .- 1
        inc_gpu = Array(E.efield_point_source.(pm.gridx, reshape(pm.gridx, 1, :), pm.zc[iZ], pm.kinc[iF]))
        t_gpu = Array(E._clenshaw!(pm, CuArray(x0), view(pm.coefs, :, iF)))
        t_cpu = surrogates[iF].(geoms)
        far_cpu = E.near_to_far_field(incidents[iF, iZ] .* t_cpu, n2f_kernels[iF], plans_n2f[1])
        PSF_cpu = E.far_field_to_PSF(far_cpu, freqs[iF], php, imghp, PSF_scale)
        @printf("  pair (1,1): incident %.2e  surrogate %.2e  far field %.2e  PSF %.2e\n",
                relerr(inc_gpu, incidents[iF, iZ]), relerr(t_gpu, t_cpu), relerr(Array(pm.far[:, :, iZ, iF]), far_cpu),
                relerr(Array(E.gpu_PSFs(pm)[:, :, 1]), PSF_cpu))
        println("  kinc GPU = ", pm.kinc[iF], "   zc = ", pm.zc[iZ], "   incident CPU[1,1] = ", incidents[iF, iZ][1, 1], "   GPU = ", inc_gpu[1, 1])
        fftPSFs_unit = E.get_fftPSFs(freqs, incidents, surrogates, geoms, n2f_kernels, plans_n2f, plans_PSF, php, imghp, 1.0)
        println("  PSF_scale via CPU PSFs = ", E.choose_PSF_scale(E.make_image_from_3D(object_reference, fftPSFs_unit, weights, plans_PSF[1], php, imghp), 1.0; target_mean = 1.0),
                "   via GPU PSFs = ", PSF_scale)
        flush(stdout)
    end
    Random.seed!(2)
    geoms_random = rand(php.pillar_width_lb:eps():php.pillar_width_ub, php.num_unit_cells, php.num_unit_cells)
    for (label, g) in (("starting geoms ($(opthp.geoms_init_type))", geoms), ("random geoms", geoms_random))
        println(" at $label:")
        t_cpu = @elapsed fftPSFs_cpu = E.get_fftPSFs(freqs, incidents, surrogates, g, n2f_kernels, plans_n2f, plans_PSF, php, imghp, PSF_scale)
        t_gpu = @elapsed (E.gpu_compute_fftPSFs!(pm, gim, g); CUDA.synchronize())
        fftK_cpu = similar(Array(gim.fftK))
        for iZ in 1:imghp.PSF_zlen, iF in eachindex(freqs)
            fftK_cpu[:, :, iF + (iZ - 1) * length(freqs)] .= fftPSFs_cpu[iF, iZ]
        end
        @printf("  fftPSFs                       rel. diff = %.3e   (CPU %.2f s, GPU %.3f s)\n", relerr(Array(gim.fftK), fftK_cpu), t_cpu, t_gpu)

        # a realistic (Λ, object, object_opt): one GPU reconstruction + adjoint solve at these PSFs
        object = E.get_object(imghp); noise = E.generate_noise(imghp)
        noisy = E.gpu_make_noisy_image(gim, object, noise, imghp.noise_type)
        object_opt = E.gpu_reconstruct_Tmap_and_zmap(gim, noisy, α, β, jhp; objective_scale = :auto).object_opt
        idx = E.get_free_and_active_indices(object_opt, imghp)
        b = [vec(2 .* (object.Tmap .- object_opt.Tmap) ./ sum(abs2, object.Tmap))[idx.free_T];
             vec(2 .* (object.zmap .- object_opt.zmap) ./ sum(abs2, object.zmap))[idx.free_z]]
        A = E.gpu_build_hessian_operator(gim, object, object_opt, noise, imghp.noise_type, α, β, php, imghp)
        Λ, _ = E.IterativeSolvers.minres!(zeros(length(b)), A, b; log = true)

        Φ_cpu = E.Λ_dot_dFdo(Λ, object, object_opt, g, fftPSFs_cpu, freqs, incidents, surrogates, n2f_kernels, plans_n2f, plans_PSF,
                             weights, noise, imghp.noise_type, php, imghp, PSF_scale)
        Φ_gpu, _ = E.gpu_Λ_dot_dFdo_and_ΔPSFs(gim, Λ, object, object_opt, noise, imghp.noise_type, imghp)
        @printf("  Φ = Λ⋅dF/do                   rel. diff = %.3e   (Φ = %.4e)\n", abs(Φ_gpu - Φ_cpu) / abs(Φ_cpu), Φ_cpu)
        t_cpu = @elapsed g_cpu = E.outer_gradient(Λ, object, object_opt, g, fftPSFs_cpu, freqs, incidents, surrogates, n2f_kernels,
                                                  plans_n2f, plans_PSF, weights, noise, imghp.noise_type, rechp, php, imghp, PSF_scale)
        t_gpu = @elapsed g_gpu = E.gpu_outer_gradient(pm, gim, Λ, object, object_opt, noise, imghp.noise_type, rechp, imghp)
        @printf("  ∇geoms                        rel. diff = %.3e   (CPU %.2f s, GPU %.3f s)\n", relerr(g_gpu[1:end-2], g_cpu[1:end-2]), t_cpu, t_gpu)
        @printf("  dL/dα, dL/dβ                  rel. diff = %.3e\n", relerr(g_gpu[end-1:end], g_cpu[end-1:end]))
        @printf("  cosine(∇geoms GPU, CPU) = %.15f\n", dot(g_gpu[1:end-2], g_cpu[1:end-2]) / (norm(g_gpu[1:end-2]) * norm(g_cpu[1:end-2])))
        flush(stdout)
    end
    fftPSFs_cpu = nothing; GC.gc()
end

psf = backend == "gpu" ? pm : cpu

# --- 1. timed outer iterations at fixed geoms ---
step_names = (:t_PSFs, :t_image, :t_reconstruct, :t_hessian, :t_minres, :t_outer_grad)
function print_pass(label, out, total)
    println("\n=== $label ===")
    t = out.timings
    for s in step_names
        @printf("  %-15s %9.3f s\n", s, getfield(t, s))
    end
    @printf("  %-15s %9.3f s\n", "TOTAL", total)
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
    total = @elapsed out = E.gpu_outer_iteration(gim, geoms, object, noise, α, β, psf, jhp, PSF_scale)
    print_pass(pass == 0 ? "Pass 0 (includes compilation)" : "Pass $pass/$n_passes (steady state)", out, total)
    pass > 0 && push!(results, (; out.timings..., total, n_recon = length(out.result.objective_history)))
end

println("\n=== Summary: mean over $n_passes steady-state passes (PSF backend = $backend) ===")
for s in (step_names..., :total)
    @printf("  %-15s %9.3f s\n", s, mean(getfield(r, s) for r in results))
end
@printf("  per reconstruction eval: %.4f s (incl. LBFGS overhead)\n", mean(r.t_reconstruct / r.n_recon for r in results))

# --- 2. short training-loop run ---
println("\n=== train_outer_optimization_gpu, $n_train iterations ===")
jhp_short = E.JobHyperParams(php = php, imghp = imghp, rechp = rechp, opthp = E.OptimizeHyperParams(opthp; maxeval = n_train))
t_train = @elapsed train_out = E.train_outer_optimization_gpu(gim, geoms, α, β, psf, jhp_short, PSF_scale; verbose = true)
println("train wall-clock = $(t_train) s  ($(t_train / n_train) s/iteration)")
println("geoms changed by max ", maximum(abs.(train_out.geoms .- geoms)), "   final α = ", train_out.α, "   final β = ", train_out.β)
gpu_mem()
println("\nDone.")
