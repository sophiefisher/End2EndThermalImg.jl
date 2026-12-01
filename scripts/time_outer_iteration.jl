using End2EndThermalImg
using Distributed
using LinearAlgebra
using IterativeSolvers
using Zygote
using Statistics

nw = End2EndThermalImg.setup_cluster_workers()
println("nworkers = ", nworkers(), "  workers = ", workers())
println("driver threads = ", Threads.nthreads())
println("threads per worker = ", [remotecall_fetch(Threads.nthreads, p) for p in workers()])

# Timing breakdown of one real outer training iteration, at the CURRENT production hyperparameters
# (scripts/endtoend_opt.jl: freq_order=40/PSF_zlen=9/smoothness_order=Inf/noise=0.01, α/β fixed at
# 1e-7/1e-12, rechp.xtol_rel=1e-5) -- to find out, before investing in a hand-derived-gradient
# branch, whether the inner NLopt reconstruction loop (Zygote.withgradient, called once per inner
# iteration, ~500-2000+ times per outer iteration) or the Hessian/minres adjoint solve (hand-
# derived already, but minres_converged=false/minres_iterations=2048 on every iteration of the
# production run so far, optdata/opt_2026-11-25T11:04:51.016) actually dominates per-outer-iteration
# wall-clock cost. scripts/time_pipeline.jl already has exactly this breakdown (built for comparing
# PSF_zlen settings instead) -- reused here near-verbatim rather than edited in place, since that
# script's own PSF_ZLEN-sweep purpose is unrelated to this one.
#
# Run via: sbatch cluster_scripts/run_time_outer_iteration.sh
@everywhere begin
    php = PhysicsHyperParams(
        λlb_μm = 8.0,
        λub_μm = 12.0,
        freq_order = 40,
        focal_length_μm = 2.0e4,
        num_unit_cells = 2048,
        unit_cell_length_μm = 4.0,
        pillar_width_lb_μm = 1.8,
        pillar_width_ub_μm = 2.7,
        pillar_width_order = 160,
        pillar_height_μm = 10.0,
        pillar_material = "Si_no_absorption",
        substrate_height_μm = 300.0,
        substrate_material = "Si_no_absorption",
        nG = 1000
    )

    imghp = ImagingHyperParams(
        objN = 32,
        imgN = 128,
        binN = 3,
        sampleN = 1,
        PSF_zlb_μm = -2.1e6,
        PSF_zub_μm = -0.9e6,
        PSF_zlen = 9,
        smoothness_order = Inf,
        object_type = UniformlyRandomObject(Tlb = 136.15, Tub = 450.15, zlb_μm = -2.0e6, zub_μm = -1.0e6, zlen = 7, php = php),
        noise_type = RelativeNoise(0.01),
        php = php
    )

    opthp = OptimizeHyperParams(
        geoms_init_type = "monochromatic",
        maxeval = 1000,
        learning_rate = 1e-3,
        save_every = 25
    )

    rechp = ReconstructionHyperParams(
        object_init_type = "uniform_offset",
        T_background = 293.15,
        z_middle_μm = -1.5e6,
        algorithm = :LD_LBFGS,
        α_init = 1e-7,
        β_init = 1e-12,
        maxeval = 2000,
        xtol_rel = 1e-5,
        ftol_rel = 0.0,
        ftol_abs = 0.0,
        php = php
    )

    jhp = JobHyperParams(
        php = php,
        imghp = imghp,
        opthp = opthp,
        rechp = rechp
    )
end

α = rechp.α_init
β = rechp.β_init

# --- One-time setup, not included in any of the timings below ---

println("\n--- setup (not timed) ---")
@time End2EndThermalImg.compute_system_parameters(php, imghp, rechp)
@time driver_plans_n2f, driver_plans_PSF = End2EndThermalImg.setup_fft_plans_distributed!(php, imghp)
@time freqs = End2EndThermalImg.get_freq_chebpoints(php)
@time n2f_kernels = End2EndThermalImg.compute_and_broadcast(:n2f_kernels, End2EndThermalImg.get_n2f_kernels, freqs, driver_plans_n2f, php, imghp)

@everywhere begin
    surrogates = End2EndThermalImg.load_surrogate_models(php)
    PSF_zcoords = End2EndThermalImg.get_PSF_zcoords(imghp)
    weights = End2EndThermalImg.get_clenshaw_curtis_quadrature_weights(php)
end

@time End2EndThermalImg.assign_shard_indices!()
@time End2EndThermalImg.init_resident_incidents!(freqs, PSF_zcoords, php)

# Real monochromatic-lens geoms, reused from an existing run rather than regenerated (expensive,
# and the point here is realistic timing, not a fresh design) -- same geoms_init_flat the
# alpha/beta sweeps (convergence_studies/alpha_beta_sweep_*) already used.
source_run_folder = get(ENV, "E2E_SOURCE_RUN_FOLDER", "optdata/opt_2026-11-13T13:07:16.666")
isdir(source_run_folder) || error("E2E_SOURCE_RUN_FOLDER does not exist: $source_run_folder")
state = End2EndThermalImg.load_checkpoint_state(source_run_folder)
geoms = End2EndThermalImg.unflatten_square_matrix(state.geoms_init_flat)

# --- Choosing PSF_scale (not timed), same as time_pipeline.jl/endtoend_opt.jl ---

println("\n--- choosing PSF_scale (not timed) ---")
reference_scale = 1.0
End2EndThermalImg.update_geoms_and_fftPSFs!(geoms, freqs, php, imghp, reference_scale)
object_reference = End2EndThermalImg.get_object(imghp)
image_reference = End2EndThermalImg.make_image_from_3D_distributed(object_reference, weights, php, imghp)
PSF_scale = End2EndThermalImg.choose_PSF_scale(image_reference, reference_scale; target_mean = 1.0)
println("chosen PSF_scale = ", PSF_scale, "  (mean(image) at reference_scale=1.0 was ", mean(image_reference), ")")
End2EndThermalImg.update_geoms_and_fftPSFs!(geoms, freqs, php, imghp, PSF_scale)

# --- Timed forward + backward pass, same breakdown as time_pipeline.jl's run_forward_and_backward,
# reused verbatim (wrapped in a function for proper type specialization, not top-level globals). ---

function run_forward_and_backward(geoms, freqs, php, imghp, jhp, object, weights, noise, α, β,
                                   PSF_scale, driver_plans_PSF, PSF_zcoords, pass_label)
    println("\n=== $pass_label ===")

    t_update_geoms = @elapsed End2EndThermalImg.update_geoms_and_fftPSFs!(geoms, freqs, php, imghp, PSF_scale)
    println("[$pass_label] update_geoms_and_fftPSFs!            : $(t_update_geoms) s")

    t_noisy_image = @elapsed noisy_image = End2EndThermalImg.make_noisy_image_from_3D_distributed(
        object, weights, noise, imghp.noise_type, php, imghp)
    println("[$pass_label] make_noisy_image_from_3D_distributed : $(t_noisy_image) s")

    t_reconstruct = @elapsed result = End2EndThermalImg.reconstruct_Tmap_and_zmap_distributed(
        noisy_image, weights, α, β, jhp; objective_scale = :auto)
    println("[$pass_label] reconstruct_Tmap_and_zmap_distributed: $(t_reconstruct) s",
            "  (return_value=", result.return_value, ", iterations=", length(result.objective_history), ")")
    object_opt = result.object_opt

    forward_total = t_update_geoms + t_noisy_image + t_reconstruct
    println("[$pass_label] forward model total                  : $(forward_total) s")

    t_gather = @elapsed fftPSFs = let
        fftPSFs = Matrix{Matrix{ComplexF64}}(undef, length(freqs), length(PSF_zcoords))
        for p in workers()
            grid_inds, shard = remotecall_fetch(p) do
                (End2EndThermalImg._shard_grid_inds, End2EndThermalImg._fftPSFs_shard)
            end
            for idx in grid_inds
                iF, iZ = Tuple(idx)
                fftPSFs[iF, iZ] = shard[(iF, iZ)]
            end
        end
        fftPSFs
    end
    println("[$pass_label] gather fftPSFs                       : $(t_gather) s")

    b = N_adjoint = nothing
    t_build_b = @elapsed begin
        idx = End2EndThermalImg.get_free_and_active_indices(object_opt, imghp)
        free_T, free_z = idx.free_T, idx.free_z
        b_T = vec(2 .* (object.Tmap .- object_opt.Tmap) ./ norm(object.Tmap)^2)[free_T]
        b_z = vec(2 .* (object.zmap .- object_opt.zmap) ./ norm(object.zmap)^2)[free_z]
        b = [b_T; b_z]
        N_adjoint = length(free_T) + length(free_z)
    end
    println("[$pass_label] build b                               : $(t_build_b) s  (N_adjoint=$N_adjoint)")

    t_hessian = @elapsed A = End2EndThermalImg.build_hessian_operator_distributed(
        object, object_opt, fftPSFs, freqs, weights, driver_plans_PSF, noise, imghp.noise_type, α, β, php, imghp)
    println("[$pass_label] build_hessian_operator_distributed    : $(t_hessian) s")

    t_minres = @elapsed Λ, minres_hist = IterativeSolvers.minres!(zeros(N_adjoint), A, b; log = true)
    println("[$pass_label] minres! (adjoint solve)               : $(t_minres) s  (", minres_hist, ")")

    t_grad = @elapsed grad = End2EndThermalImg.outer_gradient_distributed(
        Λ, object, object_opt, geoms, fftPSFs, freqs, weights, driver_plans_PSF, noise, imghp.noise_type, jhp.rechp, php, imghp, PSF_scale)
    println("[$pass_label] outer_gradient_distributed (geoms, α, β): $(t_grad) s")

    backward_total = t_gather + t_build_b + t_hessian + t_minres + t_grad
    println("[$pass_label] backward model total                  : $(backward_total) s")

    total = forward_total + backward_total
    println("[$pass_label] TOTAL (forward + backward)            : $(total) s")

    (; t_reconstruct, t_hessian, t_minres, t_grad, forward_total, backward_total, total)
end

object1 = End2EndThermalImg.get_object(imghp)
noise1 = End2EndThermalImg.generate_noise(imghp)
run_forward_and_backward(geoms, freqs, php, imghp, jhp, object1, weights, noise1, α, β,
                          PSF_scale, driver_plans_PSF, PSF_zcoords, "Pass 1 (includes compilation)")

# Three steady-state (post-compilation) passes, each with a fresh random (object, noise) draw --
# reconstruction_iterations varies a lot with the draw (optdata/opt_2026-11-25T11:04:51.016's own
# history.csv: 410-1750 over its first 200 iterations) while minres_iterations is expected to be
# stable (it's been hitting its maxiter cap of N_adjoint=2048 on every single iteration of that
# run, not data-dependent) -- averaging a few draws guards against reading too much into one
# atypical sample for the part of the breakdown that does vary.
n_steady_state_passes = parse(Int, get(ENV, "E2E_N_PASSES", "3"))
steady_state_results = NamedTuple[]
for i in 1:n_steady_state_passes
    object = End2EndThermalImg.get_object(imghp)
    noise = End2EndThermalImg.generate_noise(imghp)
    result = run_forward_and_backward(geoms, freqs, php, imghp, jhp, object, weights, noise, α, β,
                                       PSF_scale, driver_plans_PSF, PSF_zcoords, "Pass $(i + 1) (steady-state $i/$n_steady_state_passes)")
    push!(steady_state_results, result)
end

println("\n=== Summary (averaged over $n_steady_state_passes steady-state passes) ===")
println("reconstruct_Tmap_and_zmap_distributed : ", mean([r.t_reconstruct for r in steady_state_results]), " s")
println("build_hessian_operator_distributed    : ", mean([r.t_hessian for r in steady_state_results]), " s")
println("minres! (adjoint solve)               : ", mean([r.t_minres for r in steady_state_results]), " s")
println("outer_gradient_distributed            : ", mean([r.t_grad for r in steady_state_results]), " s")
println("Forward model total                   : ", mean([r.forward_total for r in steady_state_results]), " s")
println("Backward model total                  : ", mean([r.backward_total for r in steady_state_results]), " s")
println("TOTAL                                  : ", mean([r.total for r in steady_state_results]), " s")
