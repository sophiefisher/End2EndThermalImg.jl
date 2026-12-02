using End2EndThermalImg
using Distributed
using LinearAlgebra
using Statistics
using Logging

# Route @info/@warn to stdout instead of the default stderr. run_endtoend_opt.sh doesn't set
# --error, so SLURM merges both streams into one log file -- but stdout becomes block-buffered
# once redirected to a file while stderr is flushed eagerly, so without this the two streams
# interleave by flush timing rather than true call order, making @info output appear well before
# println/@time output that actually ran earlier. Routing both through the same stream removes
# that race entirely.
global_logger(ConsoleLogger(stdout))

nw = End2EndThermalImg.setup_cluster_workers()
println("nworkers = ", nworkers(), "  workers = ", workers())
println("driver threads = ", Threads.nthreads())
println("threads per worker = ", [remotecall_fetch(Threads.nthreads, p) for p in workers()])

# Shares most hyperparameters with jupyter_notebooks/2026-10-19-run-optimization.ipynb and
# scripts/time_pipeline.jl, but freq_order/PSF_zlen are now the converged production values (40/9,
# from scripts/frequency_order_convergence.jl and scripts/psf_zlen_convergence.jl's sweeps) rather
# than those files' own (20/3) -- not yet ported back to either of those.
#
# α_init/β_init default to literal values rather than :auto (which would run
# resolve_initial_α_β -- see src/tune_regularization.jl -- before the main optimization). That
# resolver is a local, unconstrained, single-starting-point (α_start=β_start=1e-7) LD_LBFGS search,
# and a direct (α, β) sweep over the monochromatic-lens initial geoms (scripts/test_reconstruction_alpha_beta.jl,
# progressively narrowed across several convergence_studies/alpha_beta_sweep_* runs, most recently
# convergence_studies/alpha_beta_sweep_2026-11-24T19:31:35.328) found it was getting stuck near its
# own starting point: the real optimum is at β=1e-12, five orders of magnitude below what the
# resolver found, with α=1e-7 confirmed to remain optimal across every sweep. Still overridable via
# E2E_ALPHA_INIT/E2E_BETA_INIT env vars (including back to "auto") without editing this file, e.g.:
#   sbatch --export=ALL,E2E_ALPHA_INIT=1e-7,E2E_BETA_INIT=1e-12 cluster_scripts/run_endtoend_opt.sh
parse_αβ_init(s) = s == "auto" ? :auto : parse(Float64, s)
α_init = parse_αβ_init(get(ENV, "E2E_ALPHA_INIT", "1e-7"))
β_init = parse_αβ_init(get(ENV, "E2E_BETA_INIT", "1e-12"))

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

    # no PSF_scale field (src/prepare.jl) -- chosen below via choose_PSF_scale and threaded
    # through explicitly, not stored here.
    imghp = ImagingHyperParams(
        objN = 32,
        imgN = 128,
        binN = 3,
        sampleN = 1,
        PSF_zlb_μm = -2.1e6,
        PSF_zub_μm = -0.9e6,
        PSF_zlen = 9,
        smoothness_order = Inf,
        object_type = UniformlyRandomObject(Tlb = 136.15, Tub = 450.15, zlb_μm = -2.0e6, zub_μm = -1.0e6, zlen = 100_000, php = php),
        noise_type = RelativeNoise(0.01),
        php = php
    )

    opthp = OptimizeHyperParams(
        geoms_init_type = "monochromatic",
        maxeval = 1000,        # outer (geoms, α, β) iterations. An earlier calibration (job
                                # 6237610) estimated ~290s/iteration, but the actual production run
                                # at that estimate (job 6238983, :auto-resolved α/β stuck near
                                # 1e-7/1e-7, xtol_rel=0) measured ~1800s/iteration and TIMEOUT'd at
                                # iteration 150/1000 on xeon-p8's 100h limit -- the resolved α/β
                                # landed in a regime that mostly hit MAXEVAL_REACHED on the inner
                                # reconstruction rather than converging. Both root causes are fixed
                                # now (xtol_rel=1e-5 above; α/β fixed directly at 1e-7/1e-12 instead
                                # of :auto, see below), and a single inner reconstruction at that
                                # exact (α, β) with xtol_rel=1e-5 took ~500s in
                                # convergence_studies/alpha_beta_sweep_2026-11-24T19:31:35.328 (vs.
                                # routinely hitting the full 2000-iteration ceiling before) -- but
                                # per-outer-iteration cost (that reconstruction plus the
                                # Hessian/adjoint solve) hasn't been directly recalibrated under
                                # these settings, so there's no verified guarantee 1000 iterations
                                # fits in 100h. Left at 1000 anyway, since a TIMEOUT is not a failure
                                # here -- scripts/checkpoint_report.jl regenerates the usual
                                # final-state report from whichever checkpoint was last saved
                                # (save_every below).
        learning_rate = 1e-3,
        save_every = 25        # checkpoint interval -- 40 checkpoints over the run, same cadence
                                # as before scaling maxeval down
    )

    rechp = ReconstructionHyperParams(
        object_init_type = "uniform_offset",
        T_background = 293.15,
        z_middle_μm = -1.5e6,
        algorithm = :LD_LBFGS,
        α_init = $(QuoteNode(α_init)),
        β_init = $(QuoteNode(β_init)),
        maxeval = 2000,        # safety ceiling, not the thing driving convergence -- see xtol_rel
        xtol_rel = 1e-5,        # convergence_studies/xtol_rel_2026-11-18T17:30:44.528: L plateaus
                                # from 1e-4 on (both initial- and checkpoint-geoms states), so 1e-5
                                # matches the fully-converged L to 3-4 sig figs while needing only
                                # ~620-715 iterations instead of up to 2000 (~3x fewer)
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

println("\n--- job params ---")
for (label, x) in ((:php, php), (:imghp, imghp), (:opthp, opthp), (:rechp, rechp))
    End2EndThermalImg.write_param_lines(stdout, label, x)
    println()
end

println("\n--- system params ---")
@time system_params = End2EndThermalImg.compute_system_parameters(php, imghp, rechp)

println("\n--- setup ---")
@time driver_plans_n2f, driver_plans_PSF = End2EndThermalImg.setup_fft_plans_distributed!(php, imghp)
@time freqs = End2EndThermalImg.get_freq_chebpoints(php)
@time n2f_kernels = End2EndThermalImg.compute_and_broadcast(:n2f_kernels, End2EndThermalImg.get_n2f_kernels, freqs, driver_plans_n2f, php, imghp)

@everywhere begin
    surrogates = End2EndThermalImg.load_surrogate_models(php)
    PSF_zcoords = End2EndThermalImg.get_PSF_zcoords(imghp)
    weights = End2EndThermalImg.get_clenshaw_curtis_quadrature_weights(php)
end

# Driver-only (not @everywhere): nothing in the package reads a worker's own resident `geoms` --
# it's always passed as an explicit argument (update_geoms_and_fftPSFs! below sends it to workers
# itself). This matters more than it used to: with geoms_init_type == "monochromatic", running
# this on every worker would mean several processes concurrently hitting inversedesign/ (redundant
# design_monochromatic_lens runs on a cache miss, racing mkdir/@save calls on a cache hit).
geoms = End2EndThermalImg.initialize_geoms(php, opthp; imghp = imghp)

@time End2EndThermalImg.assign_shard_indices!()
@time End2EndThermalImg.init_resident_incidents!(freqs, PSF_zcoords, php)

# Choosing PSF_scale: form a true object's image at a reference scale, then rescale so
# mean(image) = 1.0 -- same approach as jupyter_notebooks/2026-10-14-add-PSF-scale.ipynb. Held
# fixed for the whole run (not re-chosen per outer iteration).
println("\n--- choosing PSF_scale ---")
reference_scale = 1.0
End2EndThermalImg.update_geoms_and_fftPSFs!(geoms, freqs, php, imghp, reference_scale)
object_reference = End2EndThermalImg.with_tuning_rng(php, imghp) do
    End2EndThermalImg.get_object(imghp)
end
image_reference = End2EndThermalImg.make_image_from_3D_distributed(object_reference, weights, php, imghp)
PSF_scale = End2EndThermalImg.choose_PSF_scale(image_reference, reference_scale; target_mean = 1.0)
println("chosen PSF_scale = ", PSF_scale, "  (mean(image) at reference_scale=1.0 was ", mean(image_reference), ")")
End2EndThermalImg.update_geoms_and_fftPSFs!(geoms, freqs, php, imghp, PSF_scale)

# Two human-readable test objects, reconstructed before and after geoms optimization alongside
# the main (randomly-drawn) test_object, purely for visual/qualitative inspection -- neither feeds
# back into the training loop itself (that still only ever draws from imghp.object_type). Both
# reuse imghp.object_type's own Tlb/Tub/zlb_μm/zub_μm (via get_object_Textent/get_object_zextent)
# rather than picking fresh bounds, so their extents are automatically within whatever
# compute_system_parameters already validated for the training distribution -- nothing new to
# bound-check.
Tlb, Tub = End2EndThermalImg.get_object_Textent(imghp.object_type)
zlb_μm, zub_μm = End2EndThermalImg.get_object_zextent(imghp.object_type)

mit_object_type = LoadedObject(
    Tmap_path = "objdata/MIT$(imghp.objN).csv",
    zmap_path = "objdata/MIT$(imghp.objN)_zmap.csv",
    Tlb = Tlb, Tub = Tub, zlb_μm = zlb_μm, zub_μm = zub_μm,
    php = php
)
# std_dev_T/std_dev_z are evaluated against raw pixel-index coordinates (gaussian_2D, src/prepare.jl),
# not physical Kelvin/μm units despite the field names -- objN/4 gives a visible falloff across the
# objN x objN grid (confirmed: (Tub-Tlb)/2 was tried first and made the bump nearly flat, varying
# by <1% across the whole image, since it's enormously larger than the pixel-index coordinate range).
gaussian_object_type = GaussianObject(
    Tlb = Tlb, Tub = Tub, std_dev_T = imghp.objN / 4,
    zlb_μm = zlb_μm, zub_μm = zub_μm, std_dev_z = imghp.objN / 4,
    php = php
)
extra_test_objects = ["MIT" => mit_object_type, "Gaussian" => gaussian_object_type]

println("\n--- running outer optimization (", opthp.maxeval, " iterations) ---")
out = End2EndThermalImg.run_and_save_outer_optimization_distributed(
    geoms, rechp.α_init, rechp.β_init, freqs, weights, driver_plans_PSF, PSF_zcoords, jhp, PSF_scale, system_params;
    verbose = true, extra_test_objects = extra_test_objects
)

println("\n=== Done ===")
println("run_folder   = ", out.run_folder)
println("results_file = ", out.results_file)
println("final α      = ", out.α)
println("final β      = ", out.β)
println("final L      = ", out.history[end].L)
