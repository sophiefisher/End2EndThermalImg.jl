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

# Hyperparameters (php, imghp, opthp, rechp, jhp) live in a parameter-set file under
# scripts/params/, loaded on every process -- shared with scripts/test_reconstruction_alpha_beta.jl
# so the two can't drift apart. Pick a set with E2E_PARAMS (default: the current 10-30 cm set),
# e.g. to rerun the previous 0.9-2.1 m set:
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_0.9-2.1m.jl cluster_scripts/run_endtoend_opt.sh
params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
println("params_file = ", params_file)

# α_init/β_init come from the parameter-set file's own defaults (literal values, not :auto -- :auto
# would run resolve_initial_α_β, see src/tune_regularization.jl, a local single-starting-point
# LD_LBFGS search that earlier (α, β) sweeps, convergence_studies/alpha_beta_sweep_*, found getting
# stuck near its own starting point). Still overridable via E2E_ALPHA_INIT/E2E_BETA_INIT env vars
# (including back to "auto") without editing any file, e.g.:
#   sbatch --export=ALL,E2E_ALPHA_INIT=1e-7,E2E_BETA_INIT=1e-12 cluster_scripts/run_endtoend_opt.sh
parse_αβ_init(s) = s == "auto" ? :auto : parse(Float64, s)
α_override = haskey(ENV, "E2E_ALPHA_INIT") ? parse_αβ_init(ENV["E2E_ALPHA_INIT"]) : nothing
β_override = haskey(ENV, "E2E_BETA_INIT") ? parse_αβ_init(ENV["E2E_BETA_INIT"]) : nothing

@everywhere begin
    αβ_init_override = ($(QuoteNode(α_override)), $(QuoteNode(β_override)))
    include($params_file)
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
