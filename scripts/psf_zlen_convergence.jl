using End2EndThermalImg
using Distributed
using LinearAlgebra
using Statistics
using Random
using JLD2
using Dates

# Determines what imghp.PSF_zlen (number of z-nodes, evenly spaced across PSF_zlb_μm/PSF_zub_μm,
# at which exact PSFs are computed -- any object pixel's true depth between two nodes is
# interpolated, see get_C_interp_3D) is needed for the forward-modeled image to converge. Mirrors
# scripts/frequency_order_convergence.jl's structure/rationale (moved out of a notebook for the
# same memory reason -- see that script's own header comment), run via
# cluster_scripts/run_psf_zlen_convergence.sh (sbatch). Results are saved to
# convergence_studies/psf_zlen_<datetime>/results.jld2, and the relative errors vs. the finest
# PSF_zlen are also printed at the end of the log.
#
# Unlike freq_order, PSF_zlen is unrelated to any object_type's own z-sampling (e.g.
# UniformlyRandomObject.zlen is just how finely the *synthetic test object's own ground truth* is
# drawn, not a forward-model numerical-accuracy parameter) -- what actually matters here is how
# rapidly the true PSF varies with z across the PSF_zlb_μm/PSF_zub_μm range. So this deliberately
# uses an object whose pixels span the *whole* PSF range (UniformlyRandomObject with the same
# z-extent as the PSFs), so a single formed image exercises interpolation quality across many
# different z-values at once. Its own zlen is set large so its z-grid is effectively continuous and
# isn't itself a limiting factor.
#
# History: the first run of this study (convergence_studies/psf_zlen_2026-11-*, see its log.out)
# used the old 0.9-2.1 m range, freq_order = 40, smoothness_order = 3.0, PSF_zlen up to 33, and the
# monochromatic-lens + random geometries; it chose PSF_zlen = 9. This version was updated for the
# 10-30 cm range (much faster PSF variation with z: ~75-112 distinguishable depth bins vs ~7-11,
# see system_param_notes in src/prepare.jl), and to match current production settings:
#   - smoothness_order = Inf (the interpolation kernel directly sets interpolation accuracy).
#   - freq_order = 20 (production value). Every image is compared against a reference at the same
#     freq_order, so frequency-quadrature error largely cancels; also halves resident-incident
#     memory, which grows as PSF_zlen x number of frequencies.
#   - "uniform" geoms (production's starting point) + a random geometry (stand-in for a complex
#     mid-optimization design). The monochromatic lens is skipped for now: its cached design is
#     keyed on the PSF range, so this range would need a fresh design_monochromatic_lens run.
#   - PSF_zlen = 3, 5, 9, 17, 33, 65 (2^k+1, so each grid's nodes are a subset of the next's), with
#     65 as the reference; extend if the errors haven't converged.
#
# Overridable via env vars without editing this file (defaults are the values above):
#   E2E_PSF_ZLB_UM / E2E_PSF_ZUB_UM : PSF (and object) z-range in μm, e.g. -3.0e5 / -1.0e5
#   E2E_PSF_ZLENS                   : comma-separated PSF_zlen list, e.g. "3,5,9,17,33,65"
# e.g. sbatch --export=ALL,E2E_PSF_ZLENS=3,5,9,17,33,65,129 cluster_scripts/run_psf_zlen_convergence.sh
#
# Since php (and therefore freqs/surrogates/n2f_kernels/FFT plans, none of which depend on
# PSF_zlen) stays identical across the whole sweep, those are only computed once -- only
# PSF_zcoords and the resident incident fields (which do depend on PSF_zlen) get rebuilt per
# iteration.

psf_zlb_μm = parse(Float64, get(ENV, "E2E_PSF_ZLB_UM", "-3.0e5"))
psf_zub_μm = parse(Float64, get(ENV, "E2E_PSF_ZUB_UM", "-1.0e5"))
psf_zlens = parse.(Int, split(get(ENV, "E2E_PSF_ZLENS", "3,5,9,17,33,65"), ","))
println("PSF/object z-range = ($psf_zlb_μm, $psf_zub_μm) μm   PSF_zlens = $psf_zlens")

nw = End2EndThermalImg.setup_cluster_workers()
println("nworkers = ", nworkers(), "  workers = ", workers())
println("threads per worker = ", [remotecall_fetch(Threads.nthreads, p) for p in workers()])

# --- Fixed php (freq_order = 20 throughout) and imghp builder ---

@everywhere begin
    php = PhysicsHyperParams(
        λlb_μm = 8.0,
        λub_μm = 12.0,
        freq_order = 20,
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

    # noise_type is required by ImagingHyperParams but unused: every image below is formed with
    # make_image_from_3D_distributed (the noiseless path).
    make_imghp(psf_zlen) = ImagingHyperParams(
        objN = 32,
        imgN = 128,
        binN = 3,
        sampleN = 1,
        PSF_zlb_μm = $psf_zlb_μm,
        PSF_zub_μm = $psf_zub_μm,
        PSF_zlen = psf_zlen,
        smoothness_order = Inf,
        object_type = UniformlyRandomObject(Tlb = 136.15, Tub = 450.15, zlb_μm = $psf_zlb_μm, zub_μm = $psf_zub_μm, zlen = 100_000, php = php),
        noise_type = RelativeNoise(0.0),
        php = php
    )

    # Reference imghp (coarsest PSF_zlen) -- only used for the FFT plans / PSF_scale choice below,
    # neither of which depends on PSF_zlen's exact value.
    imghp_ref = make_imghp(3)
end

println("\n--- fixed geometries ---")
geoms_uniform = End2EndThermalImg.initialize_geoms(php, "uniform")
println("extrema(geoms_uniform) = ", extrema(geoms_uniform))

Random.seed!(2)
geoms_random = rand(php.pillar_width_lb:eps():php.pillar_width_ub, php.num_unit_cells, php.num_unit_cells)
println("extrema(geoms_random) = ", extrema(geoms_random))

println("\n--- fixed object ---")
Random.seed!(1)
object = End2EndThermalImg.get_object(imghp_ref)
println("extrema(object.Tmap) = ", extrema(object.Tmap), "  extrema(object.zmap) = ", extrema(object.zmap))

println("\n--- setup (freq_order = $(php.freq_order), shared across every PSF_zlen below) ---")
driver_plans_n2f, driver_plans_PSF = End2EndThermalImg.setup_fft_plans_distributed!(php, imghp_ref)
freqs = End2EndThermalImg.get_freq_chebpoints(php)
n2f_kernels = End2EndThermalImg.compute_and_broadcast(:n2f_kernels, End2EndThermalImg.get_n2f_kernels, freqs, driver_plans_n2f, php, imghp_ref)

@everywhere begin
    surrogates = End2EndThermalImg.load_surrogate_models(php)
    weights = End2EndThermalImg.get_clenshaw_curtis_quadrature_weights(php)
end

println("\n--- PSF_scale per geometry (at PSF_zlen = $(imghp_ref.PSF_zlen)) ---")
@everywhere begin
    imghp = imghp_ref
    PSF_zcoords = End2EndThermalImg.get_PSF_zcoords(imghp)
end

End2EndThermalImg.assign_shard_indices!()
End2EndThermalImg.init_resident_incidents!(freqs, PSF_zcoords, php)

reference_scale = 1.0

End2EndThermalImg.update_geoms_and_fftPSFs!(geoms_uniform, freqs, php, imghp_ref, reference_scale)
image_uniform_at_reference = End2EndThermalImg.make_image_from_3D_distributed(object, weights, php, imghp_ref)
PSF_scale_uniform = End2EndThermalImg.choose_PSF_scale(image_uniform_at_reference, reference_scale; target_mean = 1.0)
println("PSF_scale_uniform = ", PSF_scale_uniform)

End2EndThermalImg.update_geoms_and_fftPSFs!(geoms_random, freqs, php, imghp_ref, reference_scale)
image_random_at_reference = End2EndThermalImg.make_image_from_3D_distributed(object, weights, php, imghp_ref)
PSF_scale_random = End2EndThermalImg.choose_PSF_scale(image_random_at_reference, reference_scale; target_mean = 1.0)
println("PSF_scale_random = ", PSF_scale_random)

# --- Sweep across PSF_zlen ---

geometries = [("uniform", geoms_uniform, PSF_scale_uniform), ("random", geoms_random, PSF_scale_random)]
geometry_labels = first.(geometries)

images = Dict{Tuple{String, Int}, Matrix{Float64}}()

for psf_zlen in psf_zlens
    println("\n=== PSF_zlen = $psf_zlen ===")

    @everywhere begin
        imghp = make_imghp($psf_zlen)
        PSF_zcoords = End2EndThermalImg.get_PSF_zcoords(imghp)
    end

    t_setup = @elapsed begin
        End2EndThermalImg.assign_shard_indices!()
        End2EndThermalImg.init_resident_incidents!(freqs, PSF_zcoords, php)
    end
    println("  setup: $(t_setup) s")

    for (label, geoms, PSF_scale) in geometries
        t_image = @elapsed begin
            End2EndThermalImg.update_geoms_and_fftPSFs!(geoms, freqs, php, imghp, PSF_scale)
            image = End2EndThermalImg.make_image_from_3D_distributed(object, weights, php, imghp)
        end
        images[(label, psf_zlen)] = image
        println("  $label: $(t_image) s  mean(image) = $(mean(image))")
    end
end

# --- Save results ---

root = "convergence_studies"
isdir(root) || mkdir(root)
datetime = now()
run_folder = joinpath(root, "psf_zlen_$(datetime)")
mkdir(run_folder)
results_file = joinpath(run_folder, "results.jld2")
@save results_file psf_zlens geometry_labels geoms_uniform geoms_random object PSF_scale_uniform PSF_scale_random images php imghp_ref psf_zlb_μm psf_zub_μm

# --- Relative L2 error vs. the finest PSF_zlen, plus the ratio between successive levels (a
# roughly constant ratio means the error is in its asymptotic convergence regime) ---

psf_zlen_ref = maximum(psf_zlens)
println("\n=== Relative L2 image error vs. PSF_zlen = $psf_zlen_ref ===")
for label in geometry_labels
    println("\n$label:")
    ref = images[(label, psf_zlen_ref)]
    prev_err = nothing
    for psf_zlen in sort(psf_zlens)
        err = norm(images[(label, psf_zlen)] - ref) / norm(ref)
        ratio = (prev_err === nothing || err == 0) ? "" : "   (previous / this = $(round(prev_err / err, sigdigits = 3)))"
        println("  PSF_zlen = $(lpad(psf_zlen, 4)) : $(err)$ratio")
        prev_err = err
    end
end

println("\n=== Done ===")
println("run_folder   = ", run_folder)
println("results_file = ", results_file)
