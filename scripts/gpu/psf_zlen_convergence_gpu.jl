using End2EndThermalImg
using CUDA
using LinearAlgebra
using Statistics
using Random
using JLD2
using Dates
const E = End2EndThermalImg

# Single-GPU-node version of scripts/psf_zlen_convergence.jl (see its header for the rationale):
# forms one noiseless image of a fixed object whose depths span the whole PSF range, at each
# PSF_zlen, for a few fixed geometries, and reports the relative L2 error vs. the finest PSF_zlen.
# PSFs and images are computed on the GPU (src/gpu_psf.jl, src/gpu.jl); a fresh gpu_setup per
# PSF_zlen. Same fixed object (Random.seed!(1)), same random geometry (Random.seed!(2)), PSF_scale
# chosen per geometry at the coarsest PSF_zlen and held fixed, same results.jld2 layout (plus
# freq_order / smoothness_order).
#
# Env vars (defaults = the 1-2 m production range at the GPU production settings):
#   E2E_PSF_ZLB_UM / E2E_PSF_ZUB_UM : PSF (and object) z-range in μm (default -2.0e6 / -1.0e6)
#   E2E_PSF_ZLENS                   : comma-separated list (default 3,5,9,17,33,65); the last
#                                     (largest) is the reference
#   E2E_FREQ_ORDER                  : default 40
#   E2E_SMOOTHNESS_ORDER            : default Inf
#   E2E_LENS_GEOMS                  : optional .jld2 with `geoms_mono` (an earlier convergence
#                                     study's results.jld2) or `geoms_opt_flat` (an inversedesign/
#                                     lens design's results.jld2) -- adds a "lens" geometry
#   E2E_ZCHUNK                      : PSF depths per batched n2f FFT (default 9)
#   E2E_PSF_SCALE_ZLEN              : PSF_zlen at which each geometry's PSF_scale is chosen
#                                     (default: the smallest in E2E_PSF_ZLENS). Set it explicitly to
#                                     split one study across jobs with consistent scales -- e.g. the
#                                     largest PSF_zlen alone, since at freq_order = 40 a PSF_zlen = 65
#                                     setup needs ~17 GB (mostly the nF x nZ far-field buffer) and
#                                     several successive setups in one process don't fit in 32 GB.
#
# Run via: sbatch cluster_scripts/run_psf_zlen_convergence_gpu.sh

CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

psf_zlb_μm = parse(Float64, get(ENV, "E2E_PSF_ZLB_UM", "-2.0e6"))
psf_zub_μm = parse(Float64, get(ENV, "E2E_PSF_ZUB_UM", "-1.0e6"))
psf_zlens = parse.(Int, split(get(ENV, "E2E_PSF_ZLENS", "3,5,9,17,33,65"), ","))
freq_order = parse(Int, get(ENV, "E2E_FREQ_ORDER", "40"))
smoothness_order = parse(Float64, get(ENV, "E2E_SMOOTHNESS_ORDER", "Inf"))
lens_geoms_file = get(ENV, "E2E_LENS_GEOMS", "")
zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9"))
println("PSF/object z-range = ($psf_zlb_μm, $psf_zub_μm) μm   PSF_zlens = $psf_zlens   freq_order = $freq_order   smoothness_order = $smoothness_order")

php = PhysicsHyperParams(
    λlb_μm = 8.0,
    λub_μm = 12.0,
    freq_order = freq_order,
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

# noise_type is required but unused: every image here is noiseless (gpu_make_image)
make_imghp(psf_zlen) = ImagingHyperParams(
    objN = 32,
    imgN = 128,
    binN = 3,
    sampleN = 1,
    PSF_zlb_μm = psf_zlb_μm,
    PSF_zub_μm = psf_zub_μm,
    PSF_zlen = psf_zlen,
    smoothness_order = smoothness_order,
    object_type = UniformlyRandomObject(Tlb = 136.15, Tub = 450.15, zlb_μm = psf_zlb_μm, zub_μm = psf_zub_μm, zlen = 100_000, php = php),
    noise_type = RelativeNoise(0.0),
    php = php
)
psf_scale_zlen = parse(Int, get(ENV, "E2E_PSF_SCALE_ZLEN", string(minimum(psf_zlens))))
imghp_ref = make_imghp(psf_scale_zlen)   # for the object draw / PSF_scale choice only

println("\n--- fixed geometries ---")
geometries_geoms = Pair{String, Matrix{Float64}}["uniform" => E.initialize_geoms(php, "uniform")]
Random.seed!(2)
push!(geometries_geoms, "random" => rand(php.pillar_width_lb:eps():php.pillar_width_ub, php.num_unit_cells, php.num_unit_cells))
if !isempty(lens_geoms_file)
    lens_saved = load(lens_geoms_file)   # a convergence study's results.jld2 (geoms_mono) or a lens design's (geoms_opt_flat)
    geoms_lens = haskey(lens_saved, "geoms_mono") ? lens_saved["geoms_mono"] : E.unflatten_square_matrix(lens_saved["geoms_opt_flat"])
    size(geoms_lens) == (php.num_unit_cells, php.num_unit_cells) || error("lens geoms have size $(size(geoms_lens))")
    all(php.pillar_width_lb .<= geoms_lens .<= php.pillar_width_ub) ||
        error("lens geoms $(extrema(geoms_lens)) are outside the pillar-width range ($(php.pillar_width_lb), $(php.pillar_width_ub))")
    push!(geometries_geoms, "lens" => geoms_lens)
    println("lens geoms from ", lens_geoms_file)
end
geometry_labels = first.(geometries_geoms)
for (label, geoms) in geometries_geoms
    println(label, ": extrema = ", extrema(geoms))
end

println("\n--- fixed object ---")
Random.seed!(1)
object = E.get_object(imghp_ref)
println("extrema(object.Tmap) = ", extrema(object.Tmap), "  extrema(object.zmap) = ", extrema(object.zmap))

println("\n--- PSF_scale per geometry (at PSF_zlen = $(imghp_ref.PSF_zlen)) ---")
g = E.gpu_setup(php, imghp_ref; zchunk)
PSF_scales = Dict{String, Float64}()
for (label, geoms) in geometries_geoms
    E.gpu_set_PSF_scale!(g.pm, 1.0)
    E.gpu_compute_fftPSFs!(g.pm, g.gim, geoms)
    PSF_scales[label] = E.choose_PSF_scale(E.gpu_make_image(g.gim, object), 1.0; target_mean = 1.0)
    println("PSF_scale_", label, " = ", PSF_scales[label])
end
E.gpu_release!(g)

images = Dict{Tuple{String, Int}, Matrix{Float64}}()
for psf_zlen in psf_zlens
    println("\n=== PSF_zlen = $psf_zlen ===")
    imghp = make_imghp(psf_zlen)
    t_setup = @elapsed (g = E.gpu_setup(php, imghp; zchunk))
    println("  setup: $(round(t_setup, digits = 1)) s")
    for (label, geoms) in geometries_geoms
        t_image = @elapsed begin
            E.gpu_set_PSF_scale!(g.pm, PSF_scales[label])
            E.gpu_compute_fftPSFs!(g.pm, g.gim, geoms)
            image = E.gpu_make_image(g.gim, object)
        end
        images[(label, psf_zlen)] = image
        println("  $label: $(round(t_image, digits = 2)) s  mean(image) = $(mean(image))")
    end
    E.gpu_release!(g)
end

# --- Save results ---

root = "convergence_studies"
isdir(root) || mkdir(root)
datetime = now()
run_folder = joinpath(root, "psf_zlen_$(datetime)")
mkdir(run_folder)
E._write_backend_note(run_folder)
results_file = joinpath(run_folder, "results.jld2")
@save results_file psf_zlens geometry_labels geometries_geoms object PSF_scales images php imghp_ref psf_zlb_μm psf_zub_μm freq_order smoothness_order lens_geoms_file psf_scale_zlen

# --- Relative L2 error vs. the finest PSF_zlen, plus successive-level ratios ---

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
