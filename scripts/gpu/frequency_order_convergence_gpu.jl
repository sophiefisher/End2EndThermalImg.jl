using End2EndThermalImg
using CUDA
using LinearAlgebra
using Statistics
using Random
using JLD2
using Dates
const E = End2EndThermalImg

# Single-GPU-node version of scripts/frequency_order_convergence.jl: what freq_order (Chebyshev
# frequency points, for both the Clenshaw-Curtis quadrature over the band and the surrogate's
# frequency grid) the forward-modeled image needs. Forms one noiseless image of a fixed object at
# each freq_order, for a few fixed geometries, and reports the relative L2 error vs. the largest
# freq_order. PSFs and images on the GPU; a fresh gpu_setup per freq_order.
#
# Differences from the CPU study (which imaged a single-depth object at 1.5 m with PSF_zlen = 3):
# the object's depths span the whole PSF range (UniformlyRandomObject, as in
# psf_zlen_convergence_gpu.jl), so frequency convergence is checked at every depth; PSF_zlen is
# held fixed throughout, so depth-interpolation error is identical at every freq_order and largely
# cancels in the comparison; smoothness_order = Inf (production). Fixed object (Random.seed!(1)),
# random geometry (Random.seed!(2)), PSF_scale chosen per geometry at one freq_order and held fixed.
#
# Env vars (defaults = the 10-30 cm production range):
#   E2E_PSF_ZLB_UM / E2E_PSF_ZUB_UM : PSF (and object) z-range in μm (default -3.0e5 / -1.0e5)
#   E2E_FREQ_ORDERS                 : comma-separated list (default 5,10,20,40,80); largest = reference
#   E2E_PSF_ZLEN                    : fixed PSF_zlen (default 17)
#   E2E_SMOOTHNESS_ORDER            : default Inf
#   E2E_LENS_GEOMS                  : optional .jld2 with `geoms_mono` (a convergence study's results)
#                                     or `geoms_opt_flat` (an inversedesign/ lens design's results)
#                                     -- adds a "lens" geometry
#   E2E_PSF_SCALE_FREQ_ORDER        : freq_order at which PSF_scale is chosen (default 20). Set the
#                                     same value in every job when splitting one study across jobs
#                                     (e.g. the 80 reference alone: ~16 GB of GPU memory at PSF_zlen 17).
#   E2E_ZCHUNK                      : PSF depths per batched n2f FFT (default 9)
# Each freq_order needs its surrogate file in surdata/ (5, 10, 20, 40, 80 exist for this php).
# Pass comma-separated lists through the environment, not sbatch --export (which splits on commas):
#   E2E_FREQ_ORDERS=5,10,20,40 sbatch --export=ALL cluster_scripts/run_frequency_order_convergence_gpu.sh

CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

psf_zlb_μm = parse(Float64, get(ENV, "E2E_PSF_ZLB_UM", "-3.0e5"))
psf_zub_μm = parse(Float64, get(ENV, "E2E_PSF_ZUB_UM", "-1.0e5"))
freq_orders = parse.(Int, split(get(ENV, "E2E_FREQ_ORDERS", "5,10,20,40,80"), ","))
psf_zlen = parse(Int, get(ENV, "E2E_PSF_ZLEN", "17"))
smoothness_order = parse(Float64, get(ENV, "E2E_SMOOTHNESS_ORDER", "Inf"))
lens_geoms_file = get(ENV, "E2E_LENS_GEOMS", "")
psf_scale_freq_order = parse(Int, get(ENV, "E2E_PSF_SCALE_FREQ_ORDER", "20"))
zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9"))
println("PSF/object z-range = ($psf_zlb_μm, $psf_zub_μm) μm   freq_orders = $freq_orders   PSF_zlen = $psf_zlen   smoothness_order = $smoothness_order   PSF_scale chosen at freq_order = $psf_scale_freq_order")

make_php(freq_order) = PhysicsHyperParams(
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
make_imghp(php) = ImagingHyperParams(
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
php_ref = make_php(psf_scale_freq_order)
imghp_ref = make_imghp(php_ref)     # for the object draw / PSF_scale choice only

println("\n--- fixed geometries ---")
geometries_geoms = Pair{String, Matrix{Float64}}["uniform" => E.initialize_geoms(php_ref, "uniform")]
Random.seed!(2)
push!(geometries_geoms, "random" => rand(php_ref.pillar_width_lb:eps():php_ref.pillar_width_ub, php_ref.num_unit_cells, php_ref.num_unit_cells))
if !isempty(lens_geoms_file)
    lens_saved = load(lens_geoms_file)   # a convergence study's results.jld2 (geoms_mono) or a lens design's (geoms_opt_flat)
    geoms_lens = haskey(lens_saved, "geoms_mono") ? lens_saved["geoms_mono"] : E.unflatten_square_matrix(lens_saved["geoms_opt_flat"])
    size(geoms_lens) == (php_ref.num_unit_cells, php_ref.num_unit_cells) || error("lens geoms have size $(size(geoms_lens))")
    all(php_ref.pillar_width_lb .<= geoms_lens .<= php_ref.pillar_width_ub) ||
        error("lens geoms $(extrema(geoms_lens)) are outside the pillar-width range ($(php_ref.pillar_width_lb), $(php_ref.pillar_width_ub))")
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

println("\n--- PSF_scale per geometry (at freq_order = $psf_scale_freq_order) ---")
g = E.gpu_setup(php_ref, imghp_ref; zchunk)
PSF_scales = Dict{String, Float64}()
for (label, geoms) in geometries_geoms
    E.gpu_set_PSF_scale!(g.pm, 1.0)
    E.gpu_compute_fftPSFs!(g.pm, g.gim, geoms)
    PSF_scales[label] = E.choose_PSF_scale(E.gpu_make_image(g.gim, object), 1.0; target_mean = 1.0)
    println("PSF_scale_", label, " = ", PSF_scales[label])
end
E.gpu_release!(g)

images = Dict{Tuple{String, Int}, Matrix{Float64}}()
for freq_order in freq_orders
    println("\n=== freq_order = $freq_order ===")
    php = make_php(freq_order)
    t_setup = @elapsed (g = E.gpu_setup(php, make_imghp(php); zchunk))
    println("  setup: $(round(t_setup, digits = 1)) s")
    for (label, geoms) in geometries_geoms
        t_image = @elapsed begin
            E.gpu_set_PSF_scale!(g.pm, PSF_scales[label])
            E.gpu_compute_fftPSFs!(g.pm, g.gim, geoms)
            image = E.gpu_make_image(g.gim, object)
        end
        images[(label, freq_order)] = image
        println("  $label: $(round(t_image, digits = 2)) s  mean(image) = $(mean(image))")
    end
    E.gpu_release!(g)
end

# --- Save results ---

root = "convergence_studies"
isdir(root) || mkdir(root)
datetime = now()
run_folder = joinpath(root, "freq_order_$(datetime)")
mkdir(run_folder)
E._write_backend_note(run_folder)
results_file = joinpath(run_folder, "results.jld2")
@save results_file freq_orders geometry_labels geometries_geoms object PSF_scales images php_ref imghp_ref psf_zlb_μm psf_zub_μm psf_zlen smoothness_order lens_geoms_file psf_scale_freq_order

# --- Relative L2 error vs. the largest freq_order, plus successive-level ratios ---

freq_order_ref = maximum(freq_orders)
println("\n=== Relative L2 image error vs. freq_order = $freq_order_ref ===")
for label in geometry_labels
    println("\n$label:")
    ref = images[(label, freq_order_ref)]
    prev_err = nothing
    for freq_order in sort(freq_orders)
        err = norm(images[(label, freq_order)] - ref) / norm(ref)
        ratio = (prev_err === nothing || err == 0) ? "" : "   (previous / this = $(round(prev_err / err, sigdigits = 3)))"
        println("  freq_order = $(lpad(freq_order, 4)) : $(err)$ratio")
        prev_err = err
    end
end

println("\n=== Done ===")
println("run_folder   = ", run_folder)
println("results_file = ", results_file)
