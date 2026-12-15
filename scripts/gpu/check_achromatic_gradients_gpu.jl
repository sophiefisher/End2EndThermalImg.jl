using End2EndThermalImg
using CUDA
using Printf
using Random
const E = End2EndThermalImg

# Checks the achromatic design's per-frequency centre values and gradients (gpu_achromatic_centers:
# forward + gpu_Δgeoms_per_freq) on the GPU against the CPU (device = Array), for the production
# parameter set's physics at one or more lens sizes, at the uniform lens and a random lens; then a
# few finite-difference directional derivatives on the GPU. Prints a summary per size.
#
# Env vars:
#   E2E_PARAMS   parameter-set file (default scripts/params/production_1-2m.jl); its php/imghp,
#                except num_unit_cells (focal length scaled to keep the f-number)
#   E2E_SIZES    space-separated num_unit_cells values (default "256 2048")
#   E2E_DEVICES  "gpu cpu" (default) or "gpu" (skip the CPU reference, e.g. for speed)
#
# Run via: sbatch cluster_scripts/run_check_achromatic_gradients_gpu.sh

CUDA.functional() && CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), CUDA.functional() ? "   device = $(CUDA.name(CUDA.device()))" : "")
println("threads = ", Threads.nthreads())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_1-2m.jl"))
include(params_file)
php0, imghp0 = php, imghp
sizes = parse.(Int, split(get(ENV, "E2E_SIZES", "256 2048")))
devices = split(get(ENV, "E2E_DEVICES", "gpu cpu"))
gpu_device = CUDA.functional() ? CuArray : Array      # (CPU-only local test: both are Array)

function resized(N)
    p = PhysicsHyperParams(λlb_μm = php0.λlb_μm, λub_μm = php0.λub_μm, freq_order = php0.freq_order,
        focal_length_μm = php0.focal_length_μm * N / php0.num_unit_cells, num_unit_cells = N,
        unit_cell_length_μm = php0.unit_cell_length_μm, pillar_width_lb_μm = php0.pillar_width_lb_μm,
        pillar_width_ub_μm = php0.pillar_width_ub_μm, pillar_width_order = php0.pillar_width_order,
        pillar_height_μm = php0.pillar_height_μm, pillar_material = php0.pillar_material,
        substrate_height_μm = php0.substrate_height_μm, substrate_material = php0.substrate_material, nG = php0.nG)
    o = imghp0.object_type
    im = ImagingHyperParams(objN = imghp0.objN, imgN = imghp0.imgN, binN = imghp0.binN, sampleN = imghp0.sampleN,
        PSF_zlb_μm = imghp0.PSF_zlb_μm, PSF_zub_μm = imghp0.PSF_zub_μm, PSF_zlen = imghp0.PSF_zlen,
        smoothness_order = imghp0.smoothness_order,
        object_type = UniformlyRandomObject(Tlb = o.Tlb, Tub = o.Tub, zlb_μm = o.zlb_μm, zub_μm = o.zub_μm, zlen = o.zlen, php = p),
        noise_type = imghp0.noise_type, php = p)
    p, im
end

stats(A) = @sprintf("max|.| = %.4g, mean|.| = %.4g, #zero = %d, #nonfinite = %d", maximum(abs, A), sum(abs, A) / length(A),
                    count(iszero, A), count(!isfinite, A))
reldiff(A, B) = maximum(abs, A .- B) / max(maximum(abs, B), eps())

for N in sizes
    p, im = resized(N)
    println("\n================ num_unit_cells = $N (focal length $(p.focal_length_μm) μm) ================")
    lb, ub = p.pillar_width_lb, p.pillar_width_ub
    Random.seed!(1)
    lenses = ["uniform" => E.initialize_geoms(p, "uniform"),
              "random" => lb .+ (ub - lb) .* (0.25 .+ 0.5 .* rand(N, N))]
    results = Dict{String, Any}()
    for dev in devices
        device = dev == "gpu" ? gpu_device : Array
        t_setup = @elapsed m = E.gpu_achromatic_lens_model(p, im; device)
        E.gpu_set_PSF_scale!(m.pm, 1.0)
        vals0, _ = E.gpu_achromatic_centers(m.pm, lenses[1][2]; gradient = false)
        E.gpu_set_PSF_scale!(m.pm, 1 / minimum(vals0))      # as in the design: worst centre value = 1 at the uniform lens
        for (name, geoms) in lenses
            t = @elapsed (vals, G) = E.gpu_achromatic_centers(m.pm, geoms; gradient = true)
            results["$dev/$name"] = (; vals, G)
            @printf("[%s, %s lens] %.1f s (setup %.1f s): centre values min %.4g / max %.4g; gradient %s\n",
                    dev, name, t, t_setup, minimum(vals), maximum(vals), stats(G))
            # finite differences along random directions, on this device (central, step h in geoms units)
            if dev == "gpu"
                h = 1e-4 * (ub - lb)
                for k in 1:3
                    d = randn(N, N); d ./= maximum(abs, d)
                    vp, _ = E.gpu_achromatic_centers(m.pm, clamp.(geoms .+ h .* d, lb, ub); gradient = false)
                    vm, _ = E.gpu_achromatic_centers(m.pm, clamp.(geoms .- h .* d, lb, ub); gradient = false)
                    fd = (vp .- vm) ./ (2h)
                    ad = [sum(view(G, :, :, f) .* d) for f in 1:size(G, 3)]
                    @printf("    FD check %d: max|adjoint - FD| / max|FD| = %.3g   (max|FD| = %.4g, max|adjoint| = %.4g)\n",
                            k, reldiff(ad, fd), maximum(abs, fd), maximum(abs, ad))
                end
            end
        end
        E.gpu_release!((; pm = m.pm, gim = (;)))     # frees the model's device arrays (no-op on the CPU)
    end
    if all(haskey(results, "$d/uniform") for d in ("gpu", "cpu"))
        for (name, _) in lenses
            g, c = results["gpu/$name"], results["cpu/$name"]
            @printf("GPU vs CPU, %s lens: centre values rel. diff %.3g; gradients rel. diff %.3g\n",
                    name, reldiff(g.vals, c.vals), reldiff(g.G, c.G))
        end
    end
    flush(stdout)
end
println("\n=== Done ===")
