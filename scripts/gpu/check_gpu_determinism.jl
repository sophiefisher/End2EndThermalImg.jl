using End2EndThermalImg
using CUDA
using Printf
using Random
const E = End2EndThermalImg

# Determinism check of the GPU PSF model at production size: repeats the achromatic model's
# per-frequency centre values + gradients (gpu_achromatic_centers) for a uniform and a random lens
# several times in one process, and compares every repeat with the first and with central finite
# differences. On a healthy GPU every repeat is bitwise identical and the FD checks pass; repeats
# that differ (e.g. NaN/Inf/1e306 values) point to faulty hardware -- as on node d-14-2-1's GPU 0
# (node check job 6493119), which caused the garbage achromatic gradients first blamed on the code.
# Run on each GPU of a suspect node with cluster_scripts/run_check_gpu_node.sh, or in fresh processes
# with different settings (threads, memory pool) with cluster_scripts/run_check_gpu_determinism.sh.
#
# Env vars:
#   E2E_PARAMS   parameter-set file (default scripts/params/production_1-2m.jl); its php/imghp as is
#   E2E_REPEATS  repeats per lens (default 3)
#   E2E_LABEL    label printed with every line (default "")

CUDA.functional() && CUDA.allowscalar(false)
label = get(ENV, "E2E_LABEL", "")
println("[$label] CUDA functional = ", CUDA.functional(), CUDA.functional() ? "   device = $(CUDA.name(CUDA.device()))" : "",
        "   threads = ", Threads.nthreads(), "   JULIA_CUDA_MEMORY_POOL = ", get(ENV, "JULIA_CUDA_MEMORY_POOL", "(default)"))
include(abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_1-2m.jl")))
repeats = parse(Int, get(ENV, "E2E_REPEATS", "3"))
device = CUDA.functional() ? CuArray : Array
N = php.num_unit_cells
lb, ub = php.pillar_width_lb, php.pillar_width_ub

stats(A) = @sprintf("max|.| = %.4g, #nonfinite = %d", maximum(abs, A), count(!isfinite, A))
reldiff(A, B) = maximum(abs, A .- B) / max(maximum(abs, B), eps())

m = E.gpu_achromatic_lens_model(php, imghp; device)
pm = m.pm
E.gpu_set_PSF_scale!(pm, 1.0)
v0, _ = E.gpu_achromatic_centers(pm, E.initialize_geoms(php, "uniform"); gradient = false)
E.gpu_set_PSF_scale!(pm, 1 / minimum(v0))
Random.seed!(1)
lenses = ["uniform" => E.initialize_geoms(php, "uniform"), "random" => lb .+ (ub - lb) .* (0.25 .+ 0.5 .* rand(N, N))]
n_bad = 0
for (name, geoms) in lenses
    ref = nothing
    for r in 1:repeats
        t = @elapsed (vals, G) = E.gpu_achromatic_centers(pm, geoms; gradient = true)
        if ref === nothing
            ref = (vals, G)
            # finite-difference check of the first repeat along one random direction
            h = 1e-4 * (ub - lb)
            d = randn(N, N); d ./= maximum(abs, d)
            vp, _ = E.gpu_achromatic_centers(pm, clamp.(geoms .+ h .* d, lb, ub); gradient = false)
            vm, _ = E.gpu_achromatic_centers(pm, clamp.(geoms .- h .* d, lb, ub); gradient = false)
            fd = (vp .- vm) ./ (2h)
            ad = [sum(view(G, :, :, f) .* d) for f in 1:size(G, 3)]
            err = reldiff(ad, fd)
            global n_bad += !(err < 1e-3)
            @printf("[%s] %s lens, repeat %d (%.1f s): values %s; gradient %s; FD rel. err %.3g %s\n",
                    label, name, r, t, stats(vals), stats(G), err, err < 1e-3 ? "OK" : "BAD")
        else
            dv, dG = reldiff(vals, ref[1]), reldiff(G, ref[2])
            global n_bad += !(dv < 1e-10 && dG < 1e-10)
            @printf("[%s] %s lens, repeat %d (%.1f s): values %s; gradient %s; vs repeat 1: values %.3g, gradient %.3g %s\n",
                    label, name, r, t, stats(vals), stats(G), dv, dG, dv < 1e-10 && dG < 1e-10 ? "OK" : "DIFFERENT")
        end
        flush(stdout)
    end
end
println("[$label] SUMMARY: ", n_bad == 0 ? "all repeats reproducible and FD checks OK" : "$n_bad problem(s)")
