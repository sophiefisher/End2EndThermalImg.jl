using End2EndThermalImg
using CUDA
using Printf
using Random
const E = End2EndThermalImg

# Checks the achromatic design's per-frequency centre values and gradients (gpu_achromatic_centers:
# forward + gpu_Δgeoms_per_freq) on the GPU against the CPU (device = Array), for the production
# parameter set's physics at one or more lens sizes, at the uniform lens and a random lens; then a
# few finite-difference directional derivatives on the GPU. Prints a summary per size. GPU values that
# disagree wildly with the CPU (~1e20 and up, NaN) have so far meant a faulty GPU (node d-14-2-1's
# GPU 0), not the code -- test the node with cluster_scripts/run_check_gpu_node.sh.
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

# The adjoint's depth sum as it was before the fix (src/gpu_psf.jl _add_Δgeoms_freq!): a
# sum(...; dims = 3) over the lazy broadcast. Kept here to test whether it is what went wrong.
function old_add_Δgeoms_freq!(Δg, pm, ΔPSF, iF, zc)
    Nuc, Nfar, nZ, nF, b, psfN = pm.Nuc, pm.Nfar, pm.nZ, pm.nF, pm.binN, pm.psfN
    ΔP = reshape(ΔPSF[:, :, iF:nF:nF*nZ], 1, psfN, 1, psfN, nZ)
    farF = reshape(view(pm.far, :, :, :, iF), b, psfN, b, psfN, nZ)
    Δfar = reshape((2 * pm.psf_factor[iF]) .* farF .* ΔP, Nfar, Nfar, nZ)
    Δt = similar(pm.cbuf[1]); fill!(Δt, 0)
    for zr in E._zchunks(pm)
        m = length(zr)
        fill!(pm.nearbuf, 0)
        view(pm.nearbuf, Nuc+1:Nuc+Nfar, Nuc+1:Nuc+Nfar, 1:m) .= view(Δfar, :, :, zr)
        pm.plan_fwd * pm.nearbuf
        pm.nearbuf .*= conj.(view(pm.Kn2f, :, :, iF))
        pm.plan_inv * pm.nearbuf
        Δt .+= dropdims(sum(conj.(E.efield_point_source.(pm.gridx, reshape(pm.gridx, 1, Nuc), view(zc, :, :, zr), pm.kinc[iF])) .*
                            view(pm.nearbuf, 1:Nuc, 1:Nuc, 1:m); dims = 3); dims = 3)
    end
    ds = E._clenshaw!(pm, pm.x0, view(pm.dcoefs, :, iF))
    Δg .+= real.(conj.(ds) .* Δt)
    Δg
end
function old_Δgeoms_from_ΔPSF(pm, ΔPSF)
    zc = E._to_device(pm, reshape(pm.zc, 1, 1, pm.nZ))
    Δg = similar(pm.x0); fill!(Δg, 0)
    for iF in 1:pm.nF
        old_add_Δgeoms_freq!(Δg, pm, ΔPSF, iF, zc)
    end
    Array(Δg)
end

stats(A) =@sprintf("max|.| = %.4g, mean|.| = %.4g, #zero = %d, #nonfinite = %d", maximum(abs, A), sum(abs, A) / length(A),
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
    # end-to-end training adjoint (all depths, zchunk 9: several depths per chunk): the summed
    # adjoint gpu_Δgeoms_from_ΔPSF (current code) and the pre-fix version, against finite
    # differences of ⟨ΔPSF, PSFs⟩, on the GPU
    if get(ENV, "E2E_TRAINING_CHECK", "1") == "1"
        g = E.gpu_setup(p, im; zchunk = 9, device = gpu_device)
        pm = g.pm
        E.gpu_set_PSF_scale!(pm, 1.0)
        geoms = lenses[2][2]
        E.gpu_far_fields!(pm, geoms)
        P0 = E.gpu_PSFs(pm)
        E.gpu_set_PSF_scale!(pm, 1 / maximum(Array(P0)))       # PSF values O(1)
        E.gpu_far_fields!(pm, geoms)
        Random.seed!(2)
        ΔPSF = E._to_device(pm, randn(size(P0)...))
        Δg_new = E.gpu_Δgeoms_from_ΔPSF(pm, ΔPSF)
        Δg_old = old_Δgeoms_from_ΔPSF(pm, ΔPSF)
        @printf("[training adjoint, %d depths, zchunk 9] current: %s\n", pm.nZ, stats(Δg_new))
        @printf("[training adjoint, %d depths, zchunk 9] pre-fix: %s;  rel. diff current vs pre-fix %.3g\n", pm.nZ, stats(Δg_old), reldiff(Δg_old, Δg_new))
        h = 1e-4 * (ub - lb)
        φ(gm) = (E.gpu_far_fields!(pm, gm); sum(Array(E.gpu_PSFs(pm)) .* Array(ΔPSF)))
        for k in 1:2
            d = randn(N, N); d ./= maximum(abs, d)
            fd = (φ(clamp.(geoms .+ h .* d, lb, ub)) - φ(clamp.(geoms .- h .* d, lb, ub))) / (2h)
            @printf("    FD check %d: FD = %.6g, current adjoint = %.6g (rel. err %.3g), pre-fix adjoint = %.6g (rel. err %.3g)\n",
                    k, fd, sum(Δg_new .* d), abs(sum(Δg_new .* d) - fd) / abs(fd), sum(Δg_old .* d), abs(sum(Δg_old .* d) - fd) / abs(fd))
        end
        E.gpu_release!(g)
        # pre-fix version on the achromatic (one-depth) model too
        m = E.gpu_achromatic_lens_model(p, im; device = gpu_device)
        E.gpu_set_PSF_scale!(m.pm, 1.0)
        v0, G_new = E.gpu_achromatic_centers(m.pm, lenses[1][2]; gradient = true)
        PSF = E.gpu_PSFs(m.pm); ΔPSF1 = similar(PSF); fill!(ΔPSF1, 0); c = cld(m.pm.psfN, 2)
        view(ΔPSF1, c:c, c:c, :) .= 1.0
        G_old_sum = old_Δgeoms_from_ΔPSF(m.pm, ΔPSF1)
        @printf("[achromatic model, uniform lens, gradient of the sum of centre values] current: %s;  pre-fix: %s\n",
                stats(dropdims(sum(G_new; dims = 3); dims = 3)), stats(G_old_sum))
        E.gpu_release!((; pm = m.pm, gim = (;)))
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
