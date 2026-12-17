using End2EndThermalImg
using CUDA
using FFTW
using Printf
using Random
const E = End2EndThermalImg

# Tests the pieces of the GPU PSF model separately, at production size, to locate the intermittent
# corruption seen at num_unit_cells = 2048 (check_gpu_determinism.jl, job 6492364):
#   1. kernel storage: every frequency's slice of the n2f kernel array (one Nn2f x Nn2f x nF array,
#      4.2 GB at 2048) copied back to the host vs the host kernels, twice
#   2. FFTs: the model's in-place forward + inverse plans on fixed random data (round trip, and the
#      forward transform vs FFTW on the host), repeated
#   3. kernel multiply: nearbuf .*= view(Kn2f, :, :, iF) vs the same product on the host, for a few iF
#   4. full forward pass: all PSF pixels (not just the centres) across repeats, and non-finite counts
# Uses the production parameter set's physics with the lens resized (focal length scaled to keep the
# f-number), one PSF depth (the centre), all frequencies -- the achromatic model's layout.
#
# Env vars:
#   E2E_PARAMS   parameter-set file (default scripts/params/production_1-2m.jl)
#   E2E_SIZES    space-separated num_unit_cells values (default "2048 1024")
#   E2E_REPEATS  repeats for tests 2 and 4 (default 3)

CUDA.functional() && CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), CUDA.functional() ? "   device = $(CUDA.name(CUDA.device()))" : "",
        "   threads = ", Threads.nthreads())
include(abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_1-2m.jl")))
php0, imghp0 = php, imghp
sizes = parse.(Int, split(get(ENV, "E2E_SIZES", "2048 1024")))
repeats = parse(Int, get(ENV, "E2E_REPEATS", "3"))
device = CUDA.functional() ? CuArray : Array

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

reldiff(A, B) = maximum(abs, A .- B) / max(maximum(abs, B), eps())
verdict(ok) = ok ? "OK" : "BAD"

for N in sizes
    p, im = resized(N)
    freqs = E.get_freq_chebpoints(p)
    zcs = E.get_PSF_zcoords(im)
    zc = zcs[cld(length(zcs), 2)]
    surrogates = E.load_surrogate_models(p)
    plans_n2f, _ = E.get_fft_plans(p, im)
    K = E.get_n2f_kernels(freqs, plans_n2f, p, im)
    pm = E.gpu_psf_model(surrogates, K, freqs, p, im, 1.0; device, zchunk = 1, zcoords = [zc])
    nF, Nn2f = pm.nF, pm.Nn2f
    @printf("\n================ num_unit_cells = %d: Nn2f = %d, Kn2f array %.2f GB, nF = %d ================\n",
            N, Nn2f, sizeof(ComplexF64) * Nn2f^2 * nF / 1e9, nF)

    # 1. kernel storage
    for pass in 1:2
        bad = Int[]
        for iF in 1:nF
            Array(view(pm.Kn2f, :, :, iF)) == K[iF] || push!(bad, iF)
        end
        @printf("1. kernel storage, pass %d: %d of %d frequency slices differ from the host kernels %s %s\n",
                pass, length(bad), nF, isempty(bad) ? "" : "(iF = $(bad))", verdict(isempty(bad)))
    end

    # 2. FFTs on the model's buffer and plans
    Random.seed!(1)
    X = randn(ComplexF64, Nn2f, Nn2f, 1)
    FX = fft(X, (1, 2))
    for r in 1:repeats
        copyto!(pm.nearbuf, X)
        pm.plan_fwd * pm.nearbuf
        e_fwd = reldiff(Array(pm.nearbuf), FX)
        pm.plan_inv * pm.nearbuf
        e_rt = reldiff(Array(pm.nearbuf), X)
        @printf("2. FFT repeat %d: forward vs FFTW rel. err %.3g, round trip rel. err %.3g %s\n",
                r, e_fwd, e_rt, verdict(e_fwd < 1e-10 && e_rt < 1e-10))
    end

    # 3. kernel multiply
    for iF in unique([1, cld(nF, 2), nF])
        copyto!(pm.nearbuf, X)
        pm.nearbuf .*= view(pm.Kn2f, :, :, iF)
        e = reldiff(Array(pm.nearbuf)[:, :, 1], X[:, :, 1] .* K[iF])
        @printf("3. kernel multiply, iF = %d: rel. err %.3g %s\n", iF, e, verdict(e < 1e-12))
    end

    # 4. full forward pass, all PSF pixels
    Random.seed!(2)
    lb, ub = p.pillar_width_lb, p.pillar_width_ub
    geoms = lb .+ (ub - lb) .* (0.25 .+ 0.5 .* rand(N, N))
    ref = nothing
    for r in 1:repeats
        E.gpu_far_fields!(pm, geoms)
        P = Array(E.gpu_PSFs(pm))
        nonfinite = count(!isfinite, P)
        if ref === nothing
            ref = P
            @printf("4. forward repeat %d: max PSF %.4g, #nonfinite %d %s\n", r, maximum(abs, P), nonfinite, verdict(nonfinite == 0))
        else
            nd = count(P .!= ref)
            @printf("4. forward repeat %d: #nonfinite %d, #pixels differing from repeat 1: %d of %d (max rel. diff %.3g) %s\n",
                    r, nonfinite, nd, length(P), reldiff(P, ref), verdict(nonfinite == 0 && nd == 0))
        end
    end
    E.gpu_release!((; pm = pm, gim = (;)))
    flush(stdout)
end
println("\n=== Done ===")
