using End2EndThermalImg
using CUDA
using Printf
using Random
const E = End2EndThermalImg

# Steps through the GPU PSF model's adjoint (src/gpu_psf.jl _add_Δgeoms_freq!) at production size,
# comparing every intermediate array with the same step of an identical CPU (device = Array) model,
# for a few frequencies, repeated -- to find which operation corrupts the GPU gradients
# (check_gpu_determinism.jl, job 6492364; the forward pass itself is clean, check_gpu_components.jl,
# job 6492526).
#
# Env vars:
#   E2E_PARAMS   parameter-set file (default scripts/params/production_1-2m.jl); its php/imghp as is
#   E2E_MODEL    "achromatic" (all frequencies, the centre depth only, zchunk 1; default) or
#                "training" (all frequencies and depths, zchunk 9, as in end-to-end training)
#   E2E_REPEATS  GPU repeats per frequency (default 3)
#   E2E_FREQS    space-separated frequency indices (default "1 21 41")

CUDA.functional() && CUDA.allowscalar(false)
model = get(ENV, "E2E_MODEL", "achromatic")
println("[$model] CUDA functional = ", CUDA.functional(), CUDA.functional() ? "   device = $(CUDA.name(CUDA.device()))" : "",
        "   threads = ", Threads.nthreads())
include(abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_1-2m.jl")))
repeats = parse(Int, get(ENV, "E2E_REPEATS", "3"))
gpu = CUDA.functional() ? CuArray : Array

freqs = E.get_freq_chebpoints(php)
zcs = E.get_PSF_zcoords(imghp)
zcoords, zchunk = model == "training" ? (zcs, 9) : ([zcs[cld(length(zcs), 2)]], 1)
surrogates = E.load_surrogate_models(php)
plans_n2f, _ = E.get_fft_plans(php, imghp)
K = E.get_n2f_kernels(freqs, plans_n2f, php, imghp)
build(device) = E.gpu_psf_model(surrogates, K, freqs, php, imghp, 1.0; device, zchunk, zcoords)
pm_g, pm_c = build(gpu), build(Array)
nF, nZ, N = pm_c.nF, pm_c.nZ, pm_c.Nuc
fidx = filter(<=(nF), parse.(Int, split(get(ENV, "E2E_FREQS", "1 21 41"))))
@printf("[%s] num_unit_cells = %d, nF = %d, nZ = %d, zchunk = %d, frequencies checked: %s\n", model, N, nF, nZ, pm_c.zchunk, fidx)

Random.seed!(1)
lb, ub = php.pillar_width_lb, php.pillar_width_ub
geoms = lb .+ (ub - lb) .* (0.25 .+ 0.5 .* rand(N, N))
for pm in (pm_g, pm_c); E.gpu_far_fields!(pm, geoms); end
P = Array(E.gpu_PSFs(pm_c))
scale = 1 / maximum(P)
for pm in (pm_g, pm_c); E.gpu_set_PSF_scale!(pm, scale); end
ΔPSF_host = randn(size(P)...)
ΔPSF = Dict(pm_g => E._to_device(pm_g, ΔPSF_host), pm_c => ΔPSF_host)

reldiff(A, B) = maximum(abs, A .- B) / max(maximum(abs, B), eps())
@printf("[%s] forward far fields GPU vs CPU: rel. diff %.3g; x0 rel. diff %.3g\n", model,
        reldiff(Array(pm_g.far), pm_c.far), reldiff(Array(pm_g.x0), pm_c.x0))

# the steps of _add_Δgeoms_freq! (current code), each intermediate copied to the host
function steps(pm, ΔPSF, iF)
    Nuc, Nfar, nZ, nF, b, psfN = pm.Nuc, pm.Nfar, pm.nZ, pm.nF, pm.binN, pm.psfN
    out = Pair{String, Array}[]
    ΔPsel = ΔPSF[:, :, iF:nF:nF*nZ];                        push!(out, "ΔPSF[:, :, iF:nF:end]" => Array(ΔPsel))
    ΔP = reshape(ΔPsel, 1, psfN, 1, psfN, nZ)
    farF = reshape(view(pm.far, :, :, :, iF), b, psfN, b, psfN, nZ)
    Δfar = reshape((2 * pm.psf_factor[iF]) .* farF .* ΔP, Nfar, Nfar, nZ)
    push!(out, "Δfar (5-d broadcast)" => Array(Δfar))
    Δt = similar(pm.cbuf[1]); fill!(Δt, 0)
    for (c, zr) in enumerate(E._zchunks(pm))
        m = length(zr)
        fill!(pm.nearbuf, 0)
        view(pm.nearbuf, Nuc+1:Nuc+Nfar, Nuc+1:Nuc+Nfar, 1:m) .= view(Δfar, :, :, zr)
        push!(out, "chunk $c: crop' into nearbuf" => Array(pm.nearbuf))
        pm.plan_fwd * pm.nearbuf;                            push!(out, "chunk $c: forward FFT" => Array(pm.nearbuf))
        pm.nearbuf .*= conj.(view(pm.Kn2f, :, :, iF));       push!(out, "chunk $c: × conj(Kn2f)" => Array(pm.nearbuf))
        pm.plan_inv * pm.nearbuf;                            push!(out, "chunk $c: inverse FFT" => Array(pm.nearbuf))
        for (j, iz) in enumerate(zr)
            Δt .+= conj.(E.efield_point_source.(pm.gridx, reshape(pm.gridx, 1, Nuc), pm.zc[iz], pm.kinc[iF])) .*
                   view(pm.nearbuf, 1:Nuc, 1:Nuc, j)
        end
        push!(out, "chunk $c: Δt after depth sum" => Array(Δt))
    end
    ds = E._clenshaw!(pm, pm.x0, view(pm.dcoefs, :, iF));    push!(out, "ds (Clenshaw, derivative)" => Array(ds))
    Δg = similar(pm.x0); fill!(Δg, 0)
    Δg .+= real.(conj.(ds) .* Δt);                           push!(out, "Δg contribution" => Array(Δg))
    # and the library function itself
    zc = E._to_device(pm, reshape(pm.zc, 1, 1, pm.nZ))
    Δg2 = similar(pm.x0); fill!(Δg2, 0)
    E._add_Δgeoms_freq!(Δg2, pm, ΔPSF, iF, zc);             push!(out, "_add_Δgeoms_freq! (library)" => Array(Δg2))
    out
end

n_bad = 0
for iF in fidx
    ref = steps(pm_c, ΔPSF[pm_c], iF)
    for r in 1:repeats
        got = steps(pm_g, ΔPSF[pm_g], iF)
        first_bad = ""
        for ((name, A), (_, B)) in zip(got, ref)
            d = reldiff(A, B)
            nonfinite = count(!isfinite, A)
            ok = d < 1e-9 && nonfinite == 0
            if !ok && isempty(first_bad)
                first_bad = name
            end
            @printf("[%s] iF = %d, repeat %d: %-32s GPU vs CPU rel. diff %.3g, #nonfinite %d %s\n",
                    model, iF, r, name, d, nonfinite, ok ? "OK" : "BAD")
        end
        isempty(first_bad) || (global n_bad += 1)
        @printf("[%s] iF = %d, repeat %d: %s\n", model, iF, r, isempty(first_bad) ? "all steps OK" : "FIRST BAD STEP: $first_bad")
        flush(stdout)
    end
end
println("[$model] SUMMARY: ", n_bad == 0 ? "all steps match the CPU in every repeat" : "$n_bad repeat(s) with a bad step")
