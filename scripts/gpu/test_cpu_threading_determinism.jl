using End2EndThermalImg
using CUDA
using LinearAlgebra
using Printf
using Random
using Base.Threads
const E = End2EndThermalImg

# Is the CPU PSF / outer-gradient code deterministic? Three production runs at identical parameters
# and starting geoms chose PSF_scale = 2.235e10, 2.049e10, 2.170e10 from the same reference object.
# Suspect: the @threads loops index per-thread FFTW plans (and per-thread gradient accumulators) by
# threadid() captured at the top of each iteration, but with Julia's default :dynamic scheduling a
# task can migrate to another thread after any yield, so two tasks can end up using the same plan /
# accumulator concurrently.
#
# Reference: the GPU PSFs (src/gpu_psf.jl, no threads) at the same geoms. Then, in this process:
#   A. get_fftPSFs (as in production) called N times, the first one including compilation
#   B. an instrumented copy of the same loop recording threadid() at the start and end of each pair
#   C. the same loop with @threads :static (tasks pinned to threads, so threadid() is stable)
#   D. the outer-gradient accumulation pattern (get_fftPSFs_from_precomputed's rrule pullback,
#      backward.jl) vs the GPU gradient, a few times
# Run several times in fresh processes (cluster_scripts/run_test_cpu_threading_determinism.sh).

println("threads = ", nthreads(), "   threadpools: default = ", nthreads(:default), " interactive = ", nthreads(:interactive))
println("FFTW threads = ", E.FFTW.get_num_threads())
params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_1-2m.jl"))
include(params_file)
n_repeats = parse(Int, get(ENV, "E2E_N_REPEATS", "4"))
relerr(a, b) = norm(a .- b) / norm(b)

freqs = E.get_freq_chebpoints(php); weights = E.get_clenshaw_curtis_quadrature_weights(php)
PSF_zcoords = E.get_PSF_zcoords(imghp)
surrogates = E.load_surrogate_models(php)
plans_n2f, plans_PSF = E.get_fft_plans(php, imghp)
n2f_kernels_serial = [E.get_n2f_kernel(f, plans_n2f[1], php, imghp) for f in freqs]   # serial reference
n2f_kernels = E.get_n2f_kernels(freqs, plans_n2f, php, imghp)                          # threaded (production)
@printf("n2f_kernels threaded vs serial: max rel diff = %.3e\n", maximum(relerr(n2f_kernels[i], n2f_kernels_serial[i]) for i in eachindex(freqs)))
incidents = E.get_incident_fields(freqs, PSF_zcoords, php)
geoms = E.initialize_geoms(php, opthp; imghp = imghp)
PSF_scale = 1.0
nF, nZ = length(freqs), length(PSF_zcoords)

# GPU reference (built from the SERIAL n2f kernels)
pm = E.gpu_psf_model(surrogates, n2f_kernels_serial, freqs, php, imghp, PSF_scale)
gim = E.gpu_imager([zeros(ComplexF64, imghp.objN + imghp.imgN, imghp.objN + imghp.imgN) for _ in freqs, _ in 1:nZ], weights, freqs, php, imghp)
E.gpu_compute_fftPSFs!(pm, gim, geoms)
fftK_ref = Array(gim.fftK)
ref(iF, iZ) = view(fftK_ref, :, :, iF + (iZ - 1) * nF)

function report(label, fftPSFs)
    errs = [relerr(fftPSFs[iF, iZ], ref(iF, iZ)) for iF in 1:nF, iZ in 1:nZ]
    bad = findall(>(1e-10), errs)
    @printf("  %-40s max pair rel diff = %.3e   pairs wrong (>1e-10): %d / %d\n", label, maximum(errs), length(bad), length(errs))
    isempty(bad) || println("     wrong pairs (iF, iZ): ", Tuple.(bad[1:min(end, 12)]), length(bad) > 12 ? " ..." : "")
    flush(stdout)
    errs
end

# B. instrumented copy of get_fftPSFs's loop
function get_fftPSFs_instrumented(freqs, incidents, surrogates, geoms, n2f_kernels, plans_n2f, plans_PSF, php, imghp, PSF_scale)
    nF, nZ = length(freqs), imghp.PSF_zlen
    fftPSFs = Matrix{Matrix{ComplexF64}}(undef, nF, nZ)
    inds = CartesianIndices((1:nF, 1:nZ))
    tid_start = zeros(Int, nF, nZ); tid_end = zeros(Int, nF, nZ)
    @threads for idx in eachindex(inds)
        tid = threadid()
        iF, iZ = Tuple(inds[idx])
        tid_start[iF, iZ] = tid
        fftPSFs[iF, iZ] = E.get_fftPSF(E.get_PSF_at_freq_and_z(freqs[iF], incidents[iF, iZ], surrogates[iF], geoms,
                                       n2f_kernels[iF], plans_n2f[tid], php, imghp, PSF_scale), plans_PSF[tid])
        tid_end[iF, iZ] = threadid()
    end
    fftPSFs, tid_start, tid_end
end

# C. same loop, :static scheduling
function get_fftPSFs_static(freqs, incidents, surrogates, geoms, n2f_kernels, plans_n2f, plans_PSF, php, imghp, PSF_scale)
    nF, nZ = length(freqs), imghp.PSF_zlen
    fftPSFs = Matrix{Matrix{ComplexF64}}(undef, nF, nZ)
    inds = CartesianIndices((1:nF, 1:nZ))
    @threads :static for idx in eachindex(inds)
        tid = threadid()
        iF, iZ = Tuple(inds[idx])
        fftPSFs[iF, iZ] = E.get_fftPSF(E.get_PSF_at_freq_and_z(freqs[iF], incidents[iF, iZ], surrogates[iF], geoms,
                                       n2f_kernels[iF], plans_n2f[tid], php, imghp, PSF_scale), plans_PSF[tid])
    end
    fftPSFs
end

println("\n=== A. get_fftPSFs (production code, threaded n2f kernels), $n_repeats calls ===")
for r in 1:n_repeats
    t = @elapsed f = E.get_fftPSFs(freqs, incidents, surrogates, geoms, n2f_kernels, plans_n2f, plans_PSF, php, imghp, PSF_scale)
    report("call $r ($(round(t, digits = 1)) s)", f)
end
println("\n=== A'. get_fftPSFs with SERIAL n2f kernels, $n_repeats calls ===")
for r in 1:n_repeats
    report("call $r", E.get_fftPSFs(freqs, incidents, surrogates, geoms, n2f_kernels_serial, plans_n2f, plans_PSF, php, imghp, PSF_scale))
end

println("\n=== B. instrumented loop (threadid at start vs end of each pair), $n_repeats calls ===")
for r in 1:n_repeats
    f, ts, te = get_fftPSFs_instrumented(freqs, incidents, surrogates, geoms, n2f_kernels_serial, plans_n2f, plans_PSF, php, imghp, PSF_scale)
    errs = report("call $r", f)
    migrated = findall(ts .!= te)
    # pairs whose (start) thread id is shared with another pair that was in flight on another thread
    println("     pairs that migrated threads mid-iteration: ", length(migrated),
            "   wrong pairs among migrated: ", count(i -> errs[i] > 1e-10, migrated))
end

println("\n=== C. @threads :static, $n_repeats calls ===")
for r in 1:n_repeats
    report("call $r", get_fftPSFs_static(freqs, incidents, surrogates, geoms, n2f_kernels_serial, plans_n2f, plans_PSF, php, imghp, PSF_scale))
end

# D. outer-gradient accumulation (production get_fftPSFs_from_precomputed rrule) vs GPU, at a random
# cotangent ΔfftPSFs -- uses GPU-computed (deterministic) fftPSFs as the precomputed input.
println("\n=== D. get_fftPSFs_from_precomputed pullback (Δgeoms_per_thread[threadid()] .+= ...) vs GPU ===")
Random.seed!(3)
ΔPSF_real = randn(gim.P, gim.P, nF * nZ)                     # a real cotangent w.r.t. the real PSFs
# the matching cotangent w.r.t. fftPSF: ΔK with real(bfft(ΔK)) = ΔPSF, e.g. ΔK = fft(ΔPSF) / P^2
ΔfftPSFs = [E.FFTW.fft(ΔPSF_real[:, :, iF + (iZ - 1) * nF]) ./ gim.P^2 for iF in 1:nF, iZ in 1:nZ]
g_gpu = E.gpu_Δgeoms(pm, gim, CuArray(ΔPSF_real))
fftPSFs_gpu = [Array(ref(iF, iZ)) for iF in 1:nF, iZ in 1:nZ]
for r in 1:n_repeats
    _, pb = E.ChainRulesCore.rrule(E.get_fftPSFs_from_precomputed, geoms, fftPSFs_gpu, freqs, incidents, surrogates,
                                   n2f_kernels_serial, plans_n2f, plans_PSF, php, imghp, PSF_scale)
    t = @elapsed g_cpu = pb(ΔfftPSFs)[2]
    @printf("  call %d (%.1f s): Δgeoms rel diff vs GPU = %.3e\n", r, t, relerr(g_cpu, g_gpu))
    flush(stdout)
end
println("\nDone.")
