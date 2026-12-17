# GPU PSF computation and the outer geoms gradient (the remaining CPU-side work of an outer
# iteration after src/gpu.jl moved the inner loop onto the GPU -- ~16 s + ~41 s on 40 CPU threads,
# job 6393024). Both are rewritten here as batched elementwise ops + cuFFTs, with a hand-derived
# adjoint replacing Zygote (which can't run on the GPU and was the 41 s).
#
# Forward, per frequency f (batched over the nZ PSF depths), exactly as get_PSF_at_freq_and_z /
# get_fftPSF (forward.jl):
#   t_f    = s_f(geoms)                      surrogate transmission (Chebyshev series, Clenshaw)
#   near   = inc_{f,z} ⊙ t_f                 inc = point-source field (incident_field)
#   far    = crop(ifft(K_f ⊙ fft(pad(near))))   n2f convolution (convolve: pad top-left, crop
#                                             bottom-right binN*psfN square)
#   PSF    = c_f · binsum_{binN x binN}(|far|²),  c_f = unit_cell_length · PSF_scale / freq
#   fftPSF = fft(PSF)                        written straight into the GPUImager's fftK
#
# Adjoint (Zygote's convention: a complex cotangent is ∂Φ/∂Re + i ∂Φ/∂Im), for the real scalar
# Φ = Λ_dot_dFdo(geoms) (backward.jl):
#   ΔPSF_k  : see gpu_Λ_dot_dFdo_and_ΔPSFs below
#   Δ|far|² = c_f · repeat(ΔPSF, binN x binN)
#   Δfar    = 2 far ⊙ Δ|far|²
#   Δnear   = pad'(ifft(conj(K_f) ⊙ fft(crop'(Δfar))))       adjoint of the n2f convolution
#   Δt_f    = Σ_z conj(inc_{f,z}) ⊙ Δnear_z
#   Δgeoms  = Σ_f Re(conj(s_f'(geoms)) ⊙ Δt_f)               FastChebInterp's own rrule
#
# Generic over the array type like src/gpu.jl (device = CuArray, or Array to check the math on a
# machine without a GPU). Requires sampleN == 1 (production value).

# Chebyshev coefficients of d/dx Σ a_k T_k(x) (x in [-1, 1]); standard recurrence
# d_{k-1} = d_{k+1} + 2k a_k, d_0 halved.
function _cheb_derivative_coefs(a::AbstractVector)
    n = length(a)
    n == 1 && return zero(a)
    d = zeros(eltype(a), n + 1)
    for k in n-1:-1:1
        d[k] = d[k + 2] + 2k * a[k + 1]
    end
    d[1] /= 2
    d[1:n-1]
end

mutable struct GPUPSFModel{TR2, TC2, TC3, TC4, TR1, P1, P2}
    nF::Int
    nZ::Int
    Nuc::Int                   # num_unit_cells (near-field side)
    Nn2f::Int                  # n2f FFT size
    Nfar::Int                  # binN * psfN
    binN::Int
    psfN::Int
    lb::Float64                # surrogate width domain
    ub::Float64
    coefs::Matrix{ComplexF64}  # (pillar_width_order+1) x nF, on the host (scalars per Clenshaw step)
    dcoefs::Matrix{ComplexF64} # derivative coefficients, already scaled by 2/(ub - lb)
    kinc::Vector{Float64}      # incident wavenumber n_substrate * 2π f, per freq
    zc::Vector{Float64}        # PSF_zcoords
    psf_factor::Vector{Float64}  # unit_cell_length / sampleN * PSF_scale / freq, per freq
    psf_factor_unit::Vector{Float64}  # the same at PSF_scale = 1 (see gpu_set_PSF_scale!)
    gridx::TR1                 # Nuc unit-cell centre coordinates (column)
    Kn2f::TC3                  # Nn2f x Nn2f x nF n2f kernels (already FFT'd)
    zchunk::Int                # depths per batched n2f FFT (nearbuf's third dimension)
    nearbuf::TC3               # Nn2f x Nn2f x zchunk work buffer
    far::TC4                   # Nfar x Nfar x nZ x nF far fields of the last forward pass
    x0::TR2                    # geoms mapped to [-1, 1] (last forward pass)
    cbuf::NTuple{3, TC2}       # Nuc x Nuc Clenshaw work buffers
    plan_fwd::P1
    plan_inv::P2
end

"""
    gpu_n2f_kernels(freqs, php, imghp) -> Vector{Matrix{ComplexF64}}

The n2f kernels for the GPU path (the same values as get_n2f_kernels, CPU), computed so that they
are bitwise identical in every process, whatever the thread count: each kernel is one FFT with a
single-threaded FFTW.ESTIMATE plan, after FFTW.forget_wisdom(). get_fft_plans' FFTW.MEASURE plans
time candidate algorithms in each process and run on all FFTW threads, so their kernels differed
by ~1e-15 from process to process, and weakly regularized reconstructions amplified that into the
tuning's run-to-run variation (~0.5% in L near the tuned point; diagnose_tuning_determinism.jl,
job 6523912). Frequencies still run in parallel on the Julia threads, each on its own copy of the
same plan. Reproducible across processes on the same CPU model with the same FFTW build (the
algorithm FFTW.ESTIMATE picks can depend on the CPU's SIMD instructions). One-time setup cost only:
iterations use the kernels on the GPU (cuFFT). Restores FFTW's thread count; forgetting the wisdom
only makes later FFTW.MEASURE plans in this process re-time.
"""
function gpu_n2f_kernels(freqs, php::PhysicsHyperParams, imghp::ImagingHyperParams)
    n2f_size = get_n2f_size(php, imghp)
    nplans = clamp(Threads.nthreads(), 1, length(freqs))
    nthreads_fftw = FFTW.get_num_threads()
    FFTW.forget_wisdom()          # no timed (MEASURE) choices from earlier in this process
    FFTW.set_num_threads(1)
    plans = try
        # made serially (FFTW planning isn't thread-safe), executed in parallel below
        [plan_fft(zeros(ComplexF64, n2f_size, n2f_size); flags = FFTW.ESTIMATE) for _ in 1:nplans]
    finally
        FFTW.set_num_threads(nthreads_fftw)
    end
    n2f_kernels = Vector{Matrix{ComplexF64}}(undef, length(freqs))
    foreach_chunk(length(freqs), nplans) do iF, c
        n2f_kernels[iF] = get_n2f_kernel(freqs[iF], plans[c], php, imghp)
    end
    n2f_kernels
end

# n2f_kernels: from gpu_n2f_kernels (CPU, reproducible), uploaded once. surrogates: load_surrogate_models(php).
# zchunk: how many PSF depths go through one batched Nn2f x Nn2f FFT. The work buffer is
# Nn2f^2 * zchunk complex values (~0.1 GB per depth at production size), so this bounds GPU memory
# independently of PSF_zlen; results don't depend on it. A final partial chunk just leaves its
# unused slices zero.
# zcoords: the PSF depths to model (default: all of imghp's PSF_zcoords). A subset -- e.g. one depth,
# with one-element surrogates/n2f_kernels/freqs for one frequency -- gives a model for just those
# (freq, z) pairs, as design_monochromatic_lens_gpu uses; such a model is used with
# gpu_far_fields! / gpu_PSFs / gpu_Δgeoms_from_ΔPSF, not with a GPUImager.
function gpu_psf_model(surrogates, n2f_kernels, freqs, php::PhysicsHyperParams, imghp::ImagingHyperParams, PSF_scale;
                       device = CuArray, zchunk = 9, zcoords = get_PSF_zcoords(imghp))
    @assert imghp.sampleN == 1 "gpu_psf_model assumes sampleN == 1"
    nF, nZ = length(freqs), length(zcoords)
    Nuc = php.num_unit_cells
    Nn2f = get_n2f_size(php, imghp)
    psfN = imghp.objN + imghp.imgN
    Nfar = imghp.binN * psfN
    @assert Nn2f == Nuc + Nfar
    lb, ub = surrogates[1].lb[1], surrogates[1].ub[1]
    @assert all(s -> s.lb[1] == lb && s.ub[1] == ub, surrogates)
    coefs = reduce(hcat, [collect(ComplexF64, s.coefs) for s in surrogates])
    dcoefs = reduce(hcat, [_cheb_derivative_coefs(collect(ComplexF64, s.coefs)) .* (2 / (ub - lb)) for s in surrogates])

    get_substrate_ϵ = get_permittivity_function(php.substrate_material)
    kinc = [2π * f * real(√(get_substrate_ϵ(convert_freq_unitless_to_λ_µm(f, php)))) for f in freqs]
    grid = collect(range(-Nuc / 2 + 0.5, Nuc / 2 - 0.5, length = Nuc) .* php.unit_cell_length)

    Kn2f_host = Array{ComplexF64}(undef, Nn2f, Nn2f, nF)
    for iF in 1:nF
        Kn2f_host[:, :, iF] .= n2f_kernels[iF]
    end
    zchunk = clamp(zchunk, 1, nZ)
    nearbuf = device(zeros(ComplexF64, Nn2f, Nn2f, zchunk))
    psf_factor_unit = [php.unit_cell_length / imghp.sampleN / f for f in freqs]
    GPUPSFModel(nF, nZ, Nuc, Nn2f, Nfar, imghp.binN, psfN, lb, ub, coefs, dcoefs, kinc,
        collect(Float64, zcoords),
        [php.unit_cell_length / imghp.sampleN * PSF_scale / f for f in freqs], psf_factor_unit,
        device(grid), device(Kn2f_host), zchunk, nearbuf,
        device(zeros(ComplexF64, Nfar, Nfar, nZ, nF)),
        device(zeros(Nuc, Nuc)),
        (device(zeros(ComplexF64, Nuc, Nuc)), device(zeros(ComplexF64, Nuc, Nuc)), device(zeros(ComplexF64, Nuc, Nuc))),
        plan_fft!(nearbuf, (1, 2)), plan_ifft!(nearbuf, (1, 2)))
end

# Σ_k c[k] T_{k-1}(x) by the same Clenshaw recurrence (and order) as FastChebInterp.evaluate,
# vectorized over the array x; result written into (and returned as) one of pm.cbuf.
function _clenshaw!(pm::GPUPSFModel, x, c::AbstractVector)
    n = length(c)
    bk, bk1, tmp = pm.cbuf
    if n == 1
        bk .= c[1]
        return bk
    elseif n == 2
        bk .= muladd.(x, c[2], c[1])
        return bk
    end
    bk .= muladd.(2 .* x, c[n], c[n-1])
    bk1 .= c[n]
    for j in n-3:-1:1
        tmp .= muladd.(2 .* x, bk, c[j+1]) .- bk1
        bk, bk1, tmp = tmp, bk, bk1
    end
    tmp .= muladd.(x, bk, c[1]) .- bk1
    tmp
end

_zchunks(pm::GPUPSFModel) = (z0:min(z0 + pm.zchunk - 1, pm.nZ) for z0 in 1:pm.zchunk:pm.nZ)

# Changes the PSF_scale used by subsequent gpu_compute_fftPSFs! calls (PSFs are exactly linear in it).
gpu_set_PSF_scale!(pm::GPUPSFModel, PSF_scale) = (pm.psf_factor .= pm.psf_factor_unit .* PSF_scale; pm)

# host array -> an array of the model's device type (CuArray or Array), without needing a GPUImager
_to_device(pm::GPUPSFModel, A::AbstractArray{T}) where {T} = copyto!(similar(pm.x0, T, size(A)), A)

# Forward pass up to the far fields: fills pm.far (every modelled (freq, z) pair) and pm.x0 (mapped
# geoms) for geoms. The PSFs then follow from gpu_PSFs(pm); the adjoint from gpu_Δgeoms_from_ΔPSF.
function gpu_far_fields!(pm::GPUPSFModel, geoms)
    Nuc, Nfar, nZ, nF = pm.Nuc, pm.Nfar, pm.nZ, pm.nF
    zc = _to_device(pm, reshape(pm.zc, 1, 1, nZ))
    pm.x0 .= (_to_device(pm, geoms) .- pm.lb) .* 2 ./ (pm.ub - pm.lb) .- 1
    for iF in 1:nF
        t = _clenshaw!(pm, pm.x0, view(pm.coefs, :, iF))
        for zr in _zchunks(pm)
            m = length(zr)
            fill!(pm.nearbuf, 0)
            view(pm.nearbuf, 1:Nuc, 1:Nuc, 1:m) .=
                efield_point_source.(pm.gridx, reshape(pm.gridx, 1, Nuc), view(zc, :, :, zr), pm.kinc[iF]) .* t
            pm.plan_fwd * pm.nearbuf
            pm.nearbuf .*= view(pm.Kn2f, :, :, iF)
            pm.plan_inv * pm.nearbuf
            view(pm.far, :, :, zr, iF) .= view(pm.nearbuf, Nuc+1:Nuc+Nfar, Nuc+1:Nuc+Nfar, 1:m)
        end
    end
    pm
end

# Computes every fftPSF for geoms on the device and writes them into gim.fftK (same layout as
# gpu_update_fftPSFs!). Also keeps the far fields (pm.far) and mapped geoms (pm.x0) for the adjoint.
function gpu_compute_fftPSFs!(pm::GPUPSFModel, gim::GPUImager, geoms)
    nZ, nF, b, psfN = pm.nZ, pm.nF, pm.binN, pm.psfN
    @assert psfN == gim.P
    gpu_far_fields!(pm, geoms)
    for iF in 1:nF
        farF = view(pm.far, :, :, :, iF)
        binned = sum(reshape(abs2.(farF), b, psfN, b, psfN, nZ); dims = (1, 3))
        view(gim.padbuf, :, :, iF:nF:nF*nZ) .= pm.psf_factor[iF] .* reshape(binned, psfN, psfN, nZ)
    end
    gim.plan_batch_fwd * gim.padbuf
    copyto!(gim.fftK, gim.padbuf)
    gim
end

# Real-space PSFs (psfN x psfN x nPairs, pair order k = iF + (iZ-1)*nF) from the last forward pass,
# e.g. for plotting / validation.
function gpu_PSFs(pm::GPUPSFModel)
    b, psfN = pm.binN, pm.psfN
    out = similar(pm.far, Float64, psfN, psfN, pm.nF * pm.nZ)
    for iF in 1:pm.nF
        binned = sum(reshape(abs2.(view(pm.far, :, :, :, iF)), b, psfN, b, psfN, pm.nZ); dims = (1, 3))
        view(out, :, :, iF:pm.nF:pm.nF*pm.nZ) .= pm.psf_factor[iF] .* reshape(binned, psfN, psfN, pm.nZ)
    end
    out
end

# gpu_PSFs as a host nF x nZ Matrix of psfN x psfN matrices -- the layout gather_PSFs_distributed /
# get_PSFs return and plot_PSFs_grid expects.
function gpu_PSFs_grid(pm::GPUPSFModel)
    P = Array(gpu_PSFs(pm))
    [P[:, :, iF + (iZ - 1) * pm.nF] for iF in 1:pm.nF, iZ in 1:pm.nZ]
end

# Δgeoms (Nuc x Nuc, host Matrix) from ΔPSF (psfN x psfN x nPairs, real, device) = ∂Φ/∂PSF,
# at the geoms of the last gpu_compute_fftPSFs! call.
gpu_Δgeoms(pm::GPUPSFModel, gim::GPUImager, ΔPSF) = gpu_Δgeoms_from_ΔPSF(pm, ΔPSF)

# The same, for any model (no GPUImager needed): at the geoms of the last gpu_far_fields! /
# gpu_compute_fftPSFs! call.
function gpu_Δgeoms_from_ΔPSF(pm::GPUPSFModel, ΔPSF)
    zc = _to_device(pm, reshape(pm.zc, 1, 1, pm.nZ))
    Δg = similar(pm.x0)
    fill!(Δg, 0)
    for iF in 1:pm.nF
        _add_Δgeoms_freq!(Δg, pm, ΔPSF, iF, zc)
    end
    Array(Δg)
end

# The same adjoint, but each frequency's contribution kept separate: returns a host
# Nuc x Nuc x nF array whose [:, :, iF] is frequency iF's share of gpu_Δgeoms_from_ΔPSF (which is
# their sum). For objectives with one term per frequency whose gradients are needed individually,
# e.g. the per-frequency constraints of design_achromatic_lens_gpu. Same cost as
# gpu_Δgeoms_from_ΔPSF.
function gpu_Δgeoms_per_freq(pm::GPUPSFModel, ΔPSF)
    zc = _to_device(pm, reshape(pm.zc, 1, 1, pm.nZ))
    out = Array{Float64}(undef, pm.Nuc, pm.Nuc, pm.nF)
    Δg = similar(pm.x0)
    for iF in 1:pm.nF
        fill!(Δg, 0)
        _add_Δgeoms_freq!(Δg, pm, ΔPSF, iF, zc)
        out[:, :, iF] .= Array(Δg)
    end
    out
end

# Adds frequency iF's term of the adjoint (all its depths) into the device array Δg.
function _add_Δgeoms_freq!(Δg, pm::GPUPSFModel, ΔPSF, iF, zc)
    Nuc, Nfar, nZ, nF, b, psfN = pm.Nuc, pm.Nfar, pm.nZ, pm.nF, pm.binN, pm.psfN
    ΔP = reshape(ΔPSF[:, :, iF:nF:nF*nZ], 1, psfN, 1, psfN, nZ)   # copy: contiguous for reshape
    farF = reshape(view(pm.far, :, :, :, iF), b, psfN, b, psfN, nZ)
    # Δfar = 2 far ⊙ c_f repeat(ΔPSF), all depths at once
    Δfar = reshape((2 * pm.psf_factor[iF]) .* farF .* ΔP, Nfar, Nfar, nZ)
    Δt = similar(pm.cbuf[1]); fill!(Δt, 0)
    for zr in _zchunks(pm)
        m = length(zr)
        # crop'(Δfar): into the crop region, rest of the buffer zero
        fill!(pm.nearbuf, 0)
        view(pm.nearbuf, Nuc+1:Nuc+Nfar, Nuc+1:Nuc+Nfar, 1:m) .= view(Δfar, :, :, zr)
        pm.plan_fwd * pm.nearbuf
        pm.nearbuf .*= conj.(view(pm.Kn2f, :, :, iF))
        pm.plan_inv * pm.nearbuf
        # one depth at a time (equivalent to the earlier sum(...; dims = 3) form). The garbage gradients
        # (~1e20-1e80) seen while writing this came from a faulty V100 on d-14-2-1 (GPU 0; node check
        # job 6493119), not from either form -- that node is excluded in the GPU job scripts.
        for (j, iz) in enumerate(zr)
            Δt .+= conj.(efield_point_source.(pm.gridx, reshape(pm.gridx, 1, Nuc), pm.zc[iz], pm.kinc[iF])) .*
                   view(pm.nearbuf, 1:Nuc, 1:Nuc, j)
        end
    end
    ds = _clenshaw!(pm, pm.x0, view(pm.dcoefs, :, iF))
    Δg .+= real.(conj.(ds) .* Δt)
    Δg
end

# Adjoint-side of the outer gradient on the device: returns Φ = Λ_dot_dFdo(...) (backward.jl) and
# ΔPSF = ∂Φ/∂PSF_k for every pair (real psfN x psfN x nPairs), using gim.fftK as the current
# fftPSFs. With S = forward_op(X_Λ), X_Λ = w (Λ_T C dB + Λ_z B dC) (term1 + term2 of
# Λ_dot_dFdo combined), Φ = -2 ⟨noisy(K) - image_opt(K), S(K)⟩ depends on the kernels three ways,
# and each image = Σ_k crop(PSF_k ⊛ pad X_k) gives ∂⟨a, image⟩/∂PSF_k = Re ifft(fft(crop'(a)) ⊙
# conj(fft(pad X_k))):
#   through S:        a = image_diff,      X = X_Λ
#   through noisy:    a = J_noiseᵀ S,      X = X_true = w B(T) C(z)
#   through image_opt a = -S,              X = X_opt
function gpu_Λ_dot_dFdo_and_ΔPSFs(gim::GPUImager, Λ, object, object_opt, noise, noise_type::AbstractNoiseType, imghp)
    objN, P, n = gim.objN, gim.P, gim.objN^2
    idx = get_free_and_active_indices(object_opt, imghp)
    free_T, free_z = idx.free_T, idx.free_z
    ΛT_full = zeros(n); ΛT_full[free_T] .= Λ[1:length(free_T)]
    Λz_full = zeros(n); Λz_full[free_z] .= Λ[length(free_T)+1:end]
    ΛT = gim.device(reshape(ΛT_full, objN, objN))
    Λz = gim.device(reshape(Λz_full, objN, objN))

    Topt, zopt = gim.device(object_opt.Tmap), gim.device(object_opt.zmap)
    Ttru, ztru = gim.device(object.Tmap), gim.device(object.zmap)
    B, C = gpu_B(gim, Topt), gpu_C(gim, zopt)
    X_Λ = gim.w4 .* (ΛT .* C .* gpu_dB(gim, Topt) .+ Λz .* B .* gpu_dC(gim, zopt))
    X_opt = gim.w4 .* B .* C
    X_true = gim.w4 .* gpu_B(gim, Ttru) .* gpu_C(gim, ztru)

    image_true = gpu_forward_op(gim, X_true)
    noisy = gim.device(apply_noise(noise_type, Array(image_true), noise))
    image_opt = gpu_forward_op(gim, X_opt)
    image_diff = noisy .- image_opt
    S = gpu_forward_op(gim, X_Λ)
    Φ = -2 * sum(image_diff .* S)

    a_noisy = _noise_adjoint(noise_type, S, gim.device(noise))
    nP = gim.nF * gim.nZ
    acc = similar(gim.padbuf); fill!(acc, 0)
    for (a, X, sgn) in ((image_diff, X_Λ, 1.0), (a_noisy, X_true, 1.0), (S, X_opt, -1.0))
        # fft(crop'(a))
        fill!(gim.accbuf, 0)
        view(gim.accbuf, objN+1:P, objN+1:P) .= a
        gim.plan_single_fwd * gim.accbuf
        # fft(pad X_k), all k
        fill!(gim.padbuf, 0)
        view(gim.padbuf, 1:objN, 1:objN, :) .= reshape(X, objN, objN, nP)
        gim.plan_batch_fwd * gim.padbuf
        acc .+= sgn .* reshape(gim.accbuf, P, P, 1) .* conj.(gim.padbuf)
    end
    copyto!(gim.padbuf, acc)
    gim.plan_batch_inv * gim.padbuf
    ΔPSF = -2 .* real.(gim.padbuf)
    (Φ, ΔPSF)
end

# Jᵀ S for the noise model's dependence of the noisy image on the clean image
_noise_adjoint(::FixedNoise, S, noise) = S
_noise_adjoint(nt::RelativeNoise, S, noise) = S .+ (nt.noise_scale * sum(noise .* S) / length(S))

# GPU analogue of outer_gradient (backward.jl): [vec(∇geoms); dL/dα; dL/dβ], at the geoms of the
# last gpu_compute_fftPSFs!(pm, gim, geoms) call.
function gpu_outer_gradient(pm::GPUPSFModel, gim::GPUImager, Λ, object, object_opt, noise, noise_type::AbstractNoiseType, rechp, imghp)
    _, ΔPSF = gpu_Λ_dot_dFdo_and_ΔPSFs(gim, Λ, object, object_opt, noise, noise_type, imghp)
    ∇geoms = gpu_Δgeoms(pm, gim, ΔPSF)
    dL_dα, dL_dβ = regularization_weight_gradient(Λ, object_opt, rechp, imghp)
    [vec(∇geoms); dL_dα; dL_dβ]
end

# GPUPSFModel backend for gpu_outer_iteration (src/gpu.jl)
_psf_forward!(pm::GPUPSFModel, gim::GPUImager, geoms, php, imghp, PSF_scale) = (gpu_compute_fftPSFs!(pm, gim, geoms); nothing)
_psf_outer_gradient(pm::GPUPSFModel, _, gim::GPUImager, Λ, object, object_opt, geoms, noise, jhp::JobHyperParams, PSF_scale) =
    gpu_outer_gradient(pm, gim, Λ, object, object_opt, noise, jhp.imghp.noise_type, jhp.rechp, jhp.imghp)
