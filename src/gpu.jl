# Single-GPU implementation of the inner reconstruction loop's hot paths: image formation, the
# reconstruction objective + its (T, z) gradient, and the reconstruction Hessian-vector product.
#
# Why: profiling (scripts/time_outer_iteration.jl, job 6371348) showed ~96% of each outer
# iteration in two loops of many tiny operations -- the inner LD_LBFGS reconstruction (one
# objective+gradient per iteration, ~0.7 s each via Zygote + the distributed pmap) and the minres!
# adjoint solve (one Hessian-vector product per iteration, ~0.5 s each, 2048 iterations). Each of
# those evaluations is only a few hundred small (objN+imgN)^2 FFT convolutions -- milliseconds of
# arithmetic -- so the cost is overhead (cross-node message passing, Zygote), not FLOPs. All fftPSFs
# fit comfortably in one GPU's memory, so here they stay resident on the GPU and every evaluation is
# a single batched cuFFT call over all (freq, z) pairs, with no inter-process communication.
#
# Exactly the same math as the CPU code (forward.jl / backward.jl), restructured for batching:
#   - Forward operator (convolve_with_fftPSF_at_freq_and_z summed over pairs): image =
#     real(crop(ifft(Σ_k fftPSF_k ⊙ fft(pad(X_k))))), where pad puts the objN x objN X_k in the
#     top-left of a P x P array (P = objN + imgN) and crop takes [objN+1:P, objN+1:P] -- matching
#     `convolve` (forward.jl). By linearity only ONE inverse FFT is needed for the whole sum.
#   - Adjoint operator: G_k = real(crop'(ifft(conj(fftPSF_k) ⊙ fft(crop'(r))))), the exact adjoint
#     of the forward map for real inputs. This is the complex conjugate of what
#     convolveT_with_fftPSF_at_freq_and_z computes (F(K ⊙ F⁻¹y) vs F⁻¹(conj(K) ⊙ Fy) -- equal up to
#     conjugation for real y), so their real parts agree. Only ONE forward FFT is needed for all k.
#   - Gradient: dL/dT = Σ_k w_F G_k ⊙ C_Z ⊙ dB_F/dT, dL/dz = Σ_k w_F G_k ⊙ B_F ⊙ dC_Z/dz with
#     G = adjoint(2(image - noisy_image)), plus the α/β regularization terms.
#   - Hessian-vector product (build_hessian_operator, backward.jl): the CPU version's four
#     Gauss-Newton sums term_TT_1/term_Tz_1/term_zT_1/term_zz_1 are, together, JᵀJv with
#     Jv = intermediate_TT + intermediate_Tz -- so here that's one forward + one adjoint pass per
#     call instead of two + four. The residual-curvature sums (sum_TT_2/sum_Tz_2/sum_zz_2) are
#     v-independent and precomputed once, exactly as on the CPU.
#   - Elementwise factors reuse the CPU code's own scalar functions (dB_dT, d2B_dT2, f_δ, dC_dz,
#     d2C_dz2), broadcast on the GPU, so there's no second copy of that math to drift.
#
# Everything stays in Float64 (V100s have full-rate FP64), so results are directly comparable to the
# CPU code; they agree to roundoff, not bit-for-bit (different FFT implementations/summation order).
#
# (freq, z) pair k is laid out as k = iF + (iZ - 1) * nF, i.e. a 4D objN x objN x nF x nZ array
# reshaped to objN x objN x (nF * nZ), column-major -- the same order as CartesianIndices((nF, nZ)).

using CUDA
using CUDA.CUFFT

# Array-type generic: `device` (default CuArray) converts host arrays to the device array type, so
# the identical code also runs on plain Arrays + FFTW (device = identity / Array) -- used to check
# the math against the CPU functions on a machine without a GPU.
mutable struct GPUImager{TC3 <: AbstractArray{ComplexF64, 3}, TC2 <: AbstractArray{ComplexF64, 2},
                         TR4 <: AbstractArray{Float64, 4}, D, PB1, PB2, PS1, PS2}
    fftK::TC3                           # P x P x nPairs, fftPSFs[iF, iZ] at k = iF + (iZ-1)*nF
    w4::TR4                             # 1 x 1 x nF x 1 quadrature weights
    freqs4::TR4                         # 1 x 1 x nF x 1 (unitless) frequencies
    zc4::TR4                            # 1 x 1 x 1 x nZ PSF_zcoords (scaled units)
    nF::Int
    nZ::Int
    objN::Int
    imgN::Int
    P::Int
    Δz::Float64
    smoothness_order::Float64
    wavcen::Float64
    padbuf::TC3                         # P x P x nPairs work buffer
    accbuf::TC2                         # P x P work buffer
    device::D                           # host array -> device array
    plan_batch_fwd::PB1                 # in-place batched FFT over dims (1, 2) of padbuf
    plan_batch_inv::PB2
    plan_single_fwd::PS1                # in-place FFT of accbuf
    plan_single_inv::PS2
end

# Builds the resident GPU state from a CPU-side fftPSFs matrix (Matrix{Matrix{ComplexF64}}, nF x nZ,
# e.g. from get_fftPSFs or gather_fftPSFs_distributed). Call gpu_update_fftPSFs! afterwards when
# geoms change, rather than rebuilding (keeps the buffers/plans).
function gpu_imager(fftPSFs, weights, freqs, php::PhysicsHyperParams, imghp::ImagingHyperParams; device = CuArray)
    nF, nZ = size(fftPSFs)
    @assert nF == length(freqs) == length(weights)
    @assert nZ == imghp.PSF_zlen
    P = imghp.objN + imghp.imgN
    @assert size(fftPSFs[1, 1]) == (P, P)

    fftK = device(zeros(ComplexF64, P, P, nF * nZ))
    padbuf = device(zeros(ComplexF64, P, P, nF * nZ))
    accbuf = device(zeros(ComplexF64, P, P))
    im = GPUImager(
        fftK,
        device(reshape(collect(Float64, weights), 1, 1, nF, 1)),
        device(reshape(collect(Float64, freqs), 1, 1, nF, 1)),
        device(reshape(collect(Float64, get_PSF_zcoords(imghp)), 1, 1, 1, nZ)),
        nF, nZ, imghp.objN, imghp.imgN, P,
        Float64(imghp.PSF_Δz), Float64(imghp.smoothness_order), Float64(php.wavcen),
        padbuf, accbuf, device,
        plan_fft!(padbuf, (1, 2)), plan_ifft!(padbuf, (1, 2)),
        plan_fft!(accbuf), plan_ifft!(accbuf))
    gpu_update_fftPSFs!(im, fftPSFs)
    im
end

# Uploads a new set of fftPSFs (same shape) into the resident GPU state -- once per outer iteration.
function gpu_update_fftPSFs!(im::GPUImager, fftPSFs)
    host = Array{ComplexF64}(undef, im.P, im.P, im.nF * im.nZ)
    for iZ in 1:im.nZ, iF in 1:im.nF
        host[:, :, iF + (iZ - 1) * im.nF] .= fftPSFs[iF, iZ]
    end
    copyto!(im.fftK, host)
    im
end

# --- elementwise factors (objN x objN x nF x 1 or objN x objN x 1 x nZ) ---

# Same expression (and evaluation order) as get_black_body_spectrum (forward.jl).
_blackbody(T, freq, wavcen) = (2 * freq^3) / (exp(h * (freq * c * 10^6 / wavcen) / (kB * T)) - 1)

# Same expression as get_discretized_δ_function (forward.jl), written out so it broadcasts on the
# GPU without capturing a closure. Evaluated at every PSF node, not just the two bracketing ones --
# identical to get_C_interp_3D, since this is exactly 0 for |d| >= Δz.
function _δ_Δz(d, smoothness_order, Δz)
    g(x) = f_δ(x, smoothness_order) / (f_δ(x, smoothness_order) + f_δ(1 - x, smoothness_order))
    -g(d / Δz) - g(-d / Δz) + 1
end

_T4(im::GPUImager, Tmap) = reshape(Tmap, im.objN, im.objN, 1, 1)
_z4(im::GPUImager, zmap) = reshape(zmap, im.objN, im.objN, 1, 1)

gpu_B(im::GPUImager, Tmap) = _blackbody.(_T4(im, Tmap), im.freqs4, im.wavcen)
gpu_dB(im::GPUImager, Tmap) = dB_dT.(_T4(im, Tmap), im.freqs4, im.wavcen)
gpu_d2B(im::GPUImager, Tmap) = d2B_dT2.(_T4(im, Tmap), im.freqs4, im.wavcen)
gpu_C(im::GPUImager, zmap) = _δ_Δz.(im.zc4 .- _z4(im, zmap), im.smoothness_order, im.Δz)
gpu_dC(im::GPUImager, zmap) = dC_dz.(_z4(im, zmap), im.zc4, im.smoothness_order, im.Δz)
gpu_d2C(im::GPUImager, zmap) = d2C_dz2.(_z4(im, zmap), im.zc4, im.smoothness_order, im.Δz)

# Σ over (freq, z) of an objN x objN x nF x nZ array -> objN x objN
_sum_pairs(A) = dropdims(sum(A; dims = (3, 4)); dims = (3, 4))

# --- the two batched operators ---

# X: real objN x objN x nF x nZ (the per-pair "spectrum", weights already applied).
# Returns the real imgN x imgN image Σ_k convolve(X_k, fftPSF_k).
function gpu_forward_op(im::GPUImager, X)
    objN, P = im.objN, im.P
    fill!(im.padbuf, 0)
    view(im.padbuf, 1:objN, 1:objN, :) .= reshape(X, objN, objN, im.nF * im.nZ)
    im.plan_batch_fwd * im.padbuf
    im.padbuf .*= im.fftK
    sum!(reshape(im.accbuf, P, P, 1), im.padbuf)
    im.plan_single_inv * im.accbuf
    real.(im.accbuf[objN+1:P, objN+1:P])
end

# r: real imgN x imgN. Returns the real objN x objN x nF x nZ array whose k-th slice is the adjoint
# of X_k -> convolve(X_k, fftPSF_k) applied to r (weights NOT applied).
function gpu_adjoint_op(im::GPUImager, r)
    objN, P = im.objN, im.P
    fill!(im.accbuf, 0)
    view(im.accbuf, objN+1:P, objN+1:P) .= r
    im.plan_single_fwd * im.accbuf
    im.padbuf .= conj.(im.fftK) .* reshape(im.accbuf, P, P, 1)
    im.plan_batch_inv * im.padbuf
    reshape(real.(im.padbuf[1:objN, 1:objN, :]), objN, objN, im.nF, im.nZ)
end

# --- image formation / objective / gradient ---

# object: (; Tmap, zmap), CPU or GPU matrices. Returns a CPU Matrix (same as make_image_from_3D).
function gpu_make_image(im::GPUImager, object)
    Tmap, zmap = im.device(object.Tmap), im.device(object.zmap)
    X = im.w4 .* gpu_B(im, Tmap) .* gpu_C(im, zmap)
    Array(gpu_forward_op(im, X))
end

gpu_make_noisy_image(im::GPUImager, object, noise, noise_type::AbstractNoiseType) =
    apply_noise(noise_type, gpu_make_image(im, object), noise)

# Value and (physical-unit) gradient of reconstruction_objective (forward.jl) w.r.t. the flattened
# object [Tmap[:]; zmap[:]], at object_flat (CPU vector). noisy_image_gpu: CuMatrix. Returns
# (value::Float64, grad::Vector{Float64}).
function gpu_objective_and_gradient(im::GPUImager, object_flat, noisy_image_gpu, α, β, T_background, z_middle)
    n = im.objN^2
    x = im.device(object_flat)
    Tmap = reshape(x[1:n], im.objN, im.objN)
    zmap = reshape(x[n+1:end], im.objN, im.objN)

    B = gpu_B(im, Tmap)
    C = gpu_C(im, zmap)
    image = gpu_forward_op(im, im.w4 .* B .* C)
    resid = image .- noisy_image_gpu
    value = sum(abs2, resid) + α * sum(abs2, Tmap .- T_background) + β * sum(abs2, zmap .- z_middle)

    WG = im.w4 .* gpu_adjoint_op(im, 2 .* resid)
    dT = _sum_pairs(WG .* C .* gpu_dB(im, Tmap)) .+ 2α .* (Tmap .- T_background)
    dz = _sum_pairs(WG .* B .* gpu_dC(im, zmap)) .+ 2β .* (zmap .- z_middle)
    (value, Array([vec(dT); vec(dz)]))
end

function gpu_objective(im::GPUImager, object_flat, noisy_image_gpu, α, β, T_background, z_middle)
    n = im.objN^2
    x = im.device(object_flat)
    Tmap = reshape(x[1:n], im.objN, im.objN)
    zmap = reshape(x[n+1:end], im.objN, im.objN)
    image = gpu_forward_op(im, im.w4 .* gpu_B(im, Tmap) .* gpu_C(im, zmap))
    sum(abs2, image .- noisy_image_gpu) + α * sum(abs2, Tmap .- T_background) + β * sum(abs2, zmap .- z_middle)
end

# --- reconstruction ---

# GPU analogue of reconstruct_Tmap_and_zmap_distributed (forward_distributed.jl): identical
# NLopt setup (same scaling, bounds, objective_scale handling, stopping criteria, return value),
# with the objective + gradient evaluated by gpu_objective_and_gradient instead of Zygote through
# the distributed image formation. LD_LBFGS itself stays on the CPU; each evaluation uploads one
# 2*objN^2 vector and downloads its gradient.
function gpu_reconstruct_Tmap_and_zmap(im::GPUImager, noisy_image, α, β, jhp::JobHyperParams;
    iteration_print = 50, verbose = false, objective_scale = 1.0, object_init = nothing)
    verbose && @info "Starting object reconstruction (GPU)"
    @unpack php, imghp, rechp = jhp
    @unpack T_background, z_middle, algorithm, maxeval, xtol_rel, ftol_rel, ftol_abs = rechp

    noisy_image_gpu = im.device(noisy_image)
    objective_history = Float64[]
    object_init = object_init === nothing ? initialize_object(imghp, rechp) : object_init
    object_init_flat = flatten_object(object_init)

    if objective_scale === :auto
        f0 = gpu_objective(im, object_init_flat, noisy_image_gpu, α, β, T_background, z_middle)
        if isfinite(f0) && f0 > 0
            objective_scale = 10 / f0
        else
            @warn "objective_scale = :auto: initial objective f0 = $f0 is not positive and finite; falling back to objective_scale = 1.0"
            objective_scale = 1.0
        end
        verbose && @info "objective_scale = :auto" f0 objective_scale
    end

    # same rescaling as reconstruct_Tmap_and_zmap_distributed -- see its comment
    T_scale = T_background
    z_scale = abs(z_middle)
    scale_vec = [fill(T_scale, imghp.objN^2); fill(z_scale, imghp.objN^2)]
    to_scaled(x_physical) = x_physical ./ scale_vec
    to_physical(x_scaled) = x_scaled .* scale_vec

    function objective_wrapped(x_scaled, grad)
        if length(grad) > 0
            val, g_phys = gpu_objective_and_gradient(im, to_physical(x_scaled), noisy_image_gpu, α, β, T_background, z_middle)
            grad .= objective_scale .* g_phys .* scale_vec    # chain rule through to_physical
        else
            val = gpu_objective(im, to_physical(x_scaled), noisy_image_gpu, α, β, T_background, z_middle)
        end
        val *= objective_scale
        push!(objective_history, val)
        if verbose && length(objective_history) % iteration_print == 0
            @info "Iteration $(length(objective_history)): objective = $val"
        end
        val
    end

    opt = Opt(algorithm, 2 * imghp.objN^2)
    lower_bounds!(opt, to_scaled([fill(T_LOWER_BOUND, imghp.objN^2); fill(imghp.PSF_zlb, imghp.objN^2)]))
    upper_bounds!(opt, to_scaled([fill(Inf, imghp.objN^2); fill(imghp.PSF_zub, imghp.objN^2)]))
    min_objective!(opt, objective_wrapped)
    xtol_rel!(opt, xtol_rel)
    ftol_rel!(opt, ftol_rel)
    ftol_abs!(opt, ftol_abs)
    maxeval!(opt, maxeval)

    (objective_opt, x_opt_scaled, return_value) = NLopt.optimize!(opt, to_scaled(object_init_flat))
    objective_opt /= objective_scale
    objective_history ./= objective_scale
    verbose && @info "Done object reconstruction (GPU)"
    verbose && @info "Optimization results" objective_opt return_value
    object_opt = unflatten_object(to_physical(x_opt_scaled))
    (; objective_opt, object_opt, return_value, objective_history, objective_scale)
end

# --- Hessian-vector product ---

# GPU analogue of build_hessian_operator (backward.jl) / build_hessian_operator_distributed: same
# operator (H_data + diag(2α on free T, 2β on free z) on the free/active-compacted variables),
# returned as a CPU-side LinearMap for IterativeSolvers.minres! -- each application uploads v and
# downloads Hv (2*objN^2 values), with all convolution work on the GPU.
function gpu_build_hessian_operator(im::GPUImager, object, object_opt, noise, noise_type::AbstractNoiseType, α, β, php, imghp)
    idx = get_free_and_active_indices(object_opt, imghp)
    free_T, free_z = idx.free_T, idx.free_z
    N = length(free_T) + length(free_z)
    objN = im.objN

    Topt, zopt = im.device(object_opt.Tmap), im.device(object_opt.zmap)
    B, dB, d2B = gpu_B(im, Topt), gpu_dB(im, Topt), gpu_d2B(im, Topt)
    C, dC, d2C = gpu_C(im, zopt), gpu_dC(im, zopt), gpu_d2C(im, zopt)

    noisy_image = gpu_make_noisy_image(im, object, noise, noise_type)
    image_opt = gpu_make_image(im, object_opt)
    image_diff = im.device(noisy_image .- image_opt)

    # v-independent residual-curvature sums (sum_TT_2/sum_Tz_2/sum_zz_2 in backward.jl)
    WG0 = im.w4 .* gpu_adjoint_op(im, image_diff)
    sum_TT_2 = _sum_pairs(WG0 .* C .* d2B)
    sum_Tz_2 = _sum_pairs(WG0 .* dC .* dB)
    sum_zz_2 = _sum_pairs(WG0 .* B .* d2C)

    # per-pair factors of the Jacobian J (v -> intermediate_TT + intermediate_Tz)
    JT = im.w4 .* dB .* C       # T-block factor
    Jz = im.w4 .* B .* dC       # z-block factor
    # Jᵀ applies w_F again (see the CPU terms' `weights[iF] .* convolveT(...)`) with the unweighted
    # factors dB .* C / B .* dC, i.e. JTᵀ = JT and Jzᵀ = Jz elementwise (weights included once each
    # way).

    v_T_full = zeros(objN^2)
    v_z_full = zeros(objN^2)

    function hessian_vector_product_gpu!(Hv::AbstractVector, v::AbstractVector)
        fill!(v_T_full, 0.0)
        fill!(v_z_full, 0.0)
        v_T_full[free_T] .= @view v[1:length(free_T)]
        v_z_full[free_z] .= @view v[length(free_T)+1:end]
        vT = im.device(reshape(v_T_full, objN, objN))
        vz = im.device(reshape(v_z_full, objN, objN))

        Jv = gpu_forward_op(im, JT .* vT .+ Jz .* vz)
        G = gpu_adjoint_op(im, Jv)
        JtJv_T = _sum_pairs(JT .* G)      # = term_TT_1 + term_Tz_1
        JtJv_z = _sum_pairs(Jz .* G)      # = term_zT_1 + term_zz_1

        Hv_T = 2 .* JtJv_T .- 2 .* (sum_TT_2 .* vT .+ sum_Tz_2 .* vz) .+ 2α .* vT
        Hv_z = 2 .* JtJv_z .- 2 .* (sum_Tz_2 .* vT .+ sum_zz_2 .* vz) .+ 2β .* vz

        Hv_T_host = vec(Array(Hv_T))
        Hv_z_host = vec(Array(Hv_z))
        Hv[1:length(free_T)] .= Hv_T_host[free_T]
        Hv[length(free_T)+1:end] .= Hv_z_host[free_z]
        Hv
    end

    LinearMaps.LinearMap{Float64}(hessian_vector_product_gpu!, N; ismutating = true, issymmetric = true)
end

# --- full outer iteration on one GPU node (single process, no Distributed) ---
#
# The inner reconstruction, the Hessian, and the minres! adjoint solve always run on the GPU. The PSF
# computation and the outer geoms gradient run on whichever `psf` backend is passed:
#   - a GPUPSFModel (src/gpu_psf.jl): also on the GPU, with a hand-derived adjoint (no Zygote).
#   - a NamedTuple (; freqs, weights, incidents, surrogates, n2f_kernels, plans_n2f, plans_PSF): on
#     this process's CPU threads, via the existing threaded get_fftPSFs / Zygote through Λ_dot_dFdo
#     (incidents = get_incident_fields(freqs, PSF_zcoords, php), plans from get_fft_plans). Kept as
#     the reference / fallback path.

# One outer iteration's forward + backward pass at `geoms` for a given (object, noise) draw: same
# steps, in the same order, as one pass of train_outer_optimization_distributed's loop body
# (src/optimize.jl). Returns the outer gradient [vec(∇geoms); dL/dα; dL/dβ] (or `nothing` if every
# pixel is pinned -- see that loop's N_adjoint == 0 branch), the loss, and a per-step timing
# breakdown in seconds.
function gpu_outer_iteration(gim::GPUImager, geoms, object, noise, α, β, psf, jhp::JobHyperParams, PSF_scale)
    @unpack php, imghp, rechp = jhp

    t_PSFs = @elapsed (psf_state = _psf_forward!(psf, gim, geoms, php, imghp, PSF_scale); _gpu_sync(gim))
    t_image = @elapsed noisy_image = gpu_make_noisy_image(gim, object, noise, imghp.noise_type)
    t_reconstruct = @elapsed result = gpu_reconstruct_Tmap_and_zmap(gim, noisy_image, α, β, jhp; objective_scale = :auto)
    object_opt = result.object_opt

    idx = get_free_and_active_indices(object_opt, imghp)
    free_T, free_z = idx.free_T, idx.free_z
    N_adjoint = length(free_T) + length(free_z)

    grad = nothing
    minres_hist = nothing
    t_hessian = t_minres = t_outer_grad = 0.0
    if N_adjoint > 0
        b_T = vec(2 .* (object.Tmap .- object_opt.Tmap) ./ sum(abs2, object.Tmap))[free_T]
        b_z = vec(2 .* (object.zmap .- object_opt.zmap) ./ sum(abs2, object.zmap))[free_z]
        b = [b_T; b_z]
        t_hessian = @elapsed A = gpu_build_hessian_operator(gim, object, object_opt, noise, imghp.noise_type, α, β, php, imghp)
        t_minres = @elapsed (Λ, minres_hist) = IterativeSolvers.minres!(zeros(N_adjoint), A, b; log = true)
        t_outer_grad = @elapsed grad = _psf_outer_gradient(psf, psf_state, gim, Λ, object, object_opt, geoms, noise, jhp, PSF_scale)
    end

    L = L_reconstruction_error(object, object_opt)
    timings = (; t_PSFs, t_image, t_reconstruct, t_hessian, t_minres, t_outer_grad)
    (; grad, L, result, object_opt, minres_hist, n_active_T = length(idx.active_T), n_active_z = length(idx.active_z), timings)
end

_gpu_sync(gim::GPUImager) = (gim.fftK isa CuArray && CUDA.synchronize(); nothing)

# CPU-thread PSF backend (see the header above); the GPUPSFModel methods are in src/gpu_psf.jl.
function _psf_forward!(cpu::NamedTuple, gim::GPUImager, geoms, php, imghp, PSF_scale)
    @unpack freqs, incidents, surrogates, n2f_kernels, plans_n2f, plans_PSF = cpu
    fftPSFs = get_fftPSFs(freqs, incidents, surrogates, geoms, n2f_kernels, plans_n2f, plans_PSF, php, imghp, PSF_scale)
    gpu_update_fftPSFs!(gim, fftPSFs)
    fftPSFs
end

function _psf_outer_gradient(cpu::NamedTuple, fftPSFs, gim::GPUImager, Λ, object, object_opt, geoms, noise, jhp::JobHyperParams, PSF_scale)
    @unpack php, imghp, rechp = jhp
    @unpack freqs, weights, incidents, surrogates, n2f_kernels, plans_n2f, plans_PSF = cpu
    outer_gradient(Λ, object, object_opt, geoms, fftPSFs, freqs, incidents, surrogates, n2f_kernels,
                   plans_n2f, plans_PSF, weights, noise, imghp.noise_type, rechp, php, imghp, PSF_scale)
end

# Single-GPU-node analogue of train_outer_optimization_distributed (src/optimize.jl): identical
# Adam/log-space α/β update, projection, history fields, and checkpointing (save_optimization_state),
# with each iteration's forward + backward pass done by gpu_outer_iteration. The history additionally
# records the per-step timing breakdown (t_PSFs, t_reconstruct, t_minres, t_outer_grad, ...). `psf`:
# either PSF backend (see gpu_outer_iteration's header).
#
# Resuming (resume_and_save_outer_optimization_gpu, src/gpu_run.jl): geoms/α/β are the checkpoint's,
# start_iteration the one after it, history the checkpoint's history (continued, so the saved
# history/plots cover the whole run), geoms_init_flat the original run's initial geoms (what
# checkpoints record as geoms_init_flat), and optimizer_state the checkpoint's Adam state if it was
# saved (otherwise Adam starts fresh). Checkpoints save the Adam state (optimizer_state.jld2).
#
# on_checkpoint: if given, called as on_checkpoint(iteration, geoms, α, β) right after every
# checkpoint is saved (the checkpoint's state: the geoms/α/β after this iteration's update) -- e.g.
# to plot a reconstruction (run_and_save_outer_optimization_gpu). It may overwrite the GPU's loaded
# PSF kernels: every iteration recomputes them from the current geoms first.
function train_outer_optimization_gpu(gim::GPUImager, geoms, α, β, psf, jhp::JobHyperParams, PSF_scale;
    run_folder = nothing, datetime = now(), verbose = true, start_iteration = 1, history = NamedTuple[],
    geoms_init_flat = vec(geoms), optimizer_state = nothing, on_checkpoint = nothing)
    @unpack php, imghp, opthp, rechp = jhp

    model = (; geoms = copy(geoms), logα = [log(α)], logβ = [log(β)])
    tree = optimizer_state === nothing ? Optimisers.setup(Optimisers.Adam(opthp.learning_rate), model) : optimizer_state
    # learning rates from opthp (also for a restored Adam state, whose moments are kept): geoms at
    # learning_rate, log α / log β at learning_rate_αβ (default: the same)
    Optimisers.adjust!(tree.geoms, opthp.learning_rate)
    lr_αβ = something(opthp.learning_rate_αβ, opthp.learning_rate)
    Optimisers.adjust!(tree.logα, lr_αβ)
    Optimisers.adjust!(tree.logβ, lr_αβ)
    history = NamedTuple[history...]
    start_iteration <= opthp.maxeval || error("start_iteration $start_iteration is past opthp.maxeval = $(opthp.maxeval)")

    for iteration in start_iteration:opthp.maxeval
        local out, α_cur, β_cur
        iteration_time = @elapsed begin
            object = get_object(imghp)
            noise = generate_noise(imghp)
            α_cur = exp(model.logα[1])
            β_cur = exp(model.logβ[1])

            out = gpu_outer_iteration(gim, model.geoms, object, noise, α_cur, β_cur, psf, jhp, PSF_scale)

            if out.grad === nothing
                @warn "Every T and z pixel pinned at its bound on iteration $iteration -- skipping this iteration's update (geoms/α/β left unchanged)"
            else
                dL_dα, dL_dβ = out.grad[end - 1], out.grad[end]
                grads = (; geoms = reshape(out.grad[1:end - 2], size(model.geoms)), logα = [dL_dα * α_cur], logβ = [dL_dβ * β_cur])
                tree, model = Optimisers.update!(tree, model, grads)
                clamp!(model.geoms, php.pillar_width_lb, php.pillar_width_ub)
            end
        end

        entry = (;
            iteration,
            L = out.L,
            α = α_cur,
            β = β_cur,
            iteration_time,
            reconstruction_return_value = out.result.return_value,
            reconstruction_iterations = length(out.result.objective_history),
            minres_converged = out.minres_hist === nothing ? missing : out.minres_hist.isconverged,
            minres_iterations = out.minres_hist === nothing ? missing : out.minres_hist.iters,
            n_active_T = out.n_active_T,
            n_active_z = out.n_active_z,
            out.timings...
        )
        push!(history, entry)
        verbose && @info "Iteration $iteration" entry.L entry.α entry.β entry.iteration_time entry.reconstruction_return_value entry.reconstruction_iterations entry.minres_converged entry.minres_iterations entry.n_active_T entry.n_active_z out.timings

        if run_folder !== nothing && (iteration % opthp.save_every == 0 || iteration == opthp.maxeval)
            save_optimization_state(run_folder, php, imghp, opthp, rechp, PSF_scale, geoms_init_flat,
                                     model.geoms, exp(model.logα[1]), exp(model.logβ[1]), history, datetime;
                                     optimizer_state = tree)
            verbose && @info "Checkpointed at iteration $iteration" run_folder
            on_checkpoint === nothing || on_checkpoint(iteration, model.geoms, exp(model.logα[1]), exp(model.logβ[1]))
        end
    end

    (; geoms = model.geoms, α = exp(model.logα[1]), β = exp(model.logβ[1]), history)
end
