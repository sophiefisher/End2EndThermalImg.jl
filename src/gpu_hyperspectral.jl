# Hyperspectral baseline lens: a metasurface designed end to end to reconstruct a cube of independent
# (frequency, depth) channels, as in the E2E_Julia code (github.com/zlin-opt/E2E_Julia, End2End.jl),
# but with this package's physics, so the comparison with our thermal designs is like for like.
#
# Kept from E2E_Julia (the reconstruction and the loss -- unchanged algorithm):
#   - object: a cube U[x, y, c] of non-negative intensities, channel c a discrete (frequency, depth);
#     image = Σ_c PSF_c ⊛ U_c (incoherent point sources)
#   - reconstruction: Tikhonov, Û = (AᵀA + αI)⁻¹ Aᵀ y, solved by conjugate gradients
#   - loss: mean over the training objects of ‖U - Û‖ / ‖U‖
#   - gradient: the adjoint of their G2Û! rrule (Û2G! / y∂GᵀGx), extended to noise and α
#     (hyperspectral_loss_and_ΔPSF)
#   - optimizer: NLopt LD_MMA over the pillar widths, within their bounds
#
# Added to match our end-to-end training (their code: noise-free images, α fixed by hand):
#   - noise: the training image is y = A U + RelativeNoise(noise_scale) noise, one fixed draw per
#     training object (fixed so the objective stays deterministic for MMA)
#   - α: optimized with the pillar widths (in log α, like our α/β), starting from
#     hyperspectral_noise_α. Noise-free, the loss only falls as α -> 0, so this needs the noise.
#
# Replaced by this package's code (so the PSFs and images are exactly ours):
#   - PSFs: a GPUPSFModel (src/gpu_psf.jl) for the channel (frequency, depth) pairs -- our spherical
#     incident wave from a point at depth z, our surrogate, n2f kernel, binning, brightness scaling
#     (÷ freq, the setup's PSF_scale) and padding/cropping. Their code used a plane wave (no depth)
#     and normalized every frequency's PSF to mean 1.
#   - image formation: gpu_forward_op / gpu_adjoint_op (src/gpu.jl), our convolution convention
#   - ∂ℓ/∂geoms from ∂ℓ/∂PSF: gpu_Δgeoms_from_ΔPSF
#
# Channels (hyperspectral_channels): frequencies are the Chebyshev surrogate nodes nearest to an even
# spacing in wavelength across [λlb, λub] (ends included; one channel -> the band centre), so every
# channel PSF is one our model computes; depths are evenly spaced across [PSF_zlb, PSF_zub] (ends
# included; one channel -> the middle). Channel k = iF + (iZ - 1) * nF, the GPUImager pair order.
#
# Generic over the array type like the rest of the GPU code (device = CuArray, or Array to check
# the math on a machine without a GPU).

# ---------------------------------------------------------------------------------------------
# channels and the model

"""
    hyperspectral_channels(php, imghp, n_freqs, n_depths)

The channel frequencies and depths: (; freq_indices, freqs, λ_μm, zcoords, z_μm) with freqs the
unitless frequencies (Chebyshev surrogate nodes) and zcoords in the package's scaled units.
"""
function hyperspectral_channels(php::PhysicsHyperParams, imghp::ImagingHyperParams, n_freqs::Integer, n_depths::Integer)
    n_freqs >= 1 && n_depths >= 1 || error("need at least one frequency and one depth channel")
    nodes = get_freq_chebpoints(php)
    λnodes = php.wavcen ./ nodes
    targets = n_freqs == 1 ? [(php.λlb_μm + php.λub_μm) / 2] : collect(range(php.λlb_μm, php.λub_μm; length = n_freqs))
    freq_indices = [argmin(abs.(λnodes .- t)) for t in targets]
    allunique(freq_indices) || error("$n_freqs frequency channels: two targets share a surrogate node (freq_order = $(php.freq_order) has too few nodes)")
    zcoords = n_depths == 1 ? [(imghp.PSF_zlb + imghp.PSF_zub) / 2] : collect(range(imghp.PSF_zlb, imghp.PSF_zub; length = n_depths))
    (; freq_indices, freqs = nodes[freq_indices], λ_μm = λnodes[freq_indices],
       zcoords, z_μm = zcoords .* php.wavcen)
end

# A GPUImager for the channels: only the fields gpu_forward_op / gpu_adjoint_op /
# gpu_compute_fftPSFs! use matter (the thermal-model fields get placeholders: unit weights, the
# channel frequencies and depths).
function _channel_imager(ch, php::PhysicsHyperParams, imghp::ImagingHyperParams; device = CuArray)
    nF, nZ = length(ch.freqs), length(ch.zcoords)
    P = imghp.objN + imghp.imgN
    padbuf = device(zeros(ComplexF64, P, P, nF * nZ))
    accbuf = device(zeros(ComplexF64, P, P))
    GPUImager(device(zeros(ComplexF64, P, P, nF * nZ)),
        device(ones(1, 1, nF, 1)),
        device(reshape(collect(Float64, ch.freqs), 1, 1, nF, 1)),
        device(reshape(collect(Float64, ch.zcoords), 1, 1, 1, nZ)),
        nF, nZ, imghp.objN, imghp.imgN, P,
        Float64(imghp.PSF_Δz), Float64(imghp.smoothness_order), Float64(php.wavcen),
        padbuf, accbuf, device,
        plan_fft!(padbuf, (1, 2)), plan_ifft!(padbuf, (1, 2)),
        plan_fft!(accbuf), plan_ifft!(accbuf))
end

"""
    hyperspectral_model(php, imghp, n_freqs, n_depths, PSF_scale; device = CuArray, zchunk = n_depths)

PSF model + imager for the channels: (; pm, gim, ch). PSF_scale: the setup's (baseline_setup), so
the channel PSFs are the very PSFs our end-to-end model computes at those (frequency, depth) pairs.
"""
function hyperspectral_model(php::PhysicsHyperParams, imghp::ImagingHyperParams, n_freqs, n_depths, PSF_scale;
                             device = CuArray, zchunk = n_depths)
    ch = hyperspectral_channels(php, imghp, n_freqs, n_depths)
    surrogates = load_surrogate_models(php)[ch.freq_indices]
    plans_n2f, _ = get_fft_plans(php, imghp; n = 1)
    n2f_kernels = get_n2f_kernels(ch.freqs, plans_n2f, php, imghp)
    pm = gpu_psf_model(surrogates, n2f_kernels, ch.freqs, php, imghp, PSF_scale; device, zchunk, zcoords = ch.zcoords)
    gim = _channel_imager(ch, php, imghp; device)
    (; pm, gim, ch)
end

"""
    hyperspectral_training_objects(objN, n_channels, ntrain; seed)

objN x objN x n_channels x ntrain cube of independent uniform [0, 1] intensities (E2E_Julia draws
these too, then blurs and thresholds them to binary blobs; here they stay uniform, like our
UniformlyRandomObject training objects).
"""
hyperspectral_training_objects(objN, n_channels, ntrain; seed) = hyperspectral_training_set(objN, 0, n_channels, ntrain; seed).U

"""
    hyperspectral_training_set(objN, imgN, n_channels, ntrain; seed, blur_px = 0.0)

(; U, ξ): the training objects (as hyperspectral_training_objects) and, drawn after them from the
same Xoshiro(seed) stream, one standard-normal imgN x imgN noise draw per object (fixed for the whole
design, so the objective is deterministic for MMA). U does not depend on imgN.

blur_px > 0: each object channel is then blurred with a periodic Gaussian of standard deviation
blur_px pixels and rank-mapped back to uniform [0, 1] (the k-th smallest of n pixels becomes
(k - 1/2)/n). Each pixel's distribution stays uniform [0, 1] -- the same mean, E[U²] and so
noise-matched α as the unblurred objects -- and only the spatial correlation changes. The noise
draws ξ are the same as unblurred.
"""
function hyperspectral_training_set(objN, imgN, n_channels, ntrain; seed, blur_px = 0.0)
    rng = Xoshiro(seed)
    U = rand(rng, objN, objN, n_channels, ntrain)
    ξ = randn(rng, imgN, imgN, ntrain)
    blur_px > 0 && _blur_to_uniform!(U, blur_px)
    (; U, ξ)
end

function _blur_to_uniform!(U, σ)
    n1, n2 = size(U, 1), size(U, 2)
    g(n) = [exp(-min(i, n - i)^2 / (2σ^2)) for i in 0:n - 1]   # periodic Gaussian
    K = fft(g(n1) * g(n2)')
    for idx in CartesianIndices(size(U)[3:end])
        B = real(ifft(fft(U[:, :, idx]) .* K))
        r = invperm(sortperm(vec(B)))
        U[:, :, idx] .= reshape((r .- 0.5) ./ length(r), n1, n2)
    end
    U
end

# description of the training objects (design settings and the library's spec text)
hyperspectral_training_objects_text(blur_px) =
    blur_px > 0 ? "uniform [0, 1], Gaussian-blurred (σ = $(blur_px) px), rank-mapped back to uniform [0, 1]" : "uniform [0, 1]"

# ---------------------------------------------------------------------------------------------
# reconstruction, loss and its gradient w.r.t. the PSFs -- written against an `ops` NamedTuple so
# the same code runs with our operators (hyperspectral_ops) and, for validation, with E2E_Julia's:
#   ops.fwd(X)            image of the objN x objN x nC cube X
#   ops.adj(r)            objN x objN x nC cube, the adjoint applied to image r
#   ops.psf_cot!(Δ, a, X) Δ .+= ∂⟨a, fwd(X)⟩/∂PSF   (psfN x psfN x nC)
#   ops.new_ΔPSF()        zeroed psfN x psfN x nC accumulator

"""
    hyperspectral_cg(applyM, b; reltol, maxiter) -> (x, iterations, relative_residual)

Conjugate gradients for the symmetric positive definite M (applyM(x) = M x), from x = 0, stopping
at ‖r‖ ≤ reltol ‖b‖ or after maxiter iterations. Works on any array type with dot/broadcast.
"""
function hyperspectral_cg(applyM, b; reltol, maxiter)
    x = zero(b)
    r = copy(b)
    bnorm = sqrt(dot(b, b))
    bnorm == 0 && return (x, 0, 0.0)
    p = copy(r)
    rr = dot(r, r)
    it = 0
    while it < maxiter && sqrt(rr) > reltol * bnorm
        Ap = applyM(p)
        a = rr / dot(p, Ap)
        x .+= a .* p
        r .-= a .* Ap
        rr_new = dot(r, r)
        p .= r .+ (rr_new / rr) .* p
        rr = rr_new
        it += 1
    end
    (x, it, sqrt(rr) / bnorm)
end

"""
    hyperspectral_loss_and_ΔPSF(ops, U, α; ξ = nothing, noise_scale = 0.0, gradient = true, cg_reltol, cg_maxiter)

E2E_Julia's loss (mean relative reconstruction error over the training objects U[:, :, :, i]) and,
with gradient = true, ∂loss/∂PSF and ∂loss/∂α. With noise draws ξ[:, :, i] (image-sized), object i
is reconstructed from the noisy image y = A u + noise_scale · mean(A u) · ξ_i (RelativeNoise, as in
our end-to-end training); ξ = nothing is the noise-free original. Returns
(; loss, ΔPSF, dloss_dα, cg_iterations, cg_residual) -- the CG counts/residuals of every solve
(2 per object with the gradient: reconstruction, adjoint).

Gradient: with M = AᵀA + αI, Û = M⁻¹ Aᵀ y, R = u - Û and Λ = M⁻¹ ∂ℓ/∂Û,
  ∂ℓ = ⟨∂A Λ, y - A Û⟩ + ⟨A Λ, ∂A R⟩ + c ⟨1, ∂A u⟩ - ∂α ⟨Λ, Û⟩,   c = noise_scale ⟨ξ_i, A Λ⟩ / N_pixels
(the c term: the noise scale's dependence on mean(A u), cf. _noise_adjoint). Noise-free, y - A Û = A R
and this is E2E_Julia's ⟨∂A Λ, A R⟩ + ⟨A Λ, ∂A R⟩.
"""
function hyperspectral_loss_and_ΔPSF(ops, U, α; ξ = nothing, noise_scale = 0.0, gradient = true, cg_reltol, cg_maxiter)
    ntrain = size(U, 4)
    noisy = ξ !== nothing && noise_scale != 0
    applyM(x) = ops.adj(ops.fwd(x)) .+ α .* x
    ΔPSF = gradient ? ops.new_ΔPSF() : nothing
    loss, dloss_dα = 0.0, 0.0
    cg_iterations, cg_residual = Int[], Float64[]
    for i in 1:ntrain
        u = U[:, :, :, i]
        y = ops.fwd(u)
        if noisy
            ξi = ξ[:, :, i]
            y = y .+ (noise_scale * sum(y) / length(y)) .* ξi
        end
        Û, it, res = hyperspectral_cg(applyM, ops.adj(y); reltol = cg_reltol, maxiter = cg_maxiter)
        push!(cg_iterations, it); push!(cg_residual, res)
        R = u .- Û
        nR, nU = sqrt(dot(R, R)), sqrt(dot(u, u))
        loss += nR / nU / ntrain
        gradient || continue
        # ∂ℓ/∂Û = -R / (‖R‖ ‖U‖ ntrain)
        Λ, it, res = hyperspectral_cg(applyM, R .* (-1 / (nR * nU * ntrain)); reltol = cg_reltol, maxiter = cg_maxiter)
        push!(cg_iterations, it); push!(cg_residual, res)
        AΛ = ops.fwd(Λ)
        ops.psf_cot!(ΔPSF, y .- ops.fwd(Û), Λ)
        ops.psf_cot!(ΔPSF, AΛ, R)
        if noisy
            c = noise_scale * dot(ξi, AΛ) / length(AΛ)
            ops.psf_cot!(ΔPSF, fill!(similar(AΛ), c), u)
        end
        dloss_dα -= dot(Λ, Û)
    end
    (; loss, ΔPSF, dloss_dα, cg_iterations, cg_residual)
end

# ∂⟨a, image⟩/∂PSF_k = Re ifft(fft(crop'(a)) ⊙ conj(fft(pad X_k))) for image = gpu_forward_op(gim, X)
# (the same identity gpu_Λ_dot_dFdo_and_ΔPSFs uses), accumulated into Δ.
function _hs_psf_cotangent!(Δ, gim::GPUImager, a, X)
    objN, P, nP = gim.objN, gim.P, gim.nF * gim.nZ
    fill!(gim.accbuf, 0)
    view(gim.accbuf, objN+1:P, objN+1:P) .= a
    gim.plan_single_fwd * gim.accbuf
    fill!(gim.padbuf, 0)
    view(gim.padbuf, 1:objN, 1:objN, :) .= reshape(X, objN, objN, nP)
    gim.plan_batch_fwd * gim.padbuf
    gim.padbuf .= reshape(gim.accbuf, P, P, 1) .* conj.(gim.padbuf)
    gim.plan_batch_inv * gim.padbuf
    Δ .+= real.(gim.padbuf)
    Δ
end

"Our operators for hyperspectral_loss_and_ΔPSF, using the kernels currently in gim.fftK."
function hyperspectral_ops(gim::GPUImager)
    nC = gim.nF * gim.nZ
    (; fwd = X -> gpu_forward_op(gim, X),
       adj = r -> reshape(gpu_adjoint_op(gim, r), gim.objN, gim.objN, nC),
       psf_cot! = (Δ, a, X) -> _hs_psf_cotangent!(Δ, gim, a, X),
       new_ΔPSF = () -> (Δ = similar(gim.padbuf, Float64, gim.P, gim.P, nC); fill!(Δ, 0); Δ))
end

"""
    hyperspectral_loss_and_gradient(model, geoms, U_device, α; ξ = nothing, noise_scale = 0.0, gradient = true, cg_reltol, cg_maxiter)

Loss at geoms (host matrix) for the training cube U_device and noise draws ξ (both on the model's
device; see hyperspectral_loss_and_ΔPSF) and, with gradient = true, ∂loss/∂geoms (host matrix) and
∂loss/∂α. Returns (; loss, ∇geoms, dloss_dα, cg_iterations, cg_residual).
"""
function hyperspectral_loss_and_gradient(model, geoms, U_device, α; ξ = nothing, noise_scale = 0.0, gradient = true, cg_reltol, cg_maxiter)
    gpu_compute_fftPSFs!(model.pm, model.gim, geoms)
    out = hyperspectral_loss_and_ΔPSF(hyperspectral_ops(model.gim), U_device, α; ξ, noise_scale, gradient, cg_reltol, cg_maxiter)
    ∇geoms = gradient ? gpu_Δgeoms_from_ΔPSF(model.pm, out.ΔPSF) : nothing
    (; out.loss, ∇geoms, out.dloss_dα, out.cg_iterations, out.cg_residual)
end

"""
    hyperspectral_noise_α(model, geoms, U_device, noise_scale)

The Tikhonov weight that is optimal (MAP / linear MMSE) for white noise of standard deviation σ on
objects with per-pixel second moment s²: α = σ² / s², with σ = noise_scale · mean image (RelativeNoise)
and s² = mean(U²) (1/3 for uniform [0, 1]: the reconstruction shrinks towards 0, so the second
moment, not the variance). Lens-independent apart from the mean image, so the uniform lens gives a
good starting α for a design. Leaves the model's kernels at geoms.
"""
function hyperspectral_noise_α(model, geoms, U_device, noise_scale)
    gpu_compute_fftPSFs!(model.pm, model.gim, geoms)
    ops = hyperspectral_ops(model.gim)
    ntrain = size(U_device, 4)
    mean_image = sum(begin y = ops.fwd(U_device[:, :, :, i]); sum(y) / length(y) end for i in 1:ntrain) / ntrain
    (noise_scale * mean_image)^2 / (sum(abs2, U_device) / length(U_device))
end

"""
    hyperspectral_mean_diag(model, geoms)

Mean of diag(AᵀA) at geoms -- the natural scale for α (E2E_Julia's drivers used α ≈ 0.03-0.5 of
it: α = 100 and 2000 with their per-frequency PSF normalization). Exact: diag(AᵀA)[p, c] = Σ over
the image window of PSF_c², which is the adjoint operator with kernels fft(PSF_c²) applied to an
all-ones image. Leaves the model's kernels at geoms.
"""
function hyperspectral_mean_diag(model, geoms)
    gim = model.gim
    gpu_far_fields!(model.pm, geoms)
    PSF = gpu_PSFs(model.pm)
    copyto!(gim.padbuf, PSF .^ 2)
    gim.plan_batch_fwd * gim.padbuf
    copyto!(gim.fftK, gim.padbuf)
    r = similar(PSF, gim.imgN, gim.imgN); fill!(r, 1)
    d̄ = sum(gpu_adjoint_op(gim, r)) / (gim.objN^2 * gim.nF * gim.nZ)
    gpu_compute_fftPSFs!(model.pm, gim, geoms)
    d̄
end

"""
    hyperspectral_α_sweep(model, geoms, U_device, αs; ξ = nothing, noise_scale = 0.0, cg_reltol, cg_maxiter)

Loss at fixed geoms for each α (no gradient), noise-free or with the noise draws ξ -- to see how α
matters at the starting lens. Returns (; α = αs, loss, cg_iterations_max).
"""
function hyperspectral_α_sweep(model, geoms, U_device, αs; ξ = nothing, noise_scale = 0.0, cg_reltol, cg_maxiter, verbose = true)
    gpu_compute_fftPSFs!(model.pm, model.gim, geoms)
    ops = hyperspectral_ops(model.gim)
    losses, itmax = Float64[], Int[]
    for α in αs
        out = hyperspectral_loss_and_ΔPSF(ops, U_device, α; ξ, noise_scale, gradient = false, cg_reltol, cg_maxiter)
        push!(losses, out.loss); push!(itmax, maximum(out.cg_iterations))
        verbose && println("α = $α   loss = $(out.loss)   CG iterations (max over objects) = $(itmax[end])")
    end
    (; α = collect(αs), loss = losses, cg_iterations_max = itmax)
end

# ---------------------------------------------------------------------------------------------
# the design

# Settings that determine a design (matched as a whole by find_matching_hyperspectral_design).
# blur_px is included only when > 0, so unblurred designs keep their earlier settings (and still match).
function hyperspectral_design_settings(s::HyperspectralLens, ch, PSF_scale)
    settings = (; s.n_freqs, s.n_depths, s.α, s.optimize_α, s.α_decades, s.noise_scale, s.ntrain, s.seed, s.maxeval, s.xtol_rel,
       s.cg_reltol, s.cg_maxiter, design_start = "uniform", training_objects = hyperspectral_training_objects_text(s.blur_px),
       training_noise = "RelativeNoise, one fixed draw per object", PSF_scale,
       λ_μm = collect(ch.λ_μm), z_μm = collect(ch.z_μm))
    s.blur_px > 0 ? merge(settings, (; s.blur_px)) : settings
end

const HYPERSPECTRAL_DESIGN_IMGHP_FIELDS = (:objN, :imgN, :binN, :sampleN, :PSF_zlb_μm, :PSF_zub_μm)

function find_matching_hyperspectral_design(php, imghp, design_settings)
    root = ensure_inversedesign_folder()
    for run_name in sort(readdir(root); rev = true)
        startswith(run_name, "hyperspectral_lens_") || continue
        results_file = joinpath(root, run_name, "results.jld2")
        isfile(results_file) || continue
        saved = JLD2.load(results_file)
        get(saved, "design_settings", nothing) == design_settings || continue
        fields_match(php, saved["php"], MONOCHROMATIC_DESIGN_PHP_FIELDS) &&
            fields_match(imghp, saved["imghp"], HYPERSPECTRAL_DESIGN_IMGHP_FIELDS) && return joinpath(root, run_name)
    end
    nothing
end

# Channel PSFs as an n_freqs x n_depths grid of host matrices, for plot_PSFs_mosaic.
function _hs_PSF_grid(model, geoms)
    gpu_far_fields!(model.pm, geoms)
    gpu_PSFs_grid(model.pm)
end

# Training loss at every evaluation and test loss at every test_every-th one, with the final
# (best) lens's test loss marked.
function _plot_hs_loss_history(loss_history, test_evals, test_history, best_eval, test_loss_final, ntrain, ntest; savefile)
    fig, ax = subplots(figsize = (7, 4.5))
    ax.plot(1:length(loss_history), loss_history; lw = 1, color = "C0", label = "training ($ntrain objects, fixed noise draws)")
    ax.plot(test_evals, test_history; marker = "o", ms = 3, lw = 1.2, color = "C1", label = "test ($ntest new objects and noise draws)")
    ax.plot([best_eval], [test_loss_final]; marker = "*", ms = 12, ls = "none", color = "C3",
            label = "test, final lens (best, eval $best_eval): $(round(test_loss_final, sigdigits = 4))")
    ax.axhline(loss_history[best_eval]; color = "C0", ls = ":", lw = 1,
               label = "training, final lens: $(round(loss_history[best_eval], sigdigits = 4))")
    ax.set_xlabel("evaluation"); ax.set_ylabel("loss")
    ax.set_title("hyperspectral design: training vs test loss"; fontsize = 10)
    ax.grid(true; alpha = 0.3); ax.legend(fontsize = 8)
    fig.savefig(savefile; dpi = 150, bbox_inches = "tight")
    plotclose()
end

function _hs_summary_text(; run_folder, spec, ntest, return_value, n_evals, best_eval, α_opt,
                          train_initial, train_final, test_loss_initial, test_loss_final, design_seconds)
    f(x) = rpad(string(round(x, sigdigits = 5)), 12)
    train_label = rpad("training ($(spec.ntrain) objects, fixed noise draws)", 46)
    test_label = rpad("test ($ntest new objects and noise draws)", 46)
    """
    run_folder = $run_folder
    evaluations = $n_evals, return value = $return_value, final lens = best evaluation ($best_eval)
    design time = $(round(design_seconds / 60, digits = 1)) min
    α: initial = $(round(spec.α, sigdigits = 5)), final = $(round(α_opt, sigdigits = 5))$(spec.optimize_α ? "" : " (fixed)")
    $(rpad("loss", 46))$(rpad("initial", 12))final
    $train_label$(f(train_initial))$(f(train_final))
    $test_label$(f(test_loss_initial))$(f(test_loss_final))
    test - training at the final lens = $(round(test_loss_final - train_final, sigdigits = 4))
    """
end

# Truth vs reconstruction of one object, every channel: two rows of n_channels panels
# (rows: truth, reconstruction; one colour scale for all). label names the object, e.g. "training object 1".
# The error (the loss's ‖u - Û‖ / ‖u‖, as a percent) is in the title for all channels together and
# below each column for that channel alone (as in hyperspectral_digits_figure).
function _plot_hs_reconstruction(U1, Û1, ch; label = "training object 1", savefile)
    nC = size(U1, 3)
    nF = length(ch.freqs)
    relerr(u, û) = norm(u .- û) / norm(u)
    pct(e) = "$(round(100e, digits = 1))%"
    fig, axes = subplots(2, nC; figsize = (1.6 * nC + 1, 3.8), squeeze = false)
    fig.subplots_adjust(hspace = 0.15)
    vmax = max(maximum(U1), maximum(Û1))
    for c in 1:nC
        iF, iZ = mod1(c, nF), cld(c, nF)
        for (row, A) in enumerate((U1, Û1))
            ax = axes[row - 1, c - 1]
            ax.imshow(A[:, :, c]; vmin = 0, vmax, cmap = "inferno")
            ax.tick_params(left = false, bottom = false, labelleft = false, labelbottom = false)
        end
        axes[0, c - 1].set_title("$(round(ch.λ_μm[iF], digits = 2)) μm\n$(round(ch.z_μm[iZ] / 1e4, sigdigits = 3)) cm"; fontsize = 7)
        axes[1, c - 1].set_xlabel(pct(relerr(U1[:, :, c], Û1[:, :, c])); fontsize = 8)
    end
    axes[0, 0].set_ylabel("truth"); axes[1, 0].set_ylabel("reconstruction")
    fig.suptitle("$label: error $(pct(relerr(U1, Û1))) (all channels)\n" *
                 "error = ‖u − û‖ / ‖u‖; per channel below each column (the overall error is about their RMS)"; fontsize = 8, y = 1.04)
    fig.savefig(savefile; dpi = 150, bbox_inches = "tight")
    plotclose()
end

"""
    hyperspectral_reconstruct(model, geoms, u, α; ξ = nothing, noise_scale = 0.0, cg_reltol, cg_maxiter)

The Tikhonov reconstruction Û = (AᵀA + αI)⁻¹ Aᵀ y of the channel object u (objN x objN x n_channels,
on the model's device) from its image y = A u (+ noise_scale · mean(A u) · ξ, as in training) through
the lens geoms. Leaves the model's kernels at geoms.
"""
function hyperspectral_reconstruct(model, geoms, u, α; ξ = nothing, noise_scale = 0.0, cg_reltol, cg_maxiter)
    gpu_compute_fftPSFs!(model.pm, model.gim, geoms)
    ops = hyperspectral_ops(model.gim)
    y = ops.fwd(u)
    (ξ !== nothing && noise_scale != 0) && (y = y .+ (noise_scale * sum(y) / length(y)) .* ξ)
    Û, _, _ = hyperspectral_cg(x -> ops.adj(ops.fwd(x)) .+ α .* x, ops.adj(y); reltol = cg_reltol, maxiter = cg_maxiter)
    Û
end

"""
    hyperspectral_digit_objects(objN, n_channels; supersample = 4)

The numbers 1, 2, ..., n_channels, one per channel: an objN x objN x n_channels array, 1 on the
number's strokes and 0 elsewhere (anti-aliased edges in between), drawn with matplotlib in bold
DejaVu Sans at the same size in every channel. Row 1 is the top of the number (as imshow shows it).
"""
function hyperspectral_digit_objects(objN, n_channels; supersample = 4)
    n = objN * supersample
    fontsize = n_channels >= 10 ? 44 : 58   # points on a 1-inch (72-point) canvas: the widest number fills about 85% of the width
    U = zeros(objN, objN, n_channels)
    for c in 1:n_channels
        fig = figure(figsize = (1, 1), dpi = n)
        fig.patch.set_facecolor("black")
        fig.text(0.5, 0.5, string(c); color = "white", fontsize, fontweight = "bold", family = "DejaVu Sans",
                 ha = "center", va = "center")
        fig.canvas.draw()
        rgba = pyconvert(Array{UInt8, 3}, numpy[].asarray(fig.canvas.buffer_rgba()))   # (rows, cols, 4)
        plotclose()
        size(rgba, 1) == n && size(rgba, 2) == n || error("digit canvas is $(size(rgba)), expected $n x $n")
        hi = Float64.(rgba[:, :, 1]) ./ 255
        U[:, :, c] = [sum(@view hi[(i - 1) * supersample + 1:i * supersample, (j - 1) * supersample + 1:j * supersample]) / supersample^2
                      for i in 1:objN, j in 1:objN]
    end
    U
end

"""
    hyperspectral_digits_figure(model, geoms, α; noise_scale = 0.0, seed = 1, cg_reltol, cg_maxiter, label = "", savefile)

A readable picture of what the lens geoms (any lens: hyperspectral, a baseline, an end-to-end design)
does with this channel reconstruction: the numbers 1..n_channels, one per channel
(hyperspectral_digit_objects), imaged with noise (noise_scale, seeded) and reconstructed at α.
Two rows (truth, reconstruction), numbers dark on white; the error ‖u − û‖ / ‖u‖ per channel under
each column and overall in the title. Returns (; U, Û, error, channel_errors).
"""
function hyperspectral_digits_figure(model, geoms, α; noise_scale = 0.0, seed = 1, cg_reltol, cg_maxiter, label = "", savefile)
    ch = model.ch
    nC = length(ch.freqs) * length(ch.zcoords)
    nF = length(ch.freqs)
    U = hyperspectral_digit_objects(model.gim.objN, nC)
    to_device(A) = copyto!(similar(model.gim.padbuf, Float64, size(A)), A)
    ξ = randn(Xoshiro(seed), model.gim.imgN, model.gim.imgN)
    Û = Array(hyperspectral_reconstruct(model, geoms, to_device(U), α; ξ = to_device(ξ), noise_scale, cg_reltol, cg_maxiter))
    relerr(u, û) = norm(u .- û) / norm(u)
    pct(e) = "$(round(100e, digits = 1))%"
    channel_errors = [relerr(U[:, :, c], Û[:, :, c]) for c in 1:nC]
    err = relerr(U, Û)
    fig, axes = subplots(2, nC; figsize = (1.15 * nC + 0.6, 2.8), squeeze = false)
    fig.subplots_adjust(hspace = 0.15)
    for c in 1:nC
        iF, iZ = mod1(c, nF), cld(c, nF)
        for (row, A) in enumerate((U, Û))
            ax = axes[row - 1, c - 1]
            ax.imshow(A[:, :, c]; vmin = 0, vmax = 1, cmap = "gray_r")
            ax.tick_params(left = false, bottom = false, labelleft = false, labelbottom = false)
            for s in ("top", "bottom", "left", "right"); ax.spines[s].set_color("tab:orange"); end
        end
        axes[0, c - 1].set_title("$(round(ch.λ_μm[iF], digits = 2)) μm\n$(round(ch.z_μm[iZ] / 1e4, sigdigits = 3)) cm"; fontsize = 7)
        axes[1, c - 1].set_xlabel(pct(channel_errors[c]); fontsize = 8)
    end
    axes[0, 0].set_ylabel("truth"); axes[1, 0].set_ylabel("recon.")
    noise_text = noise_scale == 0 ? "no noise" : "$(round(100noise_scale, sigdigits = 3))% noise"
    fig.suptitle("$(isempty(label) ? "" : label * ": ")numbers 1–$nC, one per channel, $noise_text, α = $(round(α, sigdigits = 4)); " *
                 "error $(pct(err)) (all channels), per channel below each column\n" *
                 "not like the training objects (numbers on a 0 background), so these errors are not comparable to the test loss";
                 fontsize = 8, y = 1.06)
    fig.savefig(savefile; dpi = 150, bbox_inches = "tight")
    plotclose()
    (; U, Û, error = err, channel_errors)
end

"""
    design_hyperspectral_lens_gpu(php, imghp, spec::HyperspectralLens, PSF_scale; device = CuArray, ntest = 16, ...)

Designs the hyperspectral lens `spec` from the uniform lens (LD_MMA, E2E_Julia's loss on noisy
training images; with spec.optimize_α, over [pillar widths; log α]) and saves
inversedesign/hyperspectral_lens_<datetime>/: results.jld2 (geoms_opt_flat, α_opt, histories,
channels, design_settings, train/test losses), checkpoint.jld2 (best point so far, rewritten every
checkpoint_every evaluations or checkpoint_seconds), summary.txt (training and test loss, α),
geoms.png, loss_history.png (training and test), alpha_history.png, channel PSF mosaics
(initial, final) and reconstructions of training object 1 and test object 1 (initial, final).
The test loss is on ntest fresh objects and noise draws (seed spec.seed + 1000), at evaluation 1
and every test_every evaluations (the current point, at its α) and at the final lens -- a check
that the design did not fit its fixed training objects and noise draws.
"""
function design_hyperspectral_lens_gpu(php, imghp, spec::HyperspectralLens, PSF_scale; device = CuArray, verbose = true, ntest = 16,
                                       log_every = 10, checkpoint_every = 50, test_every = checkpoint_every, checkpoint_seconds = 1800.0,
                                       zchunk = spec.n_depths)
    datetime = now()
    root = ensure_inversedesign_folder()
    run_folder = joinpath(root, "hyperspectral_lens_$(datetime)")
    mkdir(run_folder)
    model = hyperspectral_model(php, imghp, spec.n_freqs, spec.n_depths, PSF_scale; device, zchunk)
    ch = model.ch
    design_settings = hyperspectral_design_settings(spec, ch, PSF_scale)
    verbose && @info "Designing hyperspectral lens (GPU)" run_folder spec λ_μm = ch.λ_μm z_μm = ch.z_μm PSF_scale
    Nuc = php.num_unit_cells
    nC = length(ch.freqs) * length(ch.zcoords)
    to_device(A) = copyto!(similar(model.gim.padbuf, Float64, size(A)), A)
    train = hyperspectral_training_set(imghp.objN, imghp.imgN, nC, spec.ntrain; seed = spec.seed, spec.blur_px)
    test = hyperspectral_training_set(imghp.objN, imghp.imgN, nC, ntest; seed = spec.seed + 1000, spec.blur_px)
    U_device, ξ_device = to_device(train.U), to_device(train.ξ)
    Ut_device, ξt_device = to_device(test.U), to_device(test.ξ)
    cg = (; cg_reltol = spec.cg_reltol, cg_maxiter = spec.cg_maxiter)
    noise = (; noise_scale = spec.noise_scale)
    test_loss(geoms, α) = hyperspectral_loss_and_gradient(model, geoms, Ut_device, α; ξ = ξt_device, noise..., gradient = false, cg...).loss
    test_loss_evals, test_loss_history = Int[], Float64[]

    # MMA variables: the pillar widths, then (optimize_α) log α
    geoms_init_flat = vec(initialize_geoms(php, "uniform"))
    nα = spec.optimize_α ? 1 : 0
    x_init = spec.optimize_α ? [geoms_init_flat; log(spec.α)] : copy(geoms_init_flat)
    α_of(x) = spec.optimize_α ? exp(x[end]) : spec.α
    geoms_of(x) = reshape(x[1:Nuc^2], Nuc, Nuc)   # a copy: a lazy view can't be copied to the GPU

    loss_history, α_history, eval_seconds_history = Float64[], Float64[], Float64[]
    cg_iterations_history, cg_residual_history = Vector{Int}[], Vector{Float64}[]
    best = (; loss = Inf, x = copy(x_init), eval = 0)
    t_start = time()
    last_checkpoint = Ref(time())

    write_checkpoint() = begin
        tmp = joinpath(run_folder, "checkpoint.jld2.tmp")
        jldsave(tmp; geoms_best_flat = best.x[1:Nuc^2], α_best = α_of(best.x), loss_best = best.loss, loss_best_eval = best.eval,
            evaluations = length(loss_history), elapsed_seconds = time() - t_start,
            loss_history, α_history, eval_seconds_history, cg_iterations_history, cg_residual_history,
            test_loss_evals, test_loss_history, ntest, channels = ch, php, imghp, PSF_scale, design_settings, datetime)
        mv(tmp, joinpath(run_folder, "checkpoint.jld2"); force = true)
        last_checkpoint[] = time()
    end

    function objective(x, grad)
        t0 = time()
        α = α_of(x)
        out = hyperspectral_loss_and_gradient(model, geoms_of(x), U_device, α; ξ = ξ_device, noise..., gradient = length(grad) > 0, cg...)
        if length(grad) > 0
            grad[1:Nuc^2] .= vec(out.∇geoms)
            spec.optimize_α && (grad[end] = out.dloss_dα * α)   # ∂/∂log α
        end
        push!(loss_history, out.loss); push!(α_history, α); push!(eval_seconds_history, time() - t0)
        push!(cg_iterations_history, out.cg_iterations); push!(cg_residual_history, out.cg_residual)
        n = length(loss_history)
        out.loss < best.loss && (best = (; loss = out.loss, x = copy(x), eval = n))
        tested = n == 1 || n % test_every == 0
        tested && (push!(test_loss_evals, n); push!(test_loss_history, test_loss(geoms_of(x), α)))
        if verbose && (n % log_every == 0 || n == 1)
            println("eval $n  loss = $(out.loss)  best = $(best.loss)  α = $α  CG iterations max = $(maximum(out.cg_iterations))  ",
                    tested ? "test loss = $(test_loss_history[end])  " : "",
                    "s = $(round(eval_seconds_history[end], digits = 2))  elapsed s = $(round(time() - t_start, digits = 1))")
            flush(stdout)
        end
        (n % checkpoint_every == 0 || time() - last_checkpoint[] > checkpoint_seconds) && write_checkpoint()
        out.loss
    end

    opt = Opt(:LD_MMA, Nuc^2 + nα)
    logα_halfwidth = spec.α_decades * log(10)
    opt.lower_bounds = [fill(php.pillar_width_lb, Nuc^2); fill(log(spec.α) - logα_halfwidth, nα)]
    opt.upper_bounds = [fill(php.pillar_width_ub, Nuc^2); fill(log(spec.α) + logα_halfwidth, nα)]
    opt.min_objective = objective
    opt.xtol_rel = spec.xtol_rel
    opt.maxeval = spec.maxeval
    design_seconds = @elapsed (_, _, return_value) = NLopt.optimize(opt, x_init)
    write_checkpoint()
    verbose && @info "Done designing hyperspectral lens" design_seconds return_value best.loss best.eval α_best = α_of(best.x)

    # the best evaluated point (MMA's returned point is the best feasible one, so these agree)
    geoms_opt_flat = best.x[1:Nuc^2]
    α_opt = α_of(best.x)
    loss_opt = best.loss

    # held-out check: fresh objects and noise draws, initial lens (evaluation 1) and final lens, each at its own α
    test_loss_initial = test_loss_history[1]
    test_loss_final = best.eval in test_loss_evals ? test_loss_history[findfirst(==(best.eval), test_loss_evals)] :
                      test_loss(geoms_of(best.x), α_opt)
    verbose && @info "Train / test loss" train_initial = loss_history[1] train_final = loss_opt test_loss_initial test_loss_final ntest

    results_file = joinpath(run_folder, "results.jld2")
    jldsave(results_file; geoms_opt_flat, α_opt, loss_opt, return_value = string(return_value), loss_history, α_history,
        eval_seconds_history, cg_iterations_history, cg_residual_history, test_loss_initial, test_loss_final, ntest,
        test_loss_evals, test_loss_history, best_eval = best.eval,
        channels = ch, php, imghp, PSF_scale, design_settings, datetime, design_seconds, objective_history = loss_history)
    device === CuArray && _write_backend_note(run_folder)
    summary = _hs_summary_text(; run_folder, spec, ntest, return_value, n_evals = length(loss_history), best_eval = best.eval, α_opt,
        train_initial = loss_history[1], train_final = loss_opt, test_loss_initial, test_loss_final, design_seconds)
    write(joinpath(run_folder, "summary.txt"), summary)

    plot_geoms(geoms_opt_flat, php; savefile = joinpath(run_folder, "geoms.png"))
    _plot_hs_loss_history(loss_history, test_loss_evals, test_loss_history, best.eval, test_loss_final, spec.ntrain, ntest;
        savefile = joinpath(run_folder, "loss_history.png"))
    if spec.optimize_α
        fig, ax = subplots(figsize = (6, 4))
        ax.semilogy(α_history); ax.set_xlabel("evaluation"); ax.set_ylabel("α")
        ax.set_title("Tikhonov weight (optimized with the lens)"; fontsize = 10); ax.grid(true; which = "both", alpha = 0.3)
        fig.savefig(joinpath(run_folder, "alpha_history.png"); dpi = 150, bbox_inches = "tight")
        plotclose()
    end
    for (tag, gflat, α) in (("initial", geoms_init_flat, spec.α), ("final", geoms_opt_flat, α_opt))
        geoms = reshape(gflat, Nuc, Nuc)
        PSFs = _hs_PSF_grid(model, geoms)
        for (suffix, view) in (("crop48", (; crop = 48, bin = 1)), ("full", (; crop = typemax(Int), bin = 4)))
            plot_PSFs_mosaic(PSFs, ch.zcoords, ch.freqs, php; view...,
                title = "hyperspectral channel PSFs, $tag lens, PSF_scale = $(round(PSF_scale, sigdigits = 4))",
                savefile = joinpath(run_folder, "PSFs_$(tag)_$(suffix).png"))
        end
        # training object 1 and test object 1, each reconstructed from its noisy image
        for (set, label, Us, ξs) in (("train", "training object 1", U_device, ξ_device),
                                     ("test", "test object 1 (not used in training)", Ut_device, ξt_device))
            u = Us[:, :, :, 1]
            Û = hyperspectral_reconstruct(model, geoms, u, α; ξ = ξs[:, :, 1], noise..., cg...)
            _plot_hs_reconstruction(Array(u), Array(Û), ch; label = "$label, $tag lens",
                savefile = joinpath(run_folder, "reconstruction_$(tag)_$(set).png"))
        end
        hyperspectral_digits_figure(model, geoms, α; noise..., seed = spec.seed + 2000, cg...,
            label = "$tag lens", savefile = joinpath(run_folder, "digits_$(tag).png"))
    end
    verbose && @info "Saved results" results_file
    (; results_file, run_folder, loss_opt, α_opt, geoms_opt_flat, return_value, loss_history, α_history,
       test_loss_initial, test_loss_final, test_loss_evals, test_loss_history, summary, design_settings, channels = ch)
end
