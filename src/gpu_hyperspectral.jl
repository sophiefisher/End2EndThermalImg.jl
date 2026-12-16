# Hyperspectral baseline lens: a metasurface designed end to end to reconstruct a cube of independent
# (frequency, depth) channels, as in the E2E_Julia code (github.com/zlin-opt/E2E_Julia, End2End.jl),
# but with this package's physics, so the comparison with our thermal designs is like for like.
#
# Kept from E2E_Julia (the reconstruction and the loss -- unchanged algorithm):
#   - object: a cube U[x, y, c] of non-negative intensities, channel c a discrete (frequency, depth);
#     image = Σ_c PSF_c ⊛ U_c (incoherent point sources), no noise
#   - reconstruction: Tikhonov, Û = (AᵀA + αI)⁻¹ AᵀA U, solved by conjugate gradients, α fixed
#   - loss: mean over the training objects of ‖U - Û‖ / ‖U‖
#   - gradient: the adjoint of their G2Û! rrule (Û2G! / y∂GᵀGx) -- with R = U - Û and
#     Λ = (AᵀA + αI)⁻¹ ∂ℓ/∂Û,  ∂ℓ = ⟨Λ, ∂(AᵀA) R⟩ = ⟨∂A Λ, A R⟩ + ⟨A Λ, ∂A R⟩
#   - optimizer: NLopt LD_MMA over the pillar widths, within their bounds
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
hyperspectral_training_objects(objN, n_channels, ntrain; seed) = rand(Xoshiro(seed), objN, objN, n_channels, ntrain)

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
    hyperspectral_loss_and_ΔPSF(ops, U, α; gradient = true, cg_reltol, cg_maxiter)

E2E_Julia's loss (mean relative reconstruction error over the training objects U[:, :, :, i]) and,
with gradient = true, ∂loss/∂PSF. Returns (; loss, ΔPSF, cg_iterations, cg_residual) -- the CG
counts/residuals of every solve (2 per object with the gradient: reconstruction, adjoint).
"""
function hyperspectral_loss_and_ΔPSF(ops, U, α; gradient = true, cg_reltol, cg_maxiter)
    ntrain = size(U, 4)
    applyM(x) = ops.adj(ops.fwd(x)) .+ α .* x
    ΔPSF = gradient ? ops.new_ΔPSF() : nothing
    loss = 0.0
    cg_iterations, cg_residual = Int[], Float64[]
    for i in 1:ntrain
        u = U[:, :, :, i]
        Û, it, res = hyperspectral_cg(applyM, ops.adj(ops.fwd(u)); reltol = cg_reltol, maxiter = cg_maxiter)
        push!(cg_iterations, it); push!(cg_residual, res)
        R = u .- Û
        nR, nU = sqrt(dot(R, R)), sqrt(dot(u, u))
        loss += nR / nU / ntrain
        gradient || continue
        # ∂ℓ/∂Û = -R / (‖R‖ ‖U‖ ntrain)
        Λ, it, res = hyperspectral_cg(applyM, R .* (-1 / (nR * nU * ntrain)); reltol = cg_reltol, maxiter = cg_maxiter)
        push!(cg_iterations, it); push!(cg_residual, res)
        ops.psf_cot!(ΔPSF, ops.fwd(R), Λ)
        ops.psf_cot!(ΔPSF, ops.fwd(Λ), R)
    end
    (; loss, ΔPSF, cg_iterations, cg_residual)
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
    hyperspectral_loss_and_gradient(model, geoms, U_device, α; gradient = true, cg_reltol, cg_maxiter)

Loss at geoms (host matrix) for the training cube U_device (on the model's device) and, with
gradient = true, ∂loss/∂geoms (host matrix). Returns (; loss, ∇geoms, cg_iterations, cg_residual).
"""
function hyperspectral_loss_and_gradient(model, geoms, U_device, α; gradient = true, cg_reltol, cg_maxiter)
    gpu_compute_fftPSFs!(model.pm, model.gim, geoms)
    out = hyperspectral_loss_and_ΔPSF(hyperspectral_ops(model.gim), U_device, α; gradient, cg_reltol, cg_maxiter)
    ∇geoms = gradient ? gpu_Δgeoms_from_ΔPSF(model.pm, out.ΔPSF) : nothing
    (; out.loss, ∇geoms, out.cg_iterations, out.cg_residual)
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
    hyperspectral_α_sweep(model, geoms, U_device, αs; cg_reltol, cg_maxiter)

Loss at fixed geoms for each α (no gradient) -- for choosing a design's fixed α at the starting lens.
Returns (; α = αs, loss, cg_iterations_max).
"""
function hyperspectral_α_sweep(model, geoms, U_device, αs; cg_reltol, cg_maxiter, verbose = true)
    gpu_compute_fftPSFs!(model.pm, model.gim, geoms)
    ops = hyperspectral_ops(model.gim)
    losses, itmax = Float64[], Int[]
    for α in αs
        out = hyperspectral_loss_and_ΔPSF(ops, U_device, α; gradient = false, cg_reltol, cg_maxiter)
        push!(losses, out.loss); push!(itmax, maximum(out.cg_iterations))
        verbose && println("α = $α   loss = $(out.loss)   CG iterations (max over objects) = $(itmax[end])")
    end
    (; α = collect(αs), loss = losses, cg_iterations_max = itmax)
end

# ---------------------------------------------------------------------------------------------
# the design

# Settings that determine a design (matched as a whole by find_matching_hyperspectral_design).
function hyperspectral_design_settings(s::HyperspectralLens, ch, PSF_scale)
    (; s.n_freqs, s.n_depths, s.α, s.ntrain, s.seed, s.maxeval, s.xtol_rel, s.cg_reltol, s.cg_maxiter,
       design_start = "uniform", training_objects = "uniform [0, 1]", PSF_scale,
       λ_μm = collect(ch.λ_μm), z_μm = collect(ch.z_μm))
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

# Truth vs reconstruction of one training object, every channel: two rows of n_channels panels
# (rows: truth, reconstruction; one colour scale for all).
function _plot_hs_reconstruction(U1, Û1, ch, loss1; savefile)
    nC = size(U1, 3)
    nF = length(ch.freqs)
    fig, axes = subplots(2, nC; figsize = (1.6 * nC + 1, 3.6), squeeze = false)
    vmax = max(maximum(U1), maximum(Û1))
    for c in 1:nC
        iF, iZ = mod1(c, nF), cld(c, nF)
        for (row, A) in enumerate((U1, Û1))
            ax = axes[row - 1, c - 1]
            ax.imshow(A[:, :, c]; vmin = 0, vmax, cmap = "inferno")
            ax.tick_params(left = false, bottom = false, labelleft = false, labelbottom = false)
        end
        axes[0, c - 1].set_title("$(round(ch.λ_μm[iF], digits = 2)) μm\n$(round(ch.z_μm[iZ] / 1e4, sigdigits = 3)) cm"; fontsize = 7)
    end
    axes[0, 0].set_ylabel("truth"); axes[1, 0].set_ylabel("reconstruction")
    fig.suptitle("training object 1: relative error $(round(loss1, sigdigits = 3))"; fontsize = 9)
    fig.savefig(savefile; dpi = 150, bbox_inches = "tight")
    plotclose()
end

"""
    design_hyperspectral_lens_gpu(php, imghp, spec::HyperspectralLens, PSF_scale; device = CuArray, ...)

Designs the hyperspectral lens `spec` from the uniform lens (LD_MMA, E2E_Julia's loss) and saves
inversedesign/hyperspectral_lens_<datetime>/: results.jld2 (geoms_opt_flat, histories, channels,
design_settings), checkpoint.jld2 (best geoms so far, rewritten every checkpoint_every evaluations
or checkpoint_seconds), geoms.png, loss_history.png, channel PSF mosaics (initial, final) and a
training-object reconstruction (initial, final).
"""
function design_hyperspectral_lens_gpu(php, imghp, spec::HyperspectralLens, PSF_scale; device = CuArray, verbose = true,
                                       log_every = 10, checkpoint_every = 50, checkpoint_seconds = 1800.0, zchunk = spec.n_depths)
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
    U = hyperspectral_training_objects(imghp.objN, nC, spec.ntrain; seed = spec.seed)
    U_device = copyto!(similar(model.gim.padbuf, Float64, size(U)), U)
    cg = (; cg_reltol = spec.cg_reltol, cg_maxiter = spec.cg_maxiter)

    geoms_init_flat = vec(initialize_geoms(php, "uniform"))
    loss_history, eval_seconds_history = Float64[], Float64[]
    cg_iterations_history, cg_residual_history = Vector{Int}[], Vector{Float64}[]
    best = (; loss = Inf, geoms_flat = copy(geoms_init_flat), eval = 0)
    t_start = time()
    last_checkpoint = Ref(time())

    write_checkpoint() = begin
        tmp = joinpath(run_folder, "checkpoint.jld2.tmp")
        jldsave(tmp; geoms_best_flat = best.geoms_flat, loss_best = best.loss, loss_best_eval = best.eval,
            evaluations = length(loss_history), elapsed_seconds = time() - t_start,
            loss_history, eval_seconds_history, cg_iterations_history, cg_residual_history,
            channels = ch, php, imghp, PSF_scale, design_settings, datetime)
        mv(tmp, joinpath(run_folder, "checkpoint.jld2"); force = true)
        last_checkpoint[] = time()
    end

    function objective(x, grad)
        t0 = time()
        out = hyperspectral_loss_and_gradient(model, reshape(x, Nuc, Nuc), U_device, spec.α; gradient = length(grad) > 0, cg...)
        length(grad) > 0 && (grad .= vec(out.∇geoms))
        push!(loss_history, out.loss); push!(eval_seconds_history, time() - t0)
        push!(cg_iterations_history, out.cg_iterations); push!(cg_residual_history, out.cg_residual)
        n = length(loss_history)
        out.loss < best.loss && (best = (; loss = out.loss, geoms_flat = copy(x), eval = n))
        if verbose && (n % log_every == 0 || n == 1)
            println("eval $n  loss = $(out.loss)  best = $(best.loss)  CG iterations max = $(maximum(out.cg_iterations))  ",
                    "s = $(round(eval_seconds_history[end], digits = 2))  elapsed s = $(round(time() - t_start, digits = 1))")
            flush(stdout)
        end
        (n % checkpoint_every == 0 || time() - last_checkpoint[] > checkpoint_seconds) && write_checkpoint()
        out.loss
    end

    opt = Opt(:LD_MMA, Nuc^2)
    opt.lower_bounds = fill(php.pillar_width_lb, Nuc^2)
    opt.upper_bounds = fill(php.pillar_width_ub, Nuc^2)
    opt.min_objective = objective
    opt.xtol_rel = spec.xtol_rel
    opt.maxeval = spec.maxeval
    design_seconds = @elapsed (loss_opt, geoms_opt_flat, return_value) = NLopt.optimize(opt, geoms_init_flat)
    write_checkpoint()
    verbose && @info "Done designing hyperspectral lens" design_seconds loss_opt return_value best.loss best.eval

    # the best evaluated point (MMA's returned point is the best feasible one, so these agree)
    geoms_opt_flat = best.geoms_flat
    loss_opt = best.loss
    results_file = joinpath(run_folder, "results.jld2")
    jldsave(results_file; geoms_opt_flat, loss_opt, return_value = string(return_value), loss_history, eval_seconds_history,
        cg_iterations_history, cg_residual_history, channels = ch, php, imghp, PSF_scale, design_settings, datetime, design_seconds,
        objective_history = loss_history)
    device === CuArray && _write_backend_note(run_folder)

    plot_geoms(geoms_opt_flat, php; savefile = joinpath(run_folder, "geoms.png"))
    plot_objective_function_history(loss_history; savefile = joinpath(run_folder, "loss_history.png"))
    for (tag, gflat) in (("initial", geoms_init_flat), ("final", geoms_opt_flat))
        geoms = reshape(gflat, Nuc, Nuc)
        PSFs = _hs_PSF_grid(model, geoms)
        for (suffix, view) in (("crop48", (; crop = 48, bin = 1)), ("full", (; crop = typemax(Int), bin = 4)))
            plot_PSFs_mosaic(PSFs, ch.zcoords, ch.freqs, php; view...,
                title = "hyperspectral channel PSFs, $tag lens, PSF_scale = $(round(PSF_scale, sigdigits = 4))",
                savefile = joinpath(run_folder, "PSFs_$(tag)_$(suffix).png"))
        end
        gpu_compute_fftPSFs!(model.pm, model.gim, geoms)
        ops = hyperspectral_ops(model.gim)
        u = U_device[:, :, :, 1]
        Û, _, _ = hyperspectral_cg(x -> ops.adj(ops.fwd(x)) .+ spec.α .* x, ops.adj(ops.fwd(u)); reltol = spec.cg_reltol, maxiter = spec.cg_maxiter)
        R = u .- Û
        _plot_hs_reconstruction(Array(u), Array(Û), ch, sqrt(dot(R, R)) / sqrt(dot(u, u));
            savefile = joinpath(run_folder, "reconstruction_$(tag).png"))
    end
    verbose && @info "Saved results" results_file
    (; results_file, run_folder, loss_opt, geoms_opt_flat, return_value, loss_history, design_settings, channels = ch)
end
