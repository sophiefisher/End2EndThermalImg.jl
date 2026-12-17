# GPU version of design_monochromatic_lens (src/inversedesign.jl): same problem, same optimizer
# setup, same saved run folder -- so find_matching_monochromatic_design / load_geoms /
# geoms_init_type = "monochromatic" treat GPU- and CPU-designed lenses identically.
#
# Problem (unchanged): maximize the centre pixel of the PSF at the centre frequency and the centre
# PSF depth, over geoms within the pillar-width bounds, with LD_MMA; PSF_scale chosen so the
# objective at the initial geoms equals target_objective.
#
# What changes: the PSF and its gradient come from a one-(freq, z)-pair GPUPSFModel
# (gpu_far_fields! / gpu_PSFs / gpu_Δgeoms_from_ΔPSF, src/gpu_psf.jl) instead of Zygote through
# get_PSF_at_freq_and_z. The objective is the PSF at one pixel, so its gradient is the PSF adjoint
# applied to a one-hot ΔPSF. NLopt (MMA over num_unit_cells^2 variables) stays on the CPU; each
# evaluation uploads geoms and downloads the gradient.

# One-(freq, z)-pair model for the centre frequency and centre PSF depth -- the pair the
# monochromatic design optimizes. Returns (; pm, center_freq, center_zcoord).
function gpu_monochromatic_lens_model(php::PhysicsHyperParams, imghp::ImagingHyperParams; device = CuArray)
    PSF_zcoords = get_PSF_zcoords(imghp)
    center_zcoord = PSF_zcoords[cld(length(PSF_zcoords), 2)]
    freqs = get_freq_chebpoints(php)
    center_freq_idx = cld(length(freqs), 2)
    center_freq = freqs[center_freq_idx]
    surrogate = load_surrogate_model_at_freq(php, center_freq_idx)
    plans_n2f, _ = get_fft_plans(php, imghp)
    n2f_kernel = get_n2f_kernel(center_freq, plans_n2f[1], php, imghp)
    pm = gpu_psf_model([surrogate], [n2f_kernel], [center_freq], php, imghp, 1.0;
                       device, zchunk = 1, zcoords = [center_zcoord])
    (; pm, center_freq, center_zcoord)
end

# Objective (the centre PSF pixel) at geoms, and optionally its gradient w.r.t. geoms (host Matrix),
# at the model's current PSF_scale.
function gpu_monochromatic_objective(pm::GPUPSFModel, geoms; gradient = true)
    gpu_far_fields!(pm, geoms)
    PSF = gpu_PSFs(pm)                       # psfN x psfN x 1
    c = cld(pm.psfN, 2)
    val = Array(view(PSF, c:c, c:c, 1:1))[1]
    gradient || return (val, nothing)
    ΔPSF = similar(PSF); fill!(ΔPSF, 0)
    view(ΔPSF, c:c, c:c, 1:1) .= 1.0
    (val, gpu_Δgeoms_from_ΔPSF(pm, ΔPSF))
end

function design_monochromatic_lens_gpu(php, imghp; geoms_init_type = "uniform", xtol_rel = 1e-8, maxeval = 500, iteration_print = 50,
                                       plot_PSFs = false, log_scale = true, verbose = true, target_objective = 1.0, device = CuArray)
    datetime = now()
    verbose && @info "Designing monochromatic lens (GPU)" datetime=datetime
    root = ensure_inversedesign_folder()
    run_name = "monochromatic_lens_$(datetime)"
    run_folder = joinpath(root, run_name)
    mkdir(run_folder)

    m = gpu_monochromatic_lens_model(php, imghp; device)
    pm, center_freq, center_zcoord = m.pm, m.center_freq, m.center_zcoord
    Nuc = php.num_unit_cells

    objective_history = Float64[]
    geoms_init_flat = initialize_geoms(php::PhysicsHyperParams, geoms_init_type)[:]

    # PSF_scale: same auto-choice as design_monochromatic_lens (the objective is exactly linear in it)
    reference_scale = 1.0
    gpu_set_PSF_scale!(pm, reference_scale)
    objective_at_reference_scale, _ = gpu_monochromatic_objective(pm, reshape(geoms_init_flat, Nuc, Nuc); gradient = false)
    PSF_scale = choose_PSF_scale(objective_at_reference_scale, reference_scale; target_mean = target_objective)
    verbose && @info "Auto-chose PSF_scale" PSF_scale objective_at_reference_scale
    gpu_set_PSF_scale!(pm, PSF_scale)

    function objective_wrapped(x, grad)
        val, g = gpu_monochromatic_objective(pm, reshape(x, Nuc, Nuc); gradient = length(grad) > 0)
        length(grad) > 0 && (grad .= vec(g))
        push!(objective_history, val)
        if verbose && length(objective_history) % iteration_print == 0
            @info "Iteration $(length(objective_history)): objective = $val"
        end
        val
    end

    opt = Opt(:LD_MMA, Nuc^2)
    opt.lower_bounds = fill(php.pillar_width_lb, Nuc^2)
    opt.upper_bounds = fill(php.pillar_width_ub, Nuc^2)
    opt.max_objective = objective_wrapped
    opt.xtol_rel = xtol_rel
    opt.maxeval = maxeval

    t = @elapsed (objective_opt, geoms_opt_flat, return_value) = NLopt.optimize(opt, geoms_init_flat)
    verbose && @info "Done designing monochromatic lens (GPU)" seconds = round(t, digits = 1)
    verbose && @info "Optimization results" objective_opt return_value

    # the settings that determine the design, so find_matching_monochromatic_design can match on
    # them (designs saved before this have none, and only match lookups that don't ask for settings)
    design_settings = (; geoms_init_type, xtol_rel, maxeval, target_objective)
    design_seconds = t
    results_file = joinpath(run_folder, "results.jld2")
    @save results_file objective_opt geoms_opt_flat return_value objective_history center_freq center_zcoord datetime php imghp PSF_scale design_settings design_seconds
    device === CuArray && _write_backend_note(run_folder)
    plot_geoms(geoms_opt_flat, php; savefile = "$(run_folder)/geoms.png")
    plot_objective_function_history(objective_history; savefile = "$(run_folder)/objective_history.png")
    if plot_PSFs
        # every (freq, z) PSF of the design, on the full GPU setup
        g = gpu_setup(php, imghp; device)
        gpu_set_PSF_scale!(g.pm, PSF_scale)
        PSFs = gpu_PSFs_at(g, unflatten_square_matrix(geoms_opt_flat))
        gpu_release!(g)
        PSF_zcoords = get_PSF_zcoords(imghp)
        center_zcoord_idx = cld(length(PSF_zcoords), 2)
        freqs = get_freq_chebpoints(php)
        vmin = minimum([minimum(PSF) for PSF in PSFs])
        vmax = maximum([maximum(PSF) for PSF in PSFs])
        for (z_idx, zcoord) in enumerate(PSF_zcoords)
            if z_idx == center_zcoord_idx
                extra_title = "[Design depth. index: $(z_idx)/$(length(PSF_zcoords))]"
                center_tag = "_center"
            else
                extra_title = "[index: $(z_idx)/$(length(PSF_zcoords))]"
                center_tag = ""
            end
            plot_PSFs_at_z(PSFs[:, z_idx], zcoord, freqs; savefile = "$(run_folder)/PSFs_z_$(zcoord)$(center_tag).png", vmin = vmin, vmax = vmax, extra_title = extra_title, log_scale = log_scale)
        end
    end

    verbose && @info "Saved results" file=results_file
    (; results_file, run_folder, objective_opt, geoms_opt_flat, return_value, objective_history, PSF_scale, design_settings)
end

# ---------------------------------------------------------------------------------------------
# Achromatic lens (the max-min analogue of the monochromatic design): maximize, over geoms, the
# minimum over every Chebyshev frequency f of the raw centre PSF pixel PSF_f(centre) at the centre
# PSF depth. Non-smooth, so in epigraph form with one extra variable t:
#     maximize t   subject to   t - PSF_f(centre; geoms) <= 0   for every f,
# over x = [vec(geoms); t], with LD_MMA (all nF constraints as one vector-valued NLopt
# constraint, so a single batched forward pass gives every frequency's value). t is the objective;
# at a converged design it equals the worst-case centre value min_f PSF_f(centre).

# All-frequency, one-depth (centre PSF depth) model. Returns (; pm, freqs, center_zcoord).
function gpu_achromatic_lens_model(php::PhysicsHyperParams, imghp::ImagingHyperParams; device = CuArray)
    PSF_zcoords = get_PSF_zcoords(imghp)
    center_zcoord = PSF_zcoords[cld(length(PSF_zcoords), 2)]
    freqs = get_freq_chebpoints(php)
    surrogates = load_surrogate_models(php)
    plans_n2f, _ = get_fft_plans(php, imghp)
    n2f_kernels = get_n2f_kernels(freqs, plans_n2f, php, imghp)
    pm = gpu_psf_model(surrogates, n2f_kernels, freqs, php, imghp, 1.0; device, zchunk = 1, zcoords = [center_zcoord])
    (; pm, freqs, center_zcoord)
end

# Centre PSF pixel of every frequency (host vector, length nF) at geoms and the model's current
# PSF_scale, and optionally their gradients w.r.t. geoms (host Nuc x Nuc x nF).
function gpu_achromatic_centers(pm::GPUPSFModel, geoms; gradient = true)
    gpu_far_fields!(pm, geoms)
    PSF = gpu_PSFs(pm)                       # psfN x psfN x nF (one depth)
    c = cld(pm.psfN, 2)
    vals = vec(Array(view(PSF, c:c, c:c, :)))
    gradient || return (vals, nothing)
    ΔPSF = similar(PSF); fill!(ΔPSF, 0)
    view(ΔPSF, c:c, c:c, :) .= 1.0           # one-hot at the centre pixel of every frequency's PSF
    (vals, gpu_Δgeoms_per_freq(pm, ΔPSF))
end

# The same as gpu_achromatic_centers, but with the gradients left on the device, for the GPU MMA:
# writes every frequency's centre value into vals (host) and, if jac !== nothing, -∂PSF_f(centre)/∂geoms
# into jac[1:Nuc^2, f] (a device matrix; the rest of jac is untouched).
function gpu_achromatic_centers_device!(vals, jac, pm::GPUPSFModel, geoms)
    gpu_far_fields!(pm, geoms)
    PSF = gpu_PSFs(pm)                       # psfN x psfN x nF (one depth)
    c = cld(pm.psfN, 2)
    vals .= vec(Array(view(PSF, c:c, c:c, :)))
    jac === nothing && return vals
    ΔPSF = similar(PSF); fill!(ΔPSF, 0)
    view(ΔPSF, c:c, c:c, :) .= 1.0           # one-hot at the centre pixel of every frequency's PSF
    zc = _to_device(pm, reshape(pm.zc, 1, 1, pm.nZ))
    Δg = similar(pm.x0)
    n = pm.Nuc^2
    for iF in 1:pm.nF
        fill!(Δg, 0)
        _add_Δgeoms_freq!(Δg, pm, ΔPSF, iF, zc)
        view(jac, 1:n, iF) .= .-vec(Δg)
    end
    vals
end

# optimizer: :gpu_mma (default) runs mma_minimize! (src/mma.jl, a port of NLopt's LD_MMA) with x,
# the gradients and MMA's per-variable work on the GPU; :nlopt runs NLopt's LD_MMA itself (whose
# dual subproblem, O(n x nF) per dual evaluation, runs single-threaded on the CPU: ~2.8 s per dual
# evaluation and 70-400 per design evaluation at 2048^2 unit cells). Same algorithm and settings;
# the two agree to rounding. design_settings records optimizer = "gpu_mma" for the GPU MMA, and
# nothing for NLopt (as before the GPU MMA existed), so the two never match each other's designs.
#
# Progress: with log_every > 0, every log_every-th constraint evaluation prints (and flushes) one line
# with t, the worst-case centre value, the GPU time of that evaluation (forward + per-frequency
# gradients) and the time spent inside MMA since the previous line (mostly its dual subproblem; for
# :gpu_mma also the number of dual evaluations). mma_verbosity > 0 prints MMA's own inner-iteration
# and dual messages (for :nlopt, NLopt's "verbosity" parameter, from C, flushed with the progress
# lines). dual_maxeval / dual_ftol_rel, if given, set MMA's dual-subproblem limits (NLopt defaults:
# 100000 and 1e-14); they are left at the defaults unless set, and recorded in design_settings only
# when set.
#
# Checkpoints: the results are only written when the optimization ends, so a run killed earlier (e.g.
# by the cluster's time limit) would otherwise leave nothing. With checkpoint_every > 0, the best
# feasible design evaluated so far (largest t with every constraint t - PSF_f(centre) <= ineq_tol,
# which is the point MMA keeps) and the histories are written to <run_folder>/checkpoint.jld2 every
# checkpoint_every evaluations or checkpoint_seconds, whichever comes first (only if there is a
# feasible point). find_matching_design only looks at results.jld2, so a checkpoint is never reused
# as a finished design by accident; load_achromatic_checkpoint reads one back.
function design_achromatic_lens_gpu(php, imghp; geoms_init_type = "uniform", xtol_rel = 1e-8, maxeval = 2000, ineq_tol = 1e-8,
                                    iteration_print = 50, verbose = true, target_objective = 1.0, device = CuArray,
                                    optimizer = :gpu_mma, log_every = 0, mma_verbosity = 0,
                                    dual_maxeval = nothing, dual_ftol_rel = nothing,
                                    checkpoint_every = 50, checkpoint_seconds = 1800)
    optimizer in (:gpu_mma, :nlopt) || throw(ArgumentError("optimizer must be :gpu_mma or :nlopt, got $(repr(optimizer))"))
    datetime = now()
    verbose && @info "Designing achromatic lens (GPU)" datetime=datetime
    root = ensure_inversedesign_folder()
    run_folder = joinpath(root, "achromatic_lens_$(datetime)")
    mkdir(run_folder)

    m = gpu_achromatic_lens_model(php, imghp; device)
    pm, freqs, center_zcoord = m.pm, m.freqs, m.center_zcoord
    Nuc, nF = php.num_unit_cells, length(freqs)
    n = Nuc^2
    geoms_init_flat = initialize_geoms(php::PhysicsHyperParams, geoms_init_type)[:]

    # PSF_scale: so the worst-case centre value at the initial geoms is target_objective (the
    # objective is exactly linear in it), the analogue of the monochromatic design's choice
    gpu_set_PSF_scale!(pm, 1.0)
    vals_ref, _ = gpu_achromatic_centers(pm, reshape(geoms_init_flat, Nuc, Nuc); gradient = false)
    PSF_scale = choose_PSF_scale(minimum(vals_ref), 1.0; target_mean = target_objective)
    verbose && @info "Auto-chose PSF_scale" PSF_scale worst_center_at_reference_scale = minimum(vals_ref)
    gpu_set_PSF_scale!(pm, PSF_scale)
    t_init = minimum(vals_ref) * PSF_scale

    objective_history = Float64[]        # t, at every objective evaluation
    worst_center_history = Float64[]     # min_f PSF_f(centre), at every constraint evaluation
    gpu_seconds_history = Float64[]      # GPU time of every constraint evaluation
    mma_seconds_history = Float64[]      # time inside MMA before every constraint evaluation
    dual_evaluations_history = Int[]     # (:gpu_mma) dual-function evaluations of every dual solve
    last_return = Ref(time())            # when our last callback returned to MMA
    mma_seconds = Ref(0.0)               # time inside MMA since the last constraint evaluation
    # best feasible point so far (for the checkpoints), and when the last checkpoint was written
    best_t = Ref(-Inf); best_eval = Ref(0); best_geoms_flat = Ref{Vector{Float64}}(Float64[])
    last_checkpoint_eval = Ref(0); last_checkpoint_time = Ref(time())
    checkpoint_file = joinpath(run_folder, "checkpoint.jld2")
    # settings as design_settings below records them (repeated so the checkpoint has them too)
    checkpoint_settings = (; geoms_init_type, xtol_rel, maxeval, ineq_tol, target_objective,
                             (optimizer === :gpu_mma ? (; optimizer = "gpu_mma") : (;))...,
                             (dual_maxeval === nothing ? (;) : (; dual_maxeval))...,
                             (dual_ftol_rel === nothing ? (;) : (; dual_ftol_rel))...)
    function write_checkpoint(k)
        isempty(best_geoms_flat[]) && return
        # local: design_settings is also a variable of the enclosing function, which a closure would rebind
        local geoms_best_flat, t_best, t_best_eval, evaluations, elapsed_seconds, design_settings
        geoms_best_flat = best_geoms_flat[]; t_best = best_t[]; t_best_eval = best_eval[]; evaluations = k
        elapsed_seconds = time() - t_start; design_settings = checkpoint_settings
        tmp = checkpoint_file * ".tmp"          # write then rename, so a kill mid-write leaves the previous checkpoint
        @save tmp geoms_best_flat t_best t_best_eval evaluations elapsed_seconds objective_history worst_center_history gpu_seconds_history mma_seconds_history dual_evaluations_history freqs center_zcoord datetime php imghp PSF_scale design_settings
        mv(tmp, checkpoint_file; force = true)
        last_checkpoint_eval[] = k; last_checkpoint_time[] = time()
        if log_every > 0
            println("checkpoint at eval ", k, ": best feasible t = ", t_best, " (eval ", t_best_eval, ") -> ", checkpoint_file)
            flush(stdout)
        end
    end
    if log_every > 0
        println("progress columns: evaluation, t, worst-case centre value, GPU s (this evaluation), MMA s (since the previous evaluation)",
                optimizer === :gpu_mma ? ", dual evaluations (this evaluation's dual solve)" : "", ", elapsed s")
        flush(stdout)
    end
    t_start = time()

    # bookkeeping shared by both optimizers' callbacks
    function record_objective(t_val)
        mma_seconds[] += time() - last_return[]
        push!(objective_history, t_val)
        if verbose && length(objective_history) % iteration_print == 0
            @info "Iteration $(length(objective_history)): t = $(t_val), worst-case centre value = $(isempty(worst_center_history) ? NaN : worst_center_history[end])"
        end
        last_return[] = time()
    end
    # get_geoms() returns this evaluation's geoms as a host vector (only called for a new best point)
    function record_constraints(t_val, vals, t_in, get_geoms)
        push!(worst_center_history, minimum(vals))
        if all(t_val .- vals .<= ineq_tol) && t_val > best_t[]
            best_t[] = t_val; best_eval[] = length(worst_center_history); best_geoms_flat[] = get_geoms()
        end
        gpu_s = time() - t_in
        push!(gpu_seconds_history, gpu_s)
        push!(mma_seconds_history, mma_seconds[])
        k = length(worst_center_history)
        if log_every > 0 && k % log_every == 0
            println("eval ", k, "  t = ", t_val, "  worst = ", minimum(vals), "  GPU s = ", round(gpu_s, digits = 2),
                    "  MMA s = ", round(mma_seconds[], digits = 2),
                    optimizer === :gpu_mma && !isempty(dual_evaluations_history) && k > 1 ? "  dual evals = $(dual_evaluations_history[end])" : "",
                    "  elapsed s = ", round(time() - t_start, digits = 1))
            flush(stdout)
        end
        if checkpoint_every > 0 && (k - last_checkpoint_eval[] >= checkpoint_every ||
                                    time() - last_checkpoint_time[] >= checkpoint_seconds)
            write_checkpoint(k)
        end
        mma_seconds[] = 0.0
        last_return[] = time()
    end

    if optimizer === :nlopt
        function objective(x, grad)
            if length(grad) > 0
                grad .= 0
                grad[end] = 1
            end
            record_objective(x[end])
            x[end]
        end

        # result[f] = t - PSF_f(centre) <= 0; grad[j, f] = ∂result[f]/∂x[j] (NLopt.jl's layout)
        function constraints(result, x, grad)
            t_in = time()
            mma_seconds[] += t_in - last_return[]
            mma_verbosity > 0 && Libc.flush_cstdio()   # MMA's C printouts so far
            geoms = reshape(x[1:n], Nuc, Nuc)   # a plain Matrix (copy): a reshaped view can't be uploaded to a CuArray without scalar indexing
            vals, G = gpu_achromatic_centers(pm, geoms; gradient = length(grad) > 0)
            result .= x[end] .- vals
            if length(grad) > 0
                for f in 1:nF
                    grad[1:n, f] .= .-vec(view(G, :, :, f))
                    grad[n+1, f] = 1
                end
            end
            record_constraints(x[end], vals, t_in, () -> x[1:n])
            nothing
        end

        opt = Opt(:LD_MMA, n + 1)
        opt.lower_bounds = [fill(php.pillar_width_lb, n); -Inf]
        opt.upper_bounds = [fill(php.pillar_width_ub, n); Inf]
        opt.max_objective = objective
        inequality_constraint!(opt, constraints, fill(ineq_tol, nF))
        opt.xtol_rel = xtol_rel
        opt.maxeval = maxeval
        mma_verbosity > 0 && (opt.params["verbosity"] = mma_verbosity)
        dual_maxeval === nothing || (opt.params["dual_maxeval"] = dual_maxeval)
        dual_ftol_rel === nothing || (opt.params["dual_ftol_rel"] = dual_ftol_rel)

        t = @elapsed (t_opt, x_opt, return_value) = NLopt.optimize(opt, [geoms_init_flat; t_init])
        mma_verbosity > 0 && Libc.flush_cstdio()
        geoms_opt_flat = x_opt[1:n]
    else
        # minimize -t (NLopt maximizes by minimizing the negated objective, the same thing)
        function objective_gpu(x, grad)
            t_val = only(Array(view(x, n+1:n+1)))
            fill!(grad, 0)
            view(grad, n+1:n+1) .= -1
            record_objective(t_val)
            -t_val
        end
        # vals[f] = t - PSF_f(centre) <= 0; jac[:, f] = its gradient (device)
        function constraints_gpu(vals, jac, x)
            t_in = time()
            mma_seconds[] += t_in - last_return[]
            t_val = only(Array(view(x, n+1:n+1)))
            centers = zeros(nF)
            gpu_achromatic_centers_device!(centers, jac, pm, reshape(x[1:n], Nuc, Nuc))
            view(jac, n+1:n+1, :) .= 1
            vals .= t_val .- centers
            record_constraints(t_val, centers, t_in, () -> Array(view(x, 1:n)))
            nothing
        end
        x = device([geoms_init_flat; t_init])
        lb = device([fill(php.pillar_width_lb, n); -Inf])
        ub = device([fill(php.pillar_width_ub, n); Inf])
        dual_kw = (; (dual_maxeval === nothing ? (;) : (; dual_maxeval))...,
                     (dual_ftol_rel === nothing ? (;) : (; dual_ftol_rel))...)
        t = @elapsed (minf, x, return_value, _) = mma_minimize!(objective_gpu, constraints_gpu, nF, x, lb, ub;
                                                                 maxeval, xtol_rel, tol = fill(ineq_tol, nF),
                                                                 verbosity = mma_verbosity, dual_kw...,
                                                                 on_dual = (count, _) -> push!(dual_evaluations_history, count))
        t_opt = -minf
        geoms_opt_flat = Array(x)[1:n]
    end
    mma_seconds_final = mma_seconds[] + (time() - last_return[])   # MMA time after the last evaluation
    center_values_final, _ = gpu_achromatic_centers(pm, reshape(geoms_opt_flat, Nuc, Nuc); gradient = false)
    worst_center_final = minimum(center_values_final)
    verbose && @info "Done designing achromatic lens (GPU)" seconds = round(t, digits = 1)
    verbose && @info "Optimization results" t_opt worst_center_final return_value

    # the settings that determine the design (find_matching_design matches on them)
    # (the dual-subproblem limits only when set, so designs at NLopt's defaults keep the same settings;
    # optimizer only for the GPU MMA, so NLopt designs keep the settings they had before it existed)
    design_settings = checkpoint_settings
    design_seconds = t
    objective_opt = t_opt
    results_file = joinpath(run_folder, "results.jld2")
    @save results_file objective_opt geoms_opt_flat return_value objective_history worst_center_history center_values_final worst_center_final freqs center_zcoord datetime php imghp PSF_scale design_settings design_seconds gpu_seconds_history mma_seconds_history mma_seconds_final dual_evaluations_history
    device === CuArray && _write_backend_note(run_folder)
    plot_geoms(geoms_opt_flat, php; savefile = "$(run_folder)/geoms.png")
    plot_objective_function_history(objective_history; savefile = "$(run_folder)/objective_history.png")

    verbose && @info "Saved results" file=results_file
    (; results_file, run_folder, objective_opt, geoms_opt_flat, return_value, objective_history, worst_center_final, PSF_scale, design_settings,
       gpu_seconds_history, mma_seconds_history, mma_seconds_final, dual_evaluations_history)
end

# Reads <run_folder>/checkpoint.jld2 written by design_achromatic_lens_gpu (see its comment) as a
# NamedTuple: geoms_best_flat (the best feasible design so far), t_best, t_best_eval, evaluations,
# elapsed_seconds, the histories, php, imghp, PSF_scale, design_settings, ...
function load_achromatic_checkpoint(run_folder)
    d = JLD2.load(joinpath(run_folder, "checkpoint.jld2"))
    NamedTuple{Tuple(Symbol.(keys(d)))}(Tuple(values(d)))
end
