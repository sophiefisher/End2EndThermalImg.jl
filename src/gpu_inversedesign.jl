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

# Progress: with log_every > 0, every log_every-th constraint evaluation prints (and flushes) one line
# with t, the worst-case centre value, the GPU time of that evaluation (forward + per-frequency
# gradients) and the time spent inside NLopt since the previous line (MMA's dual subproblem, on the
# CPU). mma_verbosity > 0 sets NLopt's MMA "verbosity" parameter (MMA's own inner-iteration and dual
# printouts, from C; flushed with the progress lines). dual_maxeval / dual_ftol_rel, if given, set
# MMA's dual-subproblem limits (NLopt defaults: 100000 and 1e-14); they are left at NLopt's defaults
# unless set, and recorded in design_settings only when set.
function design_achromatic_lens_gpu(php, imghp; geoms_init_type = "uniform", xtol_rel = 1e-8, maxeval = 2000, ineq_tol = 1e-8,
                                    iteration_print = 50, verbose = true, target_objective = 1.0, device = CuArray,
                                    log_every = 0, mma_verbosity = 0, dual_maxeval = nothing, dual_ftol_rel = nothing)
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
    nlopt_seconds_history = Float64[]    # time inside NLopt before every constraint evaluation
    last_return = Ref(time())            # when our last callback returned to NLopt
    nlopt_seconds = Ref(0.0)             # time inside NLopt since the last constraint evaluation
    if log_every > 0
        println("progress columns: evaluation, t, worst-case centre value, GPU s (this evaluation), NLopt s (since the previous evaluation), elapsed s")
        flush(stdout)
    end
    t_start = time()

    function objective(x, grad)
        nlopt_seconds[] += time() - last_return[]
        if length(grad) > 0
            grad .= 0
            grad[end] = 1
        end
        push!(objective_history, x[end])
        if verbose && length(objective_history) % iteration_print == 0
            @info "Iteration $(length(objective_history)): t = $(x[end]), worst-case centre value = $(isempty(worst_center_history) ? NaN : worst_center_history[end])"
        end
        last_return[] = time()
        x[end]
    end

    # result[f] = t - PSF_f(centre) <= 0; grad[j, f] = ∂result[f]/∂x[j] (NLopt.jl's layout)
    function constraints(result, x, grad)
        t_in = time()
        nlopt_seconds[] += t_in - last_return[]
        mma_verbosity > 0 && Libc.flush_cstdio()   # MMA's C printouts so far
        geoms = reshape(x[1:n], Nuc, Nuc)   # a plain Matrix (copy): a reshaped view can't be uploaded to a CuArray without scalar indexing
        vals, G = gpu_achromatic_centers(pm, geoms; gradient = length(grad) > 0)
        result .= x[end] .- vals
        push!(worst_center_history, minimum(vals))
        if length(grad) > 0
            for f in 1:nF
                grad[1:n, f] .= .-vec(view(G, :, :, f))
                grad[n+1, f] = 1
            end
        end
        gpu_s = time() - t_in
        push!(gpu_seconds_history, gpu_s)
        push!(nlopt_seconds_history, nlopt_seconds[])
        k = length(worst_center_history)
        if log_every > 0 && k % log_every == 0
            println("eval ", k, "  t = ", x[end], "  worst = ", minimum(vals), "  GPU s = ", round(gpu_s, digits = 2),
                    "  NLopt s = ", round(nlopt_seconds[], digits = 2), "  elapsed s = ", round(time() - t_start, digits = 1))
            flush(stdout)
        end
        nlopt_seconds[] = 0.0
        last_return[] = time()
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
    nlopt_seconds_final = nlopt_seconds[] + (time() - last_return[])   # NLopt time after the last evaluation
    geoms_opt_flat = x_opt[1:n]
    center_values_final, _ = gpu_achromatic_centers(pm, reshape(geoms_opt_flat, Nuc, Nuc); gradient = false)
    worst_center_final = minimum(center_values_final)
    verbose && @info "Done designing achromatic lens (GPU)" seconds = round(t, digits = 1)
    verbose && @info "Optimization results" t_opt worst_center_final return_value

    # the settings that determine the design (find_matching_design matches on them)
    # (the dual-subproblem limits only when set, so designs at NLopt's defaults keep the same settings)
    design_settings = (; geoms_init_type, xtol_rel, maxeval, ineq_tol, target_objective,
                         (dual_maxeval === nothing ? (;) : (; dual_maxeval))...,
                         (dual_ftol_rel === nothing ? (;) : (; dual_ftol_rel))...)
    design_seconds = t
    objective_opt = t_opt
    results_file = joinpath(run_folder, "results.jld2")
    @save results_file objective_opt geoms_opt_flat return_value objective_history worst_center_history center_values_final worst_center_final freqs center_zcoord datetime php imghp PSF_scale design_settings design_seconds gpu_seconds_history nlopt_seconds_history nlopt_seconds_final
    device === CuArray && _write_backend_note(run_folder)
    plot_geoms(geoms_opt_flat, php; savefile = "$(run_folder)/geoms.png")
    plot_objective_function_history(objective_history; savefile = "$(run_folder)/objective_history.png")

    verbose && @info "Saved results" file=results_file
    (; results_file, run_folder, objective_opt, geoms_opt_flat, return_value, objective_history, worst_center_final, PSF_scale, design_settings,
       gpu_seconds_history, nlopt_seconds_history, nlopt_seconds_final)
end
