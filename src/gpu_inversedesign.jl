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
