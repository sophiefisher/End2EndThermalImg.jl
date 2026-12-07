# GPU version of the α/β pre-optimization (src/tune_regularization.jl): the same search --
# L-BFGS over log α / log β, minimizing the reconstruction error L of one fixed, seeded (object,
# noise) draw (with_tuning_rng tag "tune") at fixed geoms, with dL/dα and dL/dβ from the adjoint
# (minres) -- with every reconstruction, Hessian and minres solve on the GPU.
#
# Differences from the CPU version:
#   - Starting point. The CPU version only searches over parameters set to :auto, starting them at
#     fixed values (1e-7, 1e-7). Here α_start/β_start are explicit and `tune` says which of the two
#     to search over, so a literal (α_init, β_init) can be refined starting from itself -- see
#     run_and_save_outer_optimization_gpu's tune_αβ option.
#   - Cache. Results go to the same tune_regularization/ folder, but a match also requires the same
#     starting point, tuned parameters and search settings (saved as `search`), since these change
#     the result. CPU results (saved without `search`) never match, and vice versa.
#   - Geoms. Also usable at any geoms, e.g. a checkpoint's current ones (use_cache = false: the
#     cache is keyed on the starting geoms' description, opthp.geoms_init_type).
#
# `g`: the NamedTuple from gpu_setup.

# GPU analogue of reconstruction_error_and_grad, at the kernels currently loaded in gim (the
# caller computes them once for the fixed geoms): one outer iteration's forward/backward pass
# without the geoms gradient. Returns the same fields, plus timings.
function gpu_reconstruction_error_and_grad(gim::GPUImager, object, noise, α, β, jhp::JobHyperParams)
    @unpack php, imghp, rechp = jhp
    noisy_image = gpu_make_noisy_image(gim, object, noise, imghp.noise_type)
    t_reconstruct = @elapsed result = gpu_reconstruct_Tmap_and_zmap(gim, noisy_image, α, β, jhp; objective_scale = :auto)
    object_opt = result.object_opt

    idx = get_free_and_active_indices(object_opt, imghp)
    free_T, free_z = idx.free_T, idx.free_z
    n_active_T, n_active_z = length(idx.active_T), length(idx.active_z)
    N_adjoint = length(free_T) + length(free_z)
    L = L_reconstruction_error(object, object_opt)

    if N_adjoint == 0
        @warn "Every T and z pixel pinned at its bound for (α, β) = ($α, $β) -- reporting zero dL_dα/dL_dβ" n_active_T n_active_z
        return (; L, dL_dα = 0.0, dL_dβ = 0.0, object_opt, result, minres_hist = nothing, n_active_T, n_active_z,
                  timings = (; t_reconstruct, t_minres = 0.0))
    end

    b_T = vec(2 .* (object.Tmap .- object_opt.Tmap) ./ sum(abs2, object.Tmap))[free_T]
    b_z = vec(2 .* (object.zmap .- object_opt.zmap) ./ sum(abs2, object.zmap))[free_z]
    A = gpu_build_hessian_operator(gim, object, object_opt, noise, imghp.noise_type, α, β, php, imghp)
    t_minres = @elapsed (Λ, minres_hist) = IterativeSolvers.minres!(zeros(N_adjoint), A, [b_T; b_z]; log = true)
    dL_dα, dL_dβ = regularization_weight_gradient(Λ, object_opt, rechp, imghp)
    (; L, dL_dα, dL_dβ, object_opt, result, minres_hist, n_active_T, n_active_z, timings = (; t_reconstruct, t_minres))
end

# The search. geoms: fixed throughout (PSFs computed once, here, at PSF_scale). tune = (tune α?,
# tune β?); an untuned parameter stays at its start value. Returns the same fields as
# resolve_initial_α_β, plus the search settings.
function gpu_resolve_initial_α_β(g, geoms, jhp::JobHyperParams, PSF_scale; α_start, β_start, tune = (true, true),
                                 xtol_rel = 1e-6, maxeval = 100, verbose = true)
    @unpack php, imghp = jhp
    α_tuned, β_tuned = tune
    (α_tuned || β_tuned) || error("gpu_resolve_initial_α_β: nothing to tune (tune = $tune)")
    search = (; α_start, β_start, tune, xtol_rel, maxeval)

    gpu_set_PSF_scale!(g.pm, PSF_scale)
    gpu_compute_fftPSFs!(g.pm, g.gim, geoms)
    object, noise = with_tuning_rng(php, imghp, "tune") do
        (get_object(imghp), generate_noise(imghp))
    end
    history = NamedTuple[]

    # x = [log α (if tuned); log β (if tuned)]
    function αβ_from_x(x)
        i = 0
        α = α_tuned ? exp(x[i += 1]) : α_start
        β = β_tuned ? exp(x[i += 1]) : β_start
        (α, β)
    end

    opt = Opt(:LD_LBFGS, count(tune))
    opt.min_objective = (x, grad) -> begin
        α, β = αβ_from_x(x)
        t = @elapsed r = gpu_reconstruction_error_and_grad(g.gim, object, noise, α, β, jhp)
        if length(grad) > 0
            i = 0
            α_tuned && (grad[i += 1] = r.dL_dα * α)
            β_tuned && (grad[i += 1] = r.dL_dβ * β)
        end
        push!(history, (; iteration = length(history) + 1, α, β, L = r.L, dL_dlogα = r.dL_dα * α, dL_dlogβ = r.dL_dβ * β,
                         reconstruction_return_value = r.result.return_value,
                         reconstruction_iterations = length(r.result.objective_history),
                         minres_converged = r.minres_hist === nothing ? missing : r.minres_hist.isconverged,
                         minres_iterations = r.minres_hist === nothing ? missing : r.minres_hist.iters,
                         n_active_T = r.n_active_T, n_active_z = r.n_active_z, time_s = t))
        verbose && @info "gpu_resolve_initial_α_β evaluation $(length(history))" α β L=r.L dL_dlogα=r.dL_dα*α dL_dlogβ=r.dL_dβ*β minres_converged=history[end].minres_converged time_s=round(t, digits = 1)
        r.L
    end
    opt.xtol_rel = xtol_rel
    opt.maxeval = maxeval
    x0 = Float64[]
    α_tuned && push!(x0, log(α_start))
    β_tuned && push!(x0, log(β_start))

    (L_opt, x_opt, return_value) = NLopt.optimize(opt, x0)
    α, β = αβ_from_x(x_opt)
    verbose && @info "gpu_resolve_initial_α_β done" α β L_opt return_value evaluations=length(history)

    # final explicit evaluation at the result (see resolve_initial_α_β)
    r_final = gpu_reconstruction_error_and_grad(g.gim, object, noise, α, β, jhp)
    (; α, β, history, return_value, object, noise, object_opt = r_final.object_opt,
       n_active_T = r_final.n_active_T, n_active_z = r_final.n_active_z, L = r_final.L, search)
end

# Cache lookup: as find_matching_tune_regularization, plus an exact match on the search settings.
function gpu_find_matching_tune_regularization(php, imghp, rechp, opthp, PSF_scale, search)
    root = ensure_tune_regularization_folder()
    for run_name in sort(readdir(root); rev = true)
        results_file = joinpath(root, run_name, "results.jld2")
        isfile(results_file) || continue
        saved = JLD2.load(results_file)
        all(haskey(saved, k) for k in ("php", "imghp", "rechp", "opthp", "PSF_scale", "search")) || continue
        if saved["search"] == search &&
           isapprox(saved["PSF_scale"], PSF_scale; rtol = PSF_SCALE_MATCH_RTOL) &&
           fields_match(php, saved["php"], TUNE_REGULARIZATION_PHP_FIELDS) &&
           fields_match(imghp, saved["imghp"], TUNE_REGULARIZATION_IMGHP_FIELDS) &&
           fields_match(rechp, saved["rechp"], TUNE_REGULARIZATION_RECHP_FIELDS) &&
           fields_match(opthp, saved["opthp"], TUNE_REGULARIZATION_OPTHP_FIELDS)
            return joinpath(root, run_name)
        end
    end
    nothing
end

# GPU analogue of find_or_resolve_initial_α_β. use_cache = false always resolves afresh and saves
# nothing to the cache (for geoms not described by opthp, e.g. a checkpoint's).
function gpu_find_or_resolve_initial_α_β(g, opthp, geoms, jhp::JobHyperParams, PSF_scale; α_start, β_start, tune = (true, true),
                                         xtol_rel = 1e-6, maxeval = 100, use_cache = true, verbose = true)
    @unpack php, imghp, rechp = jhp
    search = (; α_start, β_start, tune, xtol_rel, maxeval)
    if use_cache
        match = gpu_find_matching_tune_regularization(php, imghp, rechp, opthp, PSF_scale, search)
        if match !== nothing
            verbose && @info "Reusing existing tune_regularization result" run_folder=match
            saved = JLD2.load(joinpath(match, "results.jld2"))
            return (; α = saved["α"], β = saved["β"], history = saved["history"], return_value = saved["return_value"],
                      object = saved["object"], noise = saved["noise"], object_opt = saved["object_opt"],
                      n_active_T = saved["n_active_T"], n_active_z = saved["n_active_z"], search,
                      cache_hit = true, cache_source = match)
        end
        verbose && @info "No matching tune_regularization result found; resolving a new one (GPU)"
    end
    tune_out = gpu_resolve_initial_α_β(g, geoms, jhp, PSF_scale; α_start, β_start, tune, xtol_rel, maxeval, verbose)
    if use_cache
        root = ensure_tune_regularization_folder()
        cache_folder = joinpath(root, "resolved_$(now())")
        mkdir(cache_folder)
        @unpack α, β, history, return_value, object, noise, object_opt, n_active_T, n_active_z = tune_out
        @save joinpath(cache_folder, "results.jld2") php imghp rechp opthp PSF_scale α β history return_value object noise object_opt n_active_T n_active_z search
    end
    (; tune_out..., cache_hit = false, cache_source = nothing)
end

# GPU analogue of save_tune_regularization_state: run_folder/tune_regularization/ with
# results.jld2, history.csv, cache_status.txt, α/β and L history plots, and reconstructions of the
# tuning draw at the start and at the result. Leaves the kernels at `geoms`.
function gpu_save_tune_regularization_state(g, run_folder, tune_out, geoms, jhp::JobHyperParams, PSF_scale)
    @unpack php, imghp, rechp = jhp
    @unpack α, β, history, return_value, object, noise, object_opt, n_active_T, n_active_z, search, cache_hit, cache_source = tune_out
    α_start, β_start = search.α_start, search.β_start

    tune_folder = joinpath(run_folder, "tune_regularization")
    mkdir(tune_folder)
    @save joinpath(tune_folder, "results.jld2") php imghp rechp PSF_scale α β α_start β_start search history return_value object noise object_opt n_active_T n_active_z cache_hit cache_source
    isempty(history) || CSV.write(joinpath(tune_folder, "history.csv"), DataFrame(history))
    write(joinpath(tune_folder, "cache_status.txt"),
        cache_hit ? "cache hit\nsource: $cache_source\n" : "freshly resolved (GPU)\n")
    if !isempty(history)
        plot_alpha_beta_history([h.α for h in history], [h.β for h in history];
            log_scale = true, savefile = "$(tune_folder)/alpha_beta_history.png")
        plot_objective_function_history([h.L for h in history]; savefile = "$(tune_folder)/loss_history.png")
    end

    gpu_set_PSF_scale!(g.pm, PSF_scale)
    gpu_compute_fftPSFs!(g.pm, g.gim, geoms)
    noisy_image = gpu_make_noisy_image(g.gim, object, noise, imghp.noise_type)
    cache_note = cache_hit ? "cache hit: $cache_source" : "freshly resolved"
    for (a, b, label, obj_opt) in ((α_start, β_start, "initial", nothing), (α, β, "resolved", object_opt))
        if obj_opt === nothing
            obj_opt = gpu_reconstruct_Tmap_and_zmap(g.gim, noisy_image, a, b, jhp; objective_scale = :auto).object_opt
        end
        idx = get_free_and_active_indices(obj_opt, imghp)
        L = L_reconstruction_error(object, obj_opt)
        title = label == "initial" ? "α = $a, β = $b  (start, before tuning)" : "α = $a, β = $b  (resolved, $cache_note)"
        plot_reconstruction_results(object, obj_opt, noisy_image, gpu_make_image(g.gim, obj_opt);
            extra_title = "$title.  L = $(round(L, sigdigits = 4)), n_active_T=$(length(idx.active_T)), n_active_z=$(length(idx.active_z))",
            savefile = "$(tune_folder)/reconstruction_$(label).png")
    end
    tune_folder
end
