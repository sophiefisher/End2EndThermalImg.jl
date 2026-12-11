function nlopt_wrap_objective_autodiff(params_flat::Vector, grad::Vector, objective, objective_history; iteration_print = 50, verbose = false)
    # withgradient, not a separate objective(params_flat) call followed by Zygote.gradient: the
    # latter runs the forward pass twice per iteration (once directly, once again inside
    # Zygote.gradient, which rebuilds the forward pass as part of differentiating it).
    # withgradient gets both from a single combined forward+backward pass; confirmed its (val,
    # grad) are bit-identical to the old two-call approach.
    if length(grad) > 0
        result = Zygote.withgradient(objective, params_flat)
        obj_val = result.val
        grad[:] = result.grad[1]
    else
        obj_val = objective(params_flat)
    end
    push!(objective_history, obj_val)
    iteration_count = length(objective_history)
    if verbose
        if iteration_count % iteration_print == 0
            @info "Iteration $iteration_count: objective = $obj_val"
        end
    end
    obj_val
end

L_reconstruction_error(object, object_opt) =
    sum(abs2, object.Tmap .- object_opt.Tmap) / sum(abs2, object.Tmap) +
    sum(abs2, object.zmap .- object_opt.zmap) / sum(abs2, object.zmap)

# Stochastic outer optimization over [geoms; α; β], minimizing the expected reconstruction error
# L_reconstruction_error(object, object_opt) across a fresh random (object, noise) draw every
# iteration (get_object/generate_noise) -- each iteration cold-starts the inner reconstruction
# (reconstruct_Tmap_and_zmap_distributed) from scratch, since the previous iteration's object_opt
# is not a meaningful warm start once the true object itself has changed. geoms is updated via
# Optimisers.jl's Adam and projected back into [pillar_width_lb, pillar_width_ub] (Adam itself is
# unconstrained). opthp.maxeval is the number of outer iterations (the only stopping criterion for
# now).
#
# α/β are optimized in log-space (logα = log(α), logβ = log(β), with dL/d(logα) = dL/dα · α by the
# chain rule, similarly for β) rather than directly. This was adopted after a direct run hit NaN:
# α, β start many orders of magnitude smaller than geoms (e.g. 1e-7 vs. an O(1) geoms scale), but
# Adam's first step for every parameter is ≈ ±learning_rate regardless of that parameter's own
# scale (its bias-corrected moment estimates reduce to m̂₁ = g, v̂₁ = g² exactly on iteration 1).
# With a shared learning_rate tuned for geoms, that first step overshot α/β straight past 0, got
# clamped there, and α = β = 0 exactly removes the inner reconstruction's only pull keeping T near
# T_background / z near z_middle -- T was then free to approach its lower bound (≈0 Kelvin), where
# dB_dT's exp(A·freq/T) overflows in both numerator and denominator, giving Inf/Inf = NaN, which
# then propagated through object_opt -> the Hessian -> minres! -> outer_gradient_distributed ->
# Adam's update -> geoms/α/β all at once. Log-space avoids this at the source: exp(anything) is
# always > 0 (no clamping needed for α/β at all), and a fixed learning_rate becomes an
# approximately *relative* (multiplicative) step in the original α/β space instead of an absolute
# one, so the first step is proportionate to α/β's own current scale rather than overshooting it.
#
# geoms/logα/logβ are carried as a NamedTuple of 1-element vectors for logα/logβ (not bare
# Float64s): Optimisers.jl's Functors.jl-based tree traversal silently skips bare Number leaves
# inside a NamedTuple (confirmed empirically -- a gradient supplied for a bare Float64 field is
# just dropped, not applied, with no error), so wrapping a scalar parameter in a length-1 Vector is
# the standard workaround.
# run_folder: if given, checkpoints the current state (same payload save_optimization_state writes
# for the final save) every opthp.save_every iterations, plus unconditionally on the last iteration
# regardless of whether it lands on a save_every multiple -- so a cancelled/killed long run never
# loses more than save_every iterations of progress, and the very latest state is always captured.
# Left as nothing (no I/O at all) by default, e.g. for quick in-memory use from a notebook.
function train_outer_optimization_distributed(geoms, α, β, freqs, weights, driver_plans_PSF, PSF_zcoords, jhp::JobHyperParams, PSF_scale;
    run_folder = nothing, datetime = now(), verbose = true)
    @unpack php, imghp, opthp, rechp = jhp

    model = (; geoms = copy(geoms), logα = [log(α)], logβ = [log(β)])
    (opthp.learning_rate_αβ === nothing || opthp.learning_rate_αβ == opthp.learning_rate) ||
        error("opthp.learning_rate_αβ is only supported on the GPU path (train_outer_optimization_gpu)")
    tree = Optimisers.setup(Optimisers.Adam(opthp.learning_rate), model)

    history = NamedTuple[]

    for iteration in 1:opthp.maxeval
        local object, object_opt, result, minres_hist, L, α_cur, β_cur, n_active_T, n_active_z
        iteration_time = @elapsed begin
            object = get_object(imghp)
            noise = generate_noise(imghp)
            α_cur = exp(model.logα[1])
            β_cur = exp(model.logβ[1])

            update_geoms_and_fftPSFs!(model.geoms, freqs, php, imghp, PSF_scale)
            noisy_image = make_noisy_image_from_3D_distributed(object, weights, noise, imghp.noise_type, php, imghp)

            result = reconstruct_Tmap_and_zmap_distributed(noisy_image, weights, α_cur, β_cur, jhp; objective_scale = :auto)
            object_opt = result.object_opt

            idx = get_free_and_active_indices(object_opt, imghp)
            free_T, free_z = idx.free_T, idx.free_z
            n_active_T, n_active_z = length(idx.active_T), length(idx.active_z)
            N_adjoint = length(free_T) + length(free_z)

            minres_hist = nothing
            if N_adjoint == 0
                # Every T and z pixel pinned at its bound -- nothing is left as a free
                # reconstruction variable, so there's no adjoint equation to solve and the
                # geoms/α/β sensitivity is undefined. Skip this iteration's update entirely
                # (geoms/α/β left unchanged) rather than solving a degenerate 0x0 system.
                @warn "Every T and z pixel pinned at its bound on iteration $iteration -- skipping this iteration's update (geoms/α/β left unchanged)"
            else
                fftPSFs = let
                    fftPSFs = Matrix{Matrix{ComplexF64}}(undef, length(freqs), length(PSF_zcoords))
                    for p in workers()
                        grid_inds, shard = remotecall_fetch(p) do
                            (_shard_grid_inds, _fftPSFs_shard)
                        end
                        for idx in grid_inds
                            iF, iZ = Tuple(idx)
                            fftPSFs[iF, iZ] = shard[(iF, iZ)]
                        end
                    end
                    fftPSFs
                end

                b_T = vec(2 .* (object.Tmap .- object_opt.Tmap) ./ sum(abs2, object.Tmap))[free_T]
                b_z = vec(2 .* (object.zmap .- object_opt.zmap) ./ sum(abs2, object.zmap))[free_z]
                b = [b_T; b_z]

                A = build_hessian_operator_distributed(object, object_opt, fftPSFs, freqs, weights, driver_plans_PSF,
                                                         noise, imghp.noise_type, α_cur, β_cur, php, imghp)
                Λ, minres_hist = IterativeSolvers.minres!(zeros(N_adjoint), A, b; log = true)

                grad_full = outer_gradient_distributed(Λ, object, object_opt, model.geoms, fftPSFs, freqs, weights, driver_plans_PSF,
                                                         noise, imghp.noise_type, rechp, php, imghp, PSF_scale)

                dL_dα, dL_dβ = grad_full[end - 1], grad_full[end]
                grads = (; geoms = reshape(grad_full[1:end - 2], size(model.geoms)), logα = [dL_dα * α_cur], logβ = [dL_dβ * β_cur])

                tree, model = Optimisers.update!(tree, model, grads)
                clamp!(model.geoms, php.pillar_width_lb, php.pillar_width_ub)
            end

            L = L_reconstruction_error(object, object_opt)
        end

        entry = (;
            iteration,
            L,
            α = α_cur,
            β = β_cur,
            iteration_time,
            reconstruction_return_value = result.return_value,
            reconstruction_iterations = length(result.objective_history),
            minres_converged = minres_hist === nothing ? missing : minres_hist.isconverged,
            minres_iterations = minres_hist === nothing ? missing : minres_hist.iters,
            n_active_T,
            n_active_z
        )
        push!(history, entry)
        verbose && @info "Iteration $iteration" entry.L entry.α entry.β entry.iteration_time entry.reconstruction_return_value entry.reconstruction_iterations entry.minres_converged entry.minres_iterations entry.n_active_T entry.n_active_z

        if run_folder !== nothing && (iteration % opthp.save_every == 0 || iteration == opthp.maxeval)
            save_optimization_state(run_folder, php, imghp, opthp, rechp, PSF_scale, vec(geoms),
                                     model.geoms, exp(model.logα[1]), exp(model.logβ[1]), history, datetime)
            verbose && @info "Checkpointed at iteration $iteration" run_folder
        end
    end

    (; geoms = model.geoms, α = exp(model.logα[1]), β = exp(model.logβ[1]), history)
end

function ensure_optdata_folder()
    folder = "optdata"
    if !isdir(folder)
        mkdir(folder)
        @info "Created folder: $folder"
    else
        @info "Folder already exists: $folder"
    end
    return folder
end

# Writes the full current state to run_folder/results.jld2 (php/imghp/opthp/rechp/PSF_scale,
# geoms_init_flat, geoms_opt_flat/α_opt/β_opt, history, datetime), run_folder/history.csv (the same
# history, for inspection outside Julia), and three plots (geoms_checkpoint.png, loss_history.png,
# alpha_beta_history.png). Called both periodically (checkpointing, from inside
# train_outer_optimization_distributed's loop) and for the final save -- same payload either way,
# just overwritten in place each time (not versioned per call), since the goal is "the latest state
# survives a cancelled job," not a full checkpoint history. geoms is saved flattened under the key
# geoms_opt_flat specifically so a saved run here is interchangeable with design_monochromatic_lens
# runs (inversedesign/*/results.jld2) via the existing geoms_init_type == "loaded" / load_geoms
# mechanism (src/inversedesign.jl) -- either kind of saved run can seed either kind of future run.
# geoms_init_flat (the geoms this run started from, unchanged across checkpoints within one run) is
# saved alongside purely for later reference -- unlike geoms_opt_flat, nothing reloads it.
# optimizer_state: the Optimisers.jl state tree (Adam moments), if given, saved to its own file
# optimizer_state.jld2 (results.jld2's format is unchanged) so a run can be resumed exactly -- see
# resume_and_save_outer_optimization_gpu (src/gpu_run.jl).
function save_optimization_state(run_folder, php, imghp, opthp, rechp, PSF_scale, geoms_init_flat, geoms, α, β, history, datetime;
    optimizer_state = nothing)
    geoms_opt_flat = vec(geoms)
    α_opt = α
    β_opt = β

    results_file = joinpath(run_folder, "results.jld2")
    @save results_file php imghp opthp rechp PSF_scale geoms_init_flat geoms_opt_flat α_opt β_opt history datetime
    if optimizer_state !== nothing
        iteration = history[end].iteration
        jldsave(joinpath(run_folder, "optimizer_state.jld2"); optimizer_state, iteration)
    end
    CSV.write(joinpath(run_folder, "history.csv"), DataFrame(history))

    plot_geoms(geoms_opt_flat, php; savefile = "$(run_folder)/geoms_checkpoint.png")
    plot_objective_function_history([e.L for e in history]; savefile = "$(run_folder)/loss_history.png")
    plot_alpha_beta_history([e.α for e in history], [e.β for e in history]; savefile = "$(run_folder)/alpha_beta_history.png")

    results_file
end

# Creates optdata/opt_<datetime>/ and runs train_outer_optimization_distributed with checkpointing
# into it (every opthp.save_every iterations, plus unconditionally on the last one -- see
# train_outer_optimization_distributed). Since the loop itself guarantees the final iteration is
# saved, nothing further needs saving here once it returns.
#
# Writes run_folder/params.txt (php/imghp/opthp/rechp/system_params/PSF_scale, for inspection
# outside Julia -- see write_params_summary, src/prepare.jl) immediately once run_folder exists,
# rather than waiting for the first checkpoint: unlike geoms/α/β/history, these never change over
# the course of the run, so there's no reason to defer writing them, and writing them this early
# means params.txt still exists even if the job dies before its first checkpoint. system_params
# is the caller's own already-computed compute_system_parameters(php, imghp, rechp) result (src/prepare.jl)
# -- passed in rather than recomputed here, since it's cheap but the caller has already computed
# and printed it once (e.g. endtoend_opt.jl, right after php/imghp/opthp/rechp are built).
#
# α/β here are whatever the caller passed as rechp.α_init/β_init -- if either is :auto, it's
# resolved via find_or_resolve_initial_α_β (src/tune_regularization.jl) before the main loop
# starts, which reuses a prior resolve_initial_α_β result from tune_regularization/ if one already
# exists for these hyperparameters, instead of always re-running the sweep. Either way, its
# artifacts are saved into run_folder/tune_regularization/ (see save_tune_regularization_state) so
# everything from this job lands in one place. If neither is :auto, this is a no-op and α/β are
# used exactly as given, unchanged from before this resolution step existed.
#
# Also saves an initial-vs-final comparison of geoms, PSFs, and reconstruction performance:
# geoms_{initial,final,comparison}.png, PSFs_{initial,final}.png, reconstruction_{initial,final}.png.
# "Initial" is geoms/α/β exactly as the main loop is about to start with (post α/β-resolution, pre
# any Adam updates); "final" is out.geoms/out.α/out.β after it returns. Both reconstructions use
# the SAME test object/noise pair (drawn once via with_tuning_rng, so it's a reproducible function
# of (php, imghp) rather than redrawn per state) but each state's OWN in-context α/β -- this
# compares "what you'd actually get at each stage," not geoms in isolation. Real-space PSFs aren't
# otherwise retained anywhere in the distributed pipeline (gather_PSFs_distributed,
# src/forward_distributed.jl, recomputes and gathers them fresh each time); neither PSFs nor the
# reconstruction object_opts are persisted to results.jld2, since both are cheap to regenerate from
# the already-saved geoms_init_flat/geoms_opt_flat later if needed.
#
# extra_test_objects: additional named (name => object_type) pairs -- e.g. a human-readable test
# object (a logo, GaussianObject) distinct from imghp.object_type's own training distribution --
# each gets the exact same initial/final reconstruction treatment as test_object above, saved as
# reconstruction_{initial,final}_<name>.png. Every one of these object_types is deterministic
# (loaded from a file, or a closed-form formula -- no call to rand() either way), so the only
# actual randomness per extra test object is its noise draw; that still goes through
# with_tuning_rng, tagged with `name`, so it stays reproducible across separate job submissions
# with the same (php, imghp) while not colliding with test_object's own draw or with each other (an
# untagged draw would make every one of them issue the identical first randn! call right after an
# identical reseed, since none of them consume any randomness drawing the object itself the way
# test_object's own get_object(imghp) call does -- see with_tuning_rng's tagged overload, src/prepare.jl).
function run_and_save_outer_optimization_distributed(geoms, α, β, freqs, weights, driver_plans_PSF, PSF_zcoords, jhp::JobHyperParams, PSF_scale, system_params;
    verbose = true, extra_test_objects::Vector{<:Pair{String, <:AbstractObjectType}} = Pair{String, AbstractObjectType}[])
    @unpack php, imghp, rechp, opthp = jhp
    root = ensure_optdata_folder()
    datetime = now()
    run_name = "opt_$(datetime)"
    run_folder = joinpath(root, run_name)
    mkdir(run_folder)
    write_params_summary(joinpath(run_folder, "params.txt"), php, imghp, opthp, rechp, system_params, PSF_scale)

    if α === :auto || β === :auto
        α_start, β_start = 1e-7, 1e-7
        verbose && @info "α_init/β_init includes :auto -- resolving initial α/β before the main optimization"
        tune_out = find_or_resolve_initial_α_β(opthp, rechp, geoms, freqs, weights, driver_plans_PSF, PSF_zcoords, jhp, PSF_scale;
            α_start = α_start, β_start = β_start, verbose = verbose)
        save_tune_regularization_state(run_folder, tune_out, α_start, β_start, freqs, weights, driver_plans_PSF, PSF_zcoords, jhp, PSF_scale)
        α, β = tune_out.α, tune_out.β
        verbose && @info "Resolved initial α/β" α β
    end

    test_object, test_noise = with_tuning_rng(php, imghp) do
        (get_object(imghp), generate_noise(imghp))
    end

    # each extra named test object gets its own (object, noise) pair, drawn once up front (same
    # reason as test_object above) and reused for both the initial and final reconstruction below.
    extra_draws = [name => with_tuning_rng(php, imghp, name) do
                       (get_object(object_type, imghp), generate_noise(imghp))
                   end
                   for (name, object_type) in extra_test_objects]

    verbose && @info "Computing initial-state geoms/PSFs/reconstruction comparison artifacts"
    geoms_init_flat = vec(geoms)
    PSFs_initial = gather_PSFs_distributed(geoms, freqs, php, imghp, PSF_scale, driver_plans_PSF, PSF_zcoords)
    noisy_image_initial = make_noisy_image_from_3D_distributed(test_object, weights, test_noise, imghp.noise_type, php, imghp)
    result_initial = reconstruct_Tmap_and_zmap_distributed(noisy_image_initial, weights, α, β, jhp; objective_scale = :auto)
    image_opt_initial = make_image_from_3D_distributed(result_initial.object_opt, weights, php, imghp)
    plot_geoms(geoms_init_flat, php; savefile = "$(run_folder)/geoms_initial.png")
    plot_reconstruction_results(test_object, result_initial.object_opt, noisy_image_initial, image_opt_initial;
        extra_title = "initial state: α = $α, β = $β", savefile = "$(run_folder)/reconstruction_initial.png")

    for (name, (obj, noise)) in extra_draws
        noisy_image = make_noisy_image_from_3D_distributed(obj, weights, noise, imghp.noise_type, php, imghp)
        result = reconstruct_Tmap_and_zmap_distributed(noisy_image, weights, α, β, jhp; objective_scale = :auto)
        image_opt = make_image_from_3D_distributed(result.object_opt, weights, php, imghp)
        plot_reconstruction_results(obj, result.object_opt, noisy_image, image_opt;
            extra_title = "$name | initial state: α = $α, β = $β", savefile = "$(run_folder)/reconstruction_initial_$(name).png")
    end

    out = train_outer_optimization_distributed(geoms, α, β, freqs, weights, driver_plans_PSF, PSF_zcoords, jhp, PSF_scale;
        run_folder = run_folder, datetime = datetime, verbose = verbose)

    verbose && @info "Computing final-state geoms/PSFs/reconstruction comparison artifacts"
    geoms_final_flat = vec(out.geoms)
    PSFs_final = gather_PSFs_distributed(out.geoms, freqs, php, imghp, PSF_scale, driver_plans_PSF, PSF_zcoords)
    noisy_image_final = make_noisy_image_from_3D_distributed(test_object, weights, test_noise, imghp.noise_type, php, imghp)
    result_final = reconstruct_Tmap_and_zmap_distributed(noisy_image_final, weights, out.α, out.β, jhp; objective_scale = :auto)
    image_opt_final = make_image_from_3D_distributed(result_final.object_opt, weights, php, imghp)
    plot_geoms(geoms_final_flat, php; savefile = "$(run_folder)/geoms_final.png")
    plot_reconstruction_results(test_object, result_final.object_opt, noisy_image_final, image_opt_final;
        extra_title = "final state: α = $(out.α), β = $(out.β)", savefile = "$(run_folder)/reconstruction_final.png")

    for (name, (obj, noise)) in extra_draws
        noisy_image = make_noisy_image_from_3D_distributed(obj, weights, noise, imghp.noise_type, php, imghp)
        result = reconstruct_Tmap_and_zmap_distributed(noisy_image, weights, out.α, out.β, jhp; objective_scale = :auto)
        image_opt = make_image_from_3D_distributed(result.object_opt, weights, php, imghp)
        plot_reconstruction_results(obj, result.object_opt, noisy_image, image_opt;
            extra_title = "$name | final state: α = $(out.α), β = $(out.β)", savefile = "$(run_folder)/reconstruction_final_$(name).png")
    end

    plot_geoms_comparison(geoms_init_flat, geoms_final_flat, php; savefile = "$(run_folder)/geoms_comparison.png")

    PSF_vmin = minimum(minimum(minimum.(PSFs)) for PSFs in (PSFs_initial, PSFs_final))
    PSF_vmax = maximum(maximum(maximum.(PSFs)) for PSFs in (PSFs_initial, PSFs_final))
    plot_PSFs_grid(PSFs_initial, PSF_zcoords, freqs; vmin = PSF_vmin, vmax = PSF_vmax,
        extra_title = "initial", savefile = "$(run_folder)/PSFs_initial.png")
    plot_PSFs_grid(PSFs_final, PSF_zcoords, freqs; vmin = PSF_vmin, vmax = PSF_vmax,
        extra_title = "final", savefile = "$(run_folder)/PSFs_final.png")

    results_file = joinpath(run_folder, "results.jld2")
    verbose && @info "Saved results" file=results_file

    (; results_file, run_folder, geoms = out.geoms, α = out.α, β = out.β, history = out.history)
end

# Loads a checkpoint written by save_optimization_state (either a periodic mid-run save or a true
# final save) -- everything save_checkpoint_report (below) needs to regenerate the "final"-equivalent
# comparison artifacts for a run that was cancelled/timed out before reaching opthp.maxeval. Mirrors
# load_geoms (src/inversedesign.jl)'s JLD2.load pattern.
# An OptimizeHyperParams saved before its fields last changed loads back as a JLD2
# ReconstructedMutable (field access only); rebuild a current OptimizeHyperParams from whichever
# of its fields still exist (the rest take their defaults).
function upgrade_opthp(x)
    x isa OptimizeHyperParams && return x
    saved_fields = x isa JLD2.ReconstructedMutable ? typeof(x).parameters[2] : propertynames(x)
    kw = (f => getproperty(x, f) for f in saved_fields if f in fieldnames(OptimizeHyperParams))
    OptimizeHyperParams(; kw...)
end

function load_checkpoint_state(run_folder)
    saved = JLD2.load(joinpath(run_folder, "results.jld2"))
    (;
        php = saved["php"], imghp = saved["imghp"], opthp = upgrade_opthp(saved["opthp"]), rechp = saved["rechp"],
        PSF_scale = saved["PSF_scale"],
        geoms_init_flat = saved["geoms_init_flat"], geoms_opt_flat = saved["geoms_opt_flat"],
        α_opt = saved["α_opt"], β_opt = saved["β_opt"],
        history = saved["history"]
    )
end

# The Adam state saved alongside a checkpoint (save_optimization_state's optimizer_state), or
# nothing if the run predates that or the file's iteration doesn't match the checkpoint's.
function load_optimizer_state(run_folder, iteration)
    file = joinpath(run_folder, "optimizer_state.jld2")
    isfile(file) || return nothing
    saved = JLD2.load(file)
    saved["iteration"] == iteration || (@warn "optimizer_state.jld2 is from iteration $(saved["iteration"]), not the checkpoint's $iteration -- ignoring it"; return nothing)
    saved["optimizer_state"]
end

# Regenerates the initial-vs-checkpoint comparison artifacts (geoms_comparison, PSFs, reconstruction)
# from a checkpoint, for a run that was cancelled/timed out before reaching opthp.maxeval and so
# never reached the real final-state block in run_and_save_outer_optimization_distributed above.
# Named "checkpoint" throughout (not "final"), since this genuinely isn't the optimization's final
# state -- just the latest one that was saved. geoms_final.png itself is NOT regenerated here: it
# would be byte-for-byte the same plot as the existing geoms_checkpoint.png (both are exactly
# plot_geoms(geoms_opt_flat, php)), so that file already serves as its own "final" counterpart.
#
# test_object/test_noise and each extra_test_objects draw are reproduced via the same with_tuning_rng
# calls run_and_save_outer_optimization_distributed uses above, so as long as php/imghp match the
# original run (true here, since both are loaded from that run's own results.jld2), these are
# bit-for-bit the same draws used for that run's reconstruction_initial*.png -- this just extends the
# same initial-vs-X comparison to a third point (the checkpoint) rather than drawing fresh objects.
# extra_test_objects must be reconstructed by the caller the same way endtoend_opt.jl does (from
# imghp.object_type's own Tlb/Tub/zlb_μm/zub_μm) -- not saved in results.jld2 since it's cheap and
# deterministic to rebuild from php/imghp plus the objdata/ files already on disk.
#
# PSFs_initial.png IS (re)saved here, alongside PSFs_checkpoint.png -- despite its name, it is NOT
# among the artifacts a timed-out/cancelled run already has: in run_and_save_outer_optimization_distributed
# above, PSFs_initial's underlying data is gathered early (before training), but the PNG itself is
# only written at the very end, together with PSFs_final.png, since both need a shared vmin/vmax --
# so a run that dies before reaching that final block never gets PSFs_initial.png either, even
# though geoms_initial.png/reconstruction_initial*.png (which have no such dependency) do exist.
# Harmless to also run this against an already-completed run's folder: PSFs_initial.png would just
# be overwritten with identical content, since it's a deterministic function of geoms_init_flat.
function save_checkpoint_report(run_folder, iteration, geoms_init_flat, geoms_opt_flat, α_opt, β_opt,
        freqs, weights, driver_plans_PSF, PSF_zcoords, jhp::JobHyperParams, PSF_scale;
        extra_test_objects::Vector{<:Pair{String, <:AbstractObjectType}} = Pair{String, AbstractObjectType}[],
        verbose = true)
    @unpack php, imghp = jhp

    test_object, test_noise = with_tuning_rng(php, imghp) do
        (get_object(imghp), generate_noise(imghp))
    end
    extra_draws = [name => with_tuning_rng(php, imghp, name) do
                       (get_object(object_type, imghp), generate_noise(imghp))
                   end
                   for (name, object_type) in extra_test_objects]

    verbose && @info "Computing checkpoint geoms/PSFs/reconstruction comparison artifacts" iteration

    geoms_init = unflatten_square_matrix(geoms_init_flat)
    geoms_opt = unflatten_square_matrix(geoms_opt_flat)

    # order matters: gather_PSFs_distributed leaves resident fftPSFs state synced to whichever
    # geoms it was last called with (see its own docstring), and the reconstructions below need
    # that state to be geoms_opt's -- so geoms_init's PSFs (needed only for the vmin/vmax below)
    # must be gathered first, geoms_opt's last.
    PSFs_initial = gather_PSFs_distributed(geoms_init, freqs, php, imghp, PSF_scale, driver_plans_PSF, PSF_zcoords)
    PSFs_checkpoint = gather_PSFs_distributed(geoms_opt, freqs, php, imghp, PSF_scale, driver_plans_PSF, PSF_zcoords)

    noisy_image = make_noisy_image_from_3D_distributed(test_object, weights, test_noise, imghp.noise_type, php, imghp)
    result = reconstruct_Tmap_and_zmap_distributed(noisy_image, weights, α_opt, β_opt, jhp; objective_scale = :auto)
    image_opt = make_image_from_3D_distributed(result.object_opt, weights, php, imghp)
    plot_reconstruction_results(test_object, result.object_opt, noisy_image, image_opt;
        extra_title = "checkpoint @ iteration $iteration: α = $α_opt, β = $β_opt", savefile = "$(run_folder)/reconstruction_checkpoint.png")

    for (name, (obj, noise)) in extra_draws
        noisy_image = make_noisy_image_from_3D_distributed(obj, weights, noise, imghp.noise_type, php, imghp)
        result = reconstruct_Tmap_and_zmap_distributed(noisy_image, weights, α_opt, β_opt, jhp; objective_scale = :auto)
        image_opt = make_image_from_3D_distributed(result.object_opt, weights, php, imghp)
        plot_reconstruction_results(obj, result.object_opt, noisy_image, image_opt;
            extra_title = "$name | checkpoint @ iteration $iteration: α = $α_opt, β = $β_opt", savefile = "$(run_folder)/reconstruction_checkpoint_$(name).png")
    end

    plot_geoms_comparison(geoms_init_flat, geoms_opt_flat, php;
        final_label = "checkpoint (iteration $iteration)", savefile = "$(run_folder)/geoms_comparison_checkpoint.png")

    PSF_vmin = minimum(minimum(minimum.(PSFs)) for PSFs in (PSFs_initial, PSFs_checkpoint))
    PSF_vmax = maximum(maximum(maximum.(PSFs)) for PSFs in (PSFs_initial, PSFs_checkpoint))
    plot_PSFs_grid(PSFs_initial, PSF_zcoords, freqs; vmin = PSF_vmin, vmax = PSF_vmax,
        extra_title = "initial", savefile = "$(run_folder)/PSFs_initial.png")
    plot_PSFs_grid(PSFs_checkpoint, PSF_zcoords, freqs; vmin = PSF_vmin, vmax = PSF_vmax,
        extra_title = "checkpoint @ iteration $iteration", savefile = "$(run_folder)/PSFs_checkpoint.png")

    verbose && @info "Saved checkpoint report" run_folder iteration
    nothing
end
