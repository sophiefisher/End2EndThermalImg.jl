# Single-GPU-node analogues of the production entry points in src/optimize.jl:
#   gpu_setup / gpu_choose_PSF_scale!        -- one-time setup (cf. scripts/endtoend_opt.jl)
#   run_and_save_outer_optimization_gpu      -- cf. run_and_save_outer_optimization_distributed
#   save_checkpoint_report_gpu               -- cf. save_checkpoint_report
# Same run-folder layout, file names, seeded test draws (with_tuning_rng), checkpoint payload
# (save_optimization_state) and plots as the distributed versions, so a GPU run folder can be read
# by everything that reads a CPU one (load_checkpoint_state, the CPU checkpoint report, notebooks).
# Everything is computed on the GPU: PSFs (src/gpu_psf.jl), images, reconstructions (src/gpu.jl).
#
# `g` below is the NamedTuple returned by gpu_setup: (; gim, pm, freqs, weights, PSF_zcoords).

# One-time GPU setup for a (php, imghp): n2f kernels (computed on the CPU threads, then uploaded),
# surrogates, the PSF model (at PSF_scale = 1 until gpu_choose_PSF_scale! / gpu_set_PSF_scale!),
# and the imager (kernels filled by the first gpu_compute_fftPSFs!).
function gpu_setup(php::PhysicsHyperParams, imghp::ImagingHyperParams; zchunk = 9, device = CuArray)
    freqs = get_freq_chebpoints(php)
    weights = get_clenshaw_curtis_quadrature_weights(php)
    PSF_zcoords = get_PSF_zcoords(imghp)
    surrogates = load_surrogate_models(php)
    n2f_kernels = gpu_n2f_kernels(freqs, php, imghp)   # bitwise reproducible (not get_fft_plans' MEASURE plans)
    pm = gpu_psf_model(surrogates, n2f_kernels, freqs, php, imghp, 1.0; zchunk, device)
    P = imghp.objN + imghp.imgN
    gim = gpu_imager([zeros(ComplexF64, P, P) for _ in freqs, _ in 1:imghp.PSF_zlen], weights, freqs, php, imghp; device)
    (; gim, pm, freqs, weights, PSF_zcoords)
end

# Frees a gpu_setup's device arrays right away instead of waiting for the GC -- for scripts that
# build several setups in one process (convergence studies), where relying on the GC left the
# previous setup's ~10 GB still allocated when the next one was built (job 6408375). `g` must not
# be used afterwards. No-op for device = Array.
function gpu_release!(g)
    for obj in (g.pm, g.gim), name in fieldnames(typeof(obj))
        x = getfield(obj, name)
        for a in (x isa Tuple ? x : (x,))
            a isa CuArray && CUDA.unsafe_free!(a)
        end
    end
    GC.gc(true)
    CUDA.functional() && CUDA.reclaim()
    nothing
end

# Chooses PSF_scale exactly as scripts/endtoend_opt.jl does -- image the seeded reference object
# (with_tuning_rng) at scale 1, rescale so mean(image) = 1 -- then sets it on the PSF model and
# leaves the GPU kernels computed at (geoms, PSF_scale).
function gpu_choose_PSF_scale!(g, geoms, php, imghp)
    gpu_set_PSF_scale!(g.pm, 1.0)
    gpu_compute_fftPSFs!(g.pm, g.gim, geoms)
    object_reference = with_tuning_rng(php, imghp) do
        get_object(imghp)
    end
    image_reference = gpu_make_image(g.gim, object_reference)
    PSF_scale = choose_PSF_scale(image_reference, 1.0; target_mean = 1.0)
    gpu_set_PSF_scale!(g.pm, PSF_scale)
    gpu_compute_fftPSFs!(g.pm, g.gim, geoms)
    PSF_scale, mean(image_reference)
end

# PSFs (host nF x nZ grid, for plot_PSFs_grid) at geoms; leaves the GPU kernels at geoms.
function gpu_PSFs_at(g, geoms)
    gpu_compute_fftPSFs!(g.pm, g.gim, geoms)
    gpu_PSFs_grid(g.pm)
end

# Reconstructs (object, noise) at (α, β) with the GPU kernels currently loaded, and saves the same
# plot_reconstruction_results figure the distributed code does.
function _gpu_reconstruction_plot(g, object, noise, α, β, jhp, extra_title, savefile)
    noisy_image = gpu_make_noisy_image(g.gim, object, noise, jhp.imghp.noise_type)
    result = gpu_reconstruct_Tmap_and_zmap(g.gim, noisy_image, α, β, jhp; objective_scale = :auto)
    image_opt = gpu_make_image(g.gim, result.object_opt)
    plot_reconstruction_results(object, result.object_opt, noisy_image, image_opt; extra_title, savefile)
    result
end

# on_checkpoint for train_outer_optimization_gpu: at every checkpoint, reconstructs the run's test
# object (the same seeded object/noise draw as reconstruction_initial/final.png) with the checkpoint's
# lens and α/β, into run_folder/reconstruction_checkpoint.png (overwritten each time, like the other
# checkpoint files; the same file name and plot as save_checkpoint_report_gpu's). Costs one PSF
# computation and one reconstruction per checkpoint (~12 s at production size, ~1.5% of a run at
# save_every = 25). A failure is logged, not thrown, so it never stops training.
function _gpu_checkpoint_reconstruction(g, run_folder, test_object, test_noise, jhp; verbose = true)
    function (iteration, geoms, α, β)
        try
            gpu_compute_fftPSFs!(g.pm, g.gim, geoms)   # the checkpoint geoms' kernels (the loaded ones are pre-update)
            _gpu_reconstruction_plot(g, test_object, test_noise, α, β, jhp,
                "checkpoint @ iteration $iteration: α = $α, β = $β", joinpath(run_folder, "reconstruction_checkpoint.png"))
            verbose && @info "Saved checkpoint reconstruction" iteration
        catch err
            @warn "Checkpoint reconstruction failed at iteration $iteration -- training continues" exception = (err, catch_backtrace())
        end
        nothing
    end
end

# The two human-readable extra test objects (MIT logo, Gaussian), spanning the random objects' T and
# z extents -- as endtoend_opt.jl builds them. The MIT object needs objdata/MIT<objN>.csv (+
# _zmap.csv); without them it's left out (with a warning) rather than failing the job.
function default_extra_test_objects(php, imghp)
    Tlb, Tub = get_object_Textent(imghp.object_type)
    zlb_μm, zub_μm = get_object_zextent(imghp.object_type)
    objects = Pair{String, AbstractObjectType}[]
    mit_T, mit_z = "objdata/MIT$(imghp.objN).csv", "objdata/MIT$(imghp.objN)_zmap.csv"
    if isfile(mit_T) && isfile(mit_z)
        push!(objects, "MIT" => LoadedObject(Tmap_path = mit_T, zmap_path = mit_z, Tlb = Tlb, Tub = Tub, zlb_μm = zlb_μm, zub_μm = zub_μm, php = php))
    else
        @warn "No $mit_T / $mit_z -- leaving out the MIT test object"
    end
    push!(objects, "Gaussian" => GaussianObject(Tlb = Tlb, Tub = Tub, std_dev_T = imghp.objN / 4,
                                                zlb_μm = zlb_μm, zub_μm = zub_μm, std_dev_z = imghp.objN / 4, php = php))
    objects
end

_draw_test_objects(php, imghp, extra_test_objects) = (
    with_tuning_rng(php, imghp) do
        (get_object(imghp), generate_noise(imghp))
    end,
    [name => with_tuning_rng(php, imghp, name) do
         (get_object(object_type, imghp), generate_noise(imghp))
     end
     for (name, object_type) in extra_test_objects])

# Code version of the package checkout that's running: branch, commit, and any uncommitted changes
# to tracked files (untracked files ignored). Best-effort -- never fails the run.
function _git_provenance(dir = dirname(@__DIR__))
    try
        git(args...) = readchomp(Cmd(`git -C $dir $args`))
        branch = git("rev-parse", "--abbrev-ref", "HEAD")
        commit = git("rev-parse", "HEAD")
        modified = filter(!isempty, split(git("status", "--porcelain", "--untracked-files=no"), '\n'))
        "git branch: $branch\ngit commit: $commit\n" *
            (isempty(modified) ? "uncommitted changes to tracked files: none\n" :
             "uncommitted changes to tracked files:\n" * join("  " .* modified, "\n") * "\n")
    catch err
        "git provenance unavailable: $(sprint(showerror, err))\n"
    end
end

_write_backend_note(run_folder) = write(joinpath(run_folder, "backend.txt"),
    "GPU (single node): $(CUDA.functional() ? CUDA.name(CUDA.device()) : "no functional CUDA device")\n" *
    "Julia threads: $(Threads.nthreads())\n" * _git_provenance())

# GPU analogue of run_and_save_outer_optimization_distributed (src/optimize.jl) -- see its comment
# for the run-folder contents. Differences: the history additionally has per-step timing columns
# (see train_outer_optimization_gpu), run_folder/backend.txt records the device, and α, β must be
# numbers: the starting point (lens, α, β, PSF_scale) is resolved beforehand from the baseline
# library by resolve_start_gpu (src/gpu_baselines.jl). Passing its result as `start` records the
# library entries used in run_folder/baselines_used/; passing tunehp adds it to params.txt. With
# evalhp (and tunehp), the run is evaluated against the baselines when training ends (see
# _evaluate_at_end).
function run_and_save_outer_optimization_gpu(g, geoms, α, β, jhp::JobHyperParams, PSF_scale, system_params;
    verbose = true, extra_test_objects::Vector{<:Pair{String, <:AbstractObjectType}} = Pair{String, AbstractObjectType}[],
    start = nothing, tunehp = nothing, evalhp = nothing)
    @unpack php, imghp, rechp, opthp = jhp
    (α isa Real && β isa Real) ||
        error("run_and_save_outer_optimization_gpu: α, β must be numbers (got $α, $β) -- resolve :tuned with resolve_start_gpu first")

    root = ensure_optdata_folder()
    datetime = now()
    run_folder = joinpath(root, "opt_$(datetime)")
    mkdir(run_folder)
    write_params_summary(joinpath(run_folder, "params.txt"), php, imghp, opthp, rechp, system_params, PSF_scale)
    tunehp === nothing || open(io -> (println(io); write_param_lines(io, :tunehp, tunehp)), joinpath(run_folder, "params.txt"), "a")
    _write_backend_note(run_folder)
    if start !== nothing
        notes = "starting α = $(start.α) [$(start.α_source)]\nstarting β = $(start.β) [$(start.β_source)]"
        αβ_lens = get(start, :αβ_lens, nothing)
        if αβ_lens === nothing || αβ_lens.dir == start.lens.dir
            save_baselines_used(run_folder, start.setup, start.lens, start.tuning; role = "start", notes)
        else   # α/β tuned on another lens (:tuned_monochromatic): record both lenses, the tuning under its own lens
            save_baselines_used(run_folder, start.setup, start.lens; role = "start", notes)
            save_baselines_used(run_folder, start.setup, αβ_lens, start.tuning; role = "start α/β (tuning of this lens)", notes)
        end
    end

    (test_object, test_noise), extra_draws = _draw_test_objects(php, imghp, extra_test_objects)

    verbose && @info "Computing initial-state geoms/PSFs/reconstruction comparison artifacts"
    geoms_init_flat = vec(geoms)
    PSFs_initial = gpu_PSFs_at(g, geoms)
    plot_geoms(geoms_init_flat, php; savefile = "$(run_folder)/geoms_initial.png")
    _gpu_reconstruction_plot(g, test_object, test_noise, α, β, jhp,
        "initial state: α = $α, β = $β", "$(run_folder)/reconstruction_initial.png")
    for (name, (obj, noise)) in extra_draws
        _gpu_reconstruction_plot(g, obj, noise, α, β, jhp,
            "$name | initial state: α = $α, β = $β", "$(run_folder)/reconstruction_initial_$(name).png")
    end

    out = train_outer_optimization_gpu(g.gim, geoms, α, β, g.pm, jhp, PSF_scale;
        run_folder = run_folder, datetime = datetime, verbose = verbose,
        on_checkpoint = _gpu_checkpoint_reconstruction(g, run_folder, test_object, test_noise, jhp; verbose))

    _gpu_save_final_artifacts(g, run_folder, out, geoms_init_flat, PSFs_initial, test_object, test_noise, extra_draws, jhp; verbose)
    results_file = joinpath(run_folder, "results.jld2")
    verbose && @info "Saved results" file=results_file
    evaluation = _evaluate_at_end(g, run_folder, tunehp, evalhp, extra_test_objects; verbose)
    (; results_file, run_folder, geoms = out.geoms, α = out.α, β = out.β, history = out.history, evaluation)
end

# Continues a run from its latest checkpoint (results.jld2 in source_folder) into a NEW run folder
# (the source is left untouched): same php/imghp/opthp/rechp and PSF_scale as the source (taken from
# its checkpoint, so jhp must be built from those), iterations checkpoint+1 : jhp.opthp.maxeval, the
# source's history carried over so history.csv / the loss and α/β plots cover the whole run, and the
# source's initial geoms kept as geoms_init_flat (so the final initial-vs-final comparison is against
# the true start). Restores the Adam state if the source saved one (optimizer_state.jld2, at the same
# iteration); otherwise Adam restarts fresh -- its first few steps are then ≈ learning_rate per
# parameter (sign-like), until its moment estimates rebuild. Writes resumed_from.txt, and
# reconstruction_resumed*.png at the starting (checkpoint) state.
function resume_and_save_outer_optimization_gpu(g, source_folder, jhp::JobHyperParams, system_params;
    verbose = true, extra_test_objects::Vector{<:Pair{String, <:AbstractObjectType}} = Pair{String, AbstractObjectType}[],
    tunehp = nothing, evalhp = nothing)
    @unpack php, imghp, rechp, opthp = jhp
    state = load_checkpoint_state(source_folder)
    (state.php.num_unit_cells == php.num_unit_cells && state.imghp.PSF_zlen == imghp.PSF_zlen && state.php.freq_order == php.freq_order) ||
        error("jhp doesn't match the checkpoint's parameters -- build it from load_checkpoint_state(source_folder)")
    last_iteration = state.history[end].iteration
    optimizer_state = load_optimizer_state(source_folder, last_iteration)
    PSF_scale = state.PSF_scale
    gpu_set_PSF_scale!(g.pm, PSF_scale)
    geoms = unflatten_square_matrix(state.geoms_opt_flat)
    α, β = state.α_opt, state.β_opt

    root = ensure_optdata_folder()
    datetime = now()
    run_folder = joinpath(root, "opt_$(datetime)")
    mkdir(run_folder)
    write_params_summary(joinpath(run_folder, "params.txt"), php, imghp, opthp, rechp, system_params, PSF_scale)
    _write_backend_note(run_folder)
    write(joinpath(run_folder, "resumed_from.txt"),
        "resumed from: $(abspath(source_folder))\n" *
        "checkpoint iteration: $last_iteration (this run: iterations $(last_iteration + 1) to $(opthp.maxeval))\n" *
        "α = $α, β = $β, PSF_scale = $PSF_scale\n" *
        "Adam state: $(optimizer_state === nothing ? "not saved by the source run -- restarted fresh" : "restored from optimizer_state.jld2")\n")
    verbose && @info "Resuming" source_folder last_iteration α β adam_state_restored = optimizer_state !== nothing

    (test_object, test_noise), extra_draws = _draw_test_objects(php, imghp, extra_test_objects)
    geoms_init_flat = state.geoms_init_flat
    PSFs_initial = gpu_PSFs_at(g, unflatten_square_matrix(geoms_init_flat))
    plot_geoms(geoms_init_flat, php; savefile = "$(run_folder)/geoms_initial.png")
    gpu_PSFs_at(g, geoms)                       # load the checkpoint geoms' kernels for the reconstructions below
    _gpu_reconstruction_plot(g, test_object, test_noise, α, β, jhp,
        "resumed @ iteration $last_iteration: α = $α, β = $β", "$(run_folder)/reconstruction_resumed.png")
    for (name, (obj, noise)) in extra_draws
        _gpu_reconstruction_plot(g, obj, noise, α, β, jhp,
            "$name | resumed @ iteration $last_iteration: α = $α, β = $β", "$(run_folder)/reconstruction_resumed_$(name).png")
    end

    out = train_outer_optimization_gpu(g.gim, geoms, α, β, g.pm, jhp, PSF_scale;
        run_folder, datetime, verbose, start_iteration = last_iteration + 1, history = state.history,
        geoms_init_flat, optimizer_state,
        on_checkpoint = _gpu_checkpoint_reconstruction(g, run_folder, test_object, test_noise, jhp; verbose))

    _gpu_save_final_artifacts(g, run_folder, out, geoms_init_flat, PSFs_initial, test_object, test_noise, extra_draws, jhp; verbose)
    results_file = joinpath(run_folder, "results.jld2")
    verbose && @info "Saved results" file=results_file
    evaluation = _evaluate_at_end(g, run_folder, tunehp, evalhp, extra_test_objects; verbose)
    (; results_file, run_folder, geoms = out.geoms, α = out.α, β = out.β, history = out.history, evaluation)
end

# End-of-run evaluation against the baselines (evaluate_run_gpu, src/gpu_baselines.jl), if evalhp
# and tunehp are given. A failure here is logged, not thrown: training's results are already saved,
# and the evaluation can be rerun on its own (scripts/gpu/evaluate_run_gpu.jl).
function _evaluate_at_end(g, run_folder, tunehp, evalhp, extra_test_objects; verbose = true)
    (evalhp === nothing || tunehp === nothing) && return nothing
    try
        evaluate_run_gpu(g, run_folder, tunehp, evalhp; extra_test_objects, verbose)
    catch err
        @error "End-of-run evaluation failed -- training results are saved; rerun it with scripts/gpu/evaluate_run_gpu.jl" run_folder exception = (err, catch_backtrace())
        nothing
    end
end

# End-of-run artifacts shared by run_and_save_outer_optimization_gpu and
# resume_and_save_outer_optimization_gpu: final geoms/PSFs/reconstructions and the initial-vs-final
# comparisons.
function _gpu_save_final_artifacts(g, run_folder, out, geoms_init_flat, PSFs_initial, test_object, test_noise, extra_draws, jhp; verbose = true)
    @unpack php = jhp
    verbose && @info "Computing final-state geoms/PSFs/reconstruction comparison artifacts"
    geoms_final_flat = vec(out.geoms)
    PSFs_final = gpu_PSFs_at(g, out.geoms)      # also loads the final geoms' kernels for the reconstructions
    plot_geoms(geoms_final_flat, php; savefile = "$(run_folder)/geoms_final.png")
    _gpu_reconstruction_plot(g, test_object, test_noise, out.α, out.β, jhp,
        "final state: α = $(out.α), β = $(out.β)", "$(run_folder)/reconstruction_final.png")
    for (name, (obj, noise)) in extra_draws
        _gpu_reconstruction_plot(g, obj, noise, out.α, out.β, jhp,
            "$name | final state: α = $(out.α), β = $(out.β)", "$(run_folder)/reconstruction_final_$(name).png")
    end

    plot_geoms_comparison(geoms_init_flat, geoms_final_flat, php; savefile = "$(run_folder)/geoms_comparison.png")
    _gpu_save_PSF_mosaics(g, run_folder, PSFs_initial, PSFs_final, php)
    nothing
end

# PSF mosaics of the initial lens and a later one (name "final", or "checkpoint" for a checkpoint
# report), each pair on one shared color scale so they compare directly:
#   PSFs_{initial,<name>}_crop48.png           48×48 px around the later lens's focal spot, linear, raw
#   PSFs_{initial,<name>}_full_raw.png         full frame, 4×4-averaged, linear, raw (shows any
#                                              secondary focal spots outside the crop at true brightness)
#   PSFs_{initial,<name>}_full_normalized.png  the same, each PSF divided by its total
#   PSFs_{initial,<name>}_full_log.png         full frame, 4×4-averaged, log scale, raw
# `only`: a collection of suffixes to draw (default: all four), e.g. to add new plot types to
# finished runs (scripts/gpu/add_run_PSF_mosaics_gpu.jl) without redrawing the others.
function _gpu_save_PSF_mosaics(g, run_folder, PSFs_initial, PSFs_later, php; name = "final", label = "final lens", only = nothing)
    center = Tuple(argmax(sum(PSFs_later)))     # the same crop window for both
    full = (; crop = typemax(Int), bin = 4, center)
    for (suffix, view) in (("crop48", (; crop = 48, bin = 1, log_scale = false, normalize = false, center)),
                           ("full_raw", (; full..., log_scale = false, normalize = false)),
                           ("full_normalized", (; full..., log_scale = false, normalize = true)),
                           ("full_log", (; full..., log_scale = true, normalize = false)))
        only === nothing || suffix in only || continue
        vrange = PSFs_mosaic_vrange((PSFs_initial, PSFs_later), g.PSF_zcoords, g.freqs, php; view...)
        kind = view.normalize ? "each PSF divided by its total" : "raw"
        for (n, lab, other, PSFs) in (("initial", "initial lens", name, PSFs_initial), (name, label, "initial", PSFs_later))
            plot_PSFs_mosaic(PSFs, g.PSF_zcoords, g.freqs, php; view..., vrange,
                title = "$lab, $kind (color scale shared with PSFs_$(other)_$suffix.png)",
                savefile = joinpath(run_folder, "PSFs_$(n)_$suffix.png"))
        end
    end
end

# GPU analogue of save_checkpoint_report (src/optimize.jl) -- same artifacts and file names (see its
# comment), except the PSFs, which are drawn as mosaics (_gpu_save_PSF_mosaics:
# PSFs_{initial,checkpoint}_{crop48,full_raw,full_normalized,full_log}.png) instead of PSFs_{initial,checkpoint}.png grids.
# Works on any run folder (CPU or GPU run), since it only needs results.jld2.
function save_checkpoint_report_gpu(g, run_folder, iteration, geoms_init_flat, geoms_opt_flat, α_opt, β_opt, jhp::JobHyperParams;
    extra_test_objects::Vector{<:Pair{String, <:AbstractObjectType}} = Pair{String, AbstractObjectType}[], verbose = true)
    @unpack php, imghp = jhp
    (test_object, test_noise), extra_draws = _draw_test_objects(php, imghp, extra_test_objects)
    verbose && @info "Computing checkpoint geoms/PSFs/reconstruction comparison artifacts (GPU)" iteration

    # order matters: the reconstructions below need the checkpoint geoms' kernels loaded last
    PSFs_initial = gpu_PSFs_at(g, unflatten_square_matrix(geoms_init_flat))
    PSFs_checkpoint = gpu_PSFs_at(g, unflatten_square_matrix(geoms_opt_flat))

    _gpu_reconstruction_plot(g, test_object, test_noise, α_opt, β_opt, jhp,
        "checkpoint @ iteration $iteration: α = $α_opt, β = $β_opt", "$(run_folder)/reconstruction_checkpoint.png")
    for (name, (obj, noise)) in extra_draws
        _gpu_reconstruction_plot(g, obj, noise, α_opt, β_opt, jhp,
            "$name | checkpoint @ iteration $iteration: α = $α_opt, β = $β_opt", "$(run_folder)/reconstruction_checkpoint_$(name).png")
    end

    plot_geoms_comparison(geoms_init_flat, geoms_opt_flat, php;
        final_label = "checkpoint (iteration $iteration)", savefile = "$(run_folder)/geoms_comparison_checkpoint.png")
    _gpu_save_PSF_mosaics(g, run_folder, PSFs_initial, PSFs_checkpoint, php;
        name = "checkpoint", label = "checkpoint lens (iteration $iteration)")

    verbose && @info "Saved checkpoint report" run_folder iteration
    nothing
end
