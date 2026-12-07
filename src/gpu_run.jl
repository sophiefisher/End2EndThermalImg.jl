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
    plans_n2f, _ = get_fft_plans(php, imghp)
    n2f_kernels = get_n2f_kernels(freqs, plans_n2f, php, imghp)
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
# for the run-folder contents. Differences: α/β must be literal (:auto is not supported on the GPU
# path yet), the history additionally has per-step timing columns (see train_outer_optimization_gpu),
# and run_folder/backend.txt records the device.
function run_and_save_outer_optimization_gpu(g, geoms, α, β, jhp::JobHyperParams, PSF_scale, system_params;
    verbose = true, extra_test_objects::Vector{<:Pair{String, <:AbstractObjectType}} = Pair{String, AbstractObjectType}[])
    @unpack php, imghp, rechp, opthp = jhp
    (α === :auto || β === :auto) && error("α_init/β_init = :auto is not supported on the GPU path yet -- " *
        "set literal values (e.g. via E2E_ALPHA_INIT/E2E_BETA_INIT), or use scripts/endtoend_opt.jl")

    root = ensure_optdata_folder()
    datetime = now()
    run_folder = joinpath(root, "opt_$(datetime)")
    mkdir(run_folder)
    write_params_summary(joinpath(run_folder, "params.txt"), php, imghp, opthp, rechp, system_params, PSF_scale)
    _write_backend_note(run_folder)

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
        run_folder = run_folder, datetime = datetime, verbose = verbose)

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
    PSF_vmin = minimum(minimum(minimum.(PSFs)) for PSFs in (PSFs_initial, PSFs_final))
    PSF_vmax = maximum(maximum(maximum.(PSFs)) for PSFs in (PSFs_initial, PSFs_final))
    plot_PSFs_grid(PSFs_initial, g.PSF_zcoords, g.freqs; vmin = PSF_vmin, vmax = PSF_vmax,
        extra_title = "initial", savefile = "$(run_folder)/PSFs_initial.png")
    plot_PSFs_grid(PSFs_final, g.PSF_zcoords, g.freqs; vmin = PSF_vmin, vmax = PSF_vmax,
        extra_title = "final", savefile = "$(run_folder)/PSFs_final.png")

    results_file = joinpath(run_folder, "results.jld2")
    verbose && @info "Saved results" file=results_file
    (; results_file, run_folder, geoms = out.geoms, α = out.α, β = out.β, history = out.history)
end

# GPU analogue of save_checkpoint_report (src/optimize.jl) -- same artifacts and file names (see its
# comment). Works on any run folder (CPU or GPU run), since it only needs results.jld2.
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
    PSF_vmin = minimum(minimum(minimum.(PSFs)) for PSFs in (PSFs_initial, PSFs_checkpoint))
    PSF_vmax = maximum(maximum(maximum.(PSFs)) for PSFs in (PSFs_initial, PSFs_checkpoint))
    plot_PSFs_grid(PSFs_initial, g.PSF_zcoords, g.freqs; vmin = PSF_vmin, vmax = PSF_vmax,
        extra_title = "initial", savefile = "$(run_folder)/PSFs_initial.png")
    plot_PSFs_grid(PSFs_checkpoint, g.PSF_zcoords, g.freqs; vmin = PSF_vmin, vmax = PSF_vmax,
        extra_title = "checkpoint @ iteration $iteration", savefile = "$(run_folder)/PSFs_checkpoint.png")

    verbose && @info "Saved checkpoint report" run_folder iteration
    nothing
end
