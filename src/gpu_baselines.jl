# Baseline library: lenses with their tuned regularization weights (α, β), cached on disk so a
# lens is designed and tuned once per physical setup and reused by every job that needs it (the
# end-to-end job's starting point, the end-of-run evaluation, standalone tuning jobs).
#
#   baselines/                                   one library per clone (cwd), not in git
#     index.csv                                  one row per setup
#     <label>_<hash>/                            SETUP: php, imghp, rechp except α_init/β_init
#       setup.txt                                  (+ BASELINE_CACHE_VERSION); label e.g. 10-30cm_fo40_z65
#       psf_scale.jld2, psf_scale.txt            PSF_scale from the uniform lens, used for every lens
#       <kind>_<geoms hash>/                     LENS: e.g. uniform_7b21d4aa, monochromatic_e18c22f0
#         lens.txt, lens.jld2                    spec (if any), geoms hash, source, design history
#         geoms.jld2, geoms.png, design_objective_history.png,
#         PSFs_mosaic_crop48_{raw,normalized}.png (48×48 px around the focal spot, linear),
#         PSFs_mosaic_full_{raw,normalized}.png (full frame, 4×4-averaged, linear),
#         PSFs_mosaic_full_log.png (full frame, 4×4-averaged, log scale, raw)
#         COMPLETE
#         tune_K<K>_seed<seed>_<hash>/           TUNING: all of TuneHyperParams
#           tune.txt, sweep.csv, refine.csv, sweep_heatmap.png, refine_history.png,
#           result.txt, result.jld2, reconstruction_<k>.png, COMPLETE
#
# Keys are hashes of plain-text parameter listings (write_param_lines, FNV-1a -- the same scheme as
# tuning_seed), so the same parameters always give the same folder names, on any machine.
#
# Lenses with a spec (UniformLens(), MonochromaticLens(), AchromaticLens()) are found by their spec text, library
# first: a later request never redesigns a lens the library already has, even if inversedesign/ is
# empty. Lenses without a spec (e.g. an end-to-end result) are found by their geoms hash.
#
# An entry counts only once its COMPLETE marker exists (written last); a folder without one is a
# leftover from a cancelled job and is rebuilt. Concurrent jobs coordinate through lock
# directories (mkdir is atomic): the second job waits, then finds the first one's result.
#
# `g`: the NamedTuple from gpu_setup.

# Bump to invalidate every cached setup (and so every lens and tuning under it), e.g. after a
# physics/reconstruction code change that changes results.
const BASELINE_CACHE_VERSION = 1

baselines_root() = "baselines"

# ---------------------------------------------------------------------------------------------
# lens specs (the types are in src/prepare.jl, so OptimizeHyperParams.geoms_init can hold one)

lens_kind(::UniformLens) = "uniform"
lens_kind(::MonochromaticLens) = "monochromatic"
lens_kind(::AchromaticLens) = "achromatic"

# Full, explicit description of the lens a spec produces in this setup -- every setting written
# out (not "default"), so a change in a default is a different spec. Matched as text.
lens_spec_text(::UniformLens, php, imghp) =
    "spec = UniformLens()\npillar_width_μm = $((php.pillar_width_lb_μm + php.pillar_width_ub_μm) / 2)\n"

function lens_spec_text(s::MonochromaticLens, php, imghp)
    zcoords = get_PSF_zcoords(imghp)
    freqs = get_freq_chebpoints(php)
    zc = zcoords[cld(length(zcoords), 2)] * php.wavcen
    fc = freqs[cld(length(freqs), 2)]
    "spec = MonochromaticLens()\nmaxeval = $(s.maxeval)\nxtol_rel = $(s.xtol_rel)\n" *
    "design_start = uniform\ntarget_objective = 1.0\n" *
    "wavelength_μm = $(php.wavcen / fc) (centre frequency)\nfocus_depth_μm = $zc (centre PSF depth)\n"
end

function lens_spec_text(s::AchromaticLens, php, imghp)
    zcoords = get_PSF_zcoords(imghp)
    zc = zcoords[cld(length(zcoords), 2)] * php.wavcen
    "spec = AchromaticLens()\nmaxeval = $(s.maxeval)\nxtol_rel = $(s.xtol_rel)\nineq_tol = $(s.ineq_tol)\ndual_ftol_rel = $(s.dual_ftol_rel)\n" *
    "design_start = uniform\ntarget_objective = 1.0\n" *
    "objective = max over geoms of min over all $(php.freq_order + 1) Chebyshev frequencies of the raw centre PSF pixel\n" *
    "wavelengths_μm = $(php.λlb_μm)-$(php.λub_μm)\nfocus_depth_μm = $zc (centre PSF depth)\n"
end

# Geoms for a spec, NOT via the library: (; geoms, source, design) where design is nothing or
# (; objective_history, return_value, run_folder).
lens_geoms(::UniformLens, php, imghp; kwargs...) =
    (; geoms = initialize_geoms(php, "uniform"), source = "initialize_geoms(php, \"uniform\")", design = nothing)

function lens_geoms(s::MonochromaticLens, php, imghp; device = CuArray, force_redesign = false, verbose = true)
    settings = (; geoms_init_type = "uniform", xtol_rel = s.xtol_rel, maxeval = s.maxeval, target_objective = 1.0)
    match = force_redesign ? nothing : find_matching_monochromatic_design(php, imghp; design_settings = settings)
    if match === nothing
        verbose && @info "No matching monochromatic design in inversedesign/; designing one" s.maxeval s.xtol_rel
        out = design_monochromatic_lens_gpu(php, imghp; xtol_rel = s.xtol_rel, maxeval = s.maxeval, device, verbose)
        match = out.run_folder
    else
        verbose && @info "Using monochromatic design from inversedesign/" match
    end
    _designed_lens(match)
end

function lens_geoms(s::AchromaticLens, php, imghp; device = CuArray, force_redesign = false, verbose = true)
    # optimizer = "gpu_mma": design_achromatic_lens_gpu's default optimizer (src/mma.jl), recorded in its settings
    settings = (; geoms_init_type = "uniform", xtol_rel = s.xtol_rel, maxeval = s.maxeval, ineq_tol = s.ineq_tol, target_objective = 1.0,
                  optimizer = "gpu_mma", dual_ftol_rel = s.dual_ftol_rel)
    match = force_redesign ? nothing : find_matching_design("achromatic", php, imghp; design_settings = settings)
    if match === nothing
        verbose && @info "No matching achromatic design in inversedesign/; designing one" s.maxeval s.xtol_rel s.ineq_tol s.dual_ftol_rel
        out = design_achromatic_lens_gpu(php, imghp; xtol_rel = s.xtol_rel, maxeval = s.maxeval, ineq_tol = s.ineq_tol,
                                         dual_ftol_rel = s.dual_ftol_rel, device, verbose)
        match = out.run_folder
    else
        verbose && @info "Using achromatic design from inversedesign/" match
    end
    _designed_lens(match)
end

# objective_opt: the optimum NLopt returned (the best feasible point) -- not the last evaluation,
# which for the achromatic design's constrained problem can be an infeasible trial point
function _designed_lens(run_folder)
    saved = JLD2.load(joinpath(run_folder, "results.jld2"))
    history = saved["objective_history"]
    objective_opt = get(saved, "objective_opt", isempty(history) ? NaN : history[end])
    (; geoms = unflatten_square_matrix(saved["geoms_opt_flat"]), source = run_folder,
       design = (; objective_history = history, objective_opt, return_value = saved["return_value"], run_folder))
end

# The library calls lens_geoms with the setup too; specs that don't need it (everything except a
# hyperspectral lens, whose design depends on the setup's PSF_scale) ignore it.
lens_geoms(spec::AbstractLensSpec, php, imghp, setup; kwargs...) = lens_geoms(spec, php, imghp; kwargs...)

lens_kind(::HyperspectralLens) = "hyperspectral"

function lens_spec_text(s::HyperspectralLens, php, imghp)
    ch = hyperspectral_channels(php, imghp, s.n_freqs, s.n_depths)
    "spec = HyperspectralLens()\nn_freqs = $(s.n_freqs)\nn_depths = $(s.n_depths)\nα = $(s.α)\n" *
    "optimize_α = $(s.optimize_α)\nα_decades = $(s.α_decades)\nnoise_scale = $(s.noise_scale)\nntrain = $(s.ntrain)\n" *
    "seed = $(s.seed)\nmaxeval = $(s.maxeval)\nxtol_rel = $(s.xtol_rel)\ncg_reltol = $(s.cg_reltol)\ncg_maxiter = $(s.cg_maxiter)\n" *
    (s.blur_px > 0 ? "blur_px = $(s.blur_px)\n" : "") *
    "design_start = uniform\ntraining_objects = $(hyperspectral_training_objects_text(s.blur_px))\ntraining_noise = RelativeNoise, one fixed draw per object\n" *
    "channel_wavelengths_μm = $(join(ch.λ_μm, ", "))\nchannel_depths_μm = $(join(ch.z_μm, ", "))\n"
end

function lens_geoms(s::HyperspectralLens, php, imghp, setup; device = CuArray, force_redesign = false, verbose = true)
    ch = hyperspectral_channels(php, imghp, s.n_freqs, s.n_depths)
    match = force_redesign ? nothing : find_matching_hyperspectral_design(php, imghp, hyperspectral_design_settings(s, ch, setup.PSF_scale))
    if match === nothing
        verbose && @info "No matching hyperspectral design in inversedesign/; designing one" s
        match = design_hyperspectral_lens_gpu(php, imghp, s, setup.PSF_scale; device, verbose).run_folder
    else
        verbose && @info "Using hyperspectral design from inversedesign/" match
    end
    saved = JLD2.load(joinpath(match, "results.jld2"))
    # designs from before summary.txt existed have no summary (and a training-only loss plot)
    summary_file = joinpath(match, "summary.txt")
    # the design returns its best evaluation, so the optimal objective is the history's minimum
    history = saved["loss_history"]
    (; geoms = unflatten_square_matrix(saved["geoms_opt_flat"]), source = match,
       design = (; objective_history = history, objective_opt = isempty(history) ? NaN : minimum(history),
                 return_value = saved["return_value"], run_folder = match,
                 summary = isfile(summary_file) ? read(summary_file, String) : "",
                 history_plot = haskey(saved, "test_loss_history") ? joinpath(match, "loss_history.png") : ""))
end
lens_geoms(s::HyperspectralLens, php, imghp; kwargs...) =
    error("a HyperspectralLens is designed at the setup's PSF_scale -- get it through the library (library_lens), which passes the setup")

# Short name for a lens in evaluation tables and plots: distinct for each hyperspectral
# configuration, so several of them can be compared in one evaluation.
lens_label(spec::AbstractLensSpec) = lens_kind(spec)
lens_label(s::HyperspectralLens) = "hyperspectral $(s.n_freqs)×$(s.n_depths)" * (s.blur_px > 0 ? " (blur $(s.blur_px) px)" : "")

const _LENS_SPEC_TYPES = (UniformLens, MonochromaticLens, AchromaticLens, HyperspectralLens)

"""
    lens_spec_from_entry(dir, php, imghp) -> AbstractLensSpec

The spec a library lens entry (a folder in a setup, e.g. baselines/<setup>/hyperspectral_9e4a0ad6)
was made from, rebuilt from its saved spec text -- so an existing entry can be tuned or used as an
evaluation baseline without typing in its settings (for a hyperspectral lens, α is the design's
starting α, which has no default). Errors unless the rebuilt spec gives back exactly that text,
i.e. unless library_lens will find this entry rather than design a new lens.
"""
function lens_spec_from_entry(dir, php, imghp)
    isfile(joinpath(dir, "lens.jld2")) || error("$dir is not a library lens entry (no lens.jld2)")
    text = JLD2.load(joinpath(dir, "lens.jld2"), "spec_text")
    isempty(text) && error("$dir was added by its geoms (e.g. an end-to-end lens), not from a spec")
    lines = split(chomp(text), '\n')
    m = match(r"^spec = (\w+)\(\)$", lines[1])
    m === nothing && error("$dir: unexpected spec text (first line \"$(lines[1])\")")
    i = findfirst(t -> string(nameof(t)) == m[1], _LENS_SPEC_TYPES)
    i === nothing && error("$dir: unknown lens spec type $(m[1])")
    T = _LENS_SPEC_TYPES[i]
    kwargs = Dict{Symbol, Any}()
    for line in lines[2:end]
        k = findfirst(" = ", line)
        k === nothing && continue
        f = Symbol(line[1:prevind(line, first(k))])
        f in fieldnames(T) && (kwargs[f] = parse(fieldtype(T, f), line[nextind(line, last(k)):end]))
    end
    spec = T(; kwargs...)
    lens_spec_text(spec, php, imghp) == text ||
        error("$dir: the spec rebuilt from its text ($spec) does not reproduce that text exactly (made with other settings or code?)")
    spec
end

# ---------------------------------------------------------------------------------------------
# hashing, locks, small file helpers

function _fnv1a64_bytes(bytes)
    h = 0xcbf29ce484222325
    @inbounds for b in bytes
        h = (h ⊻ b) * 0x00000100000001b3
    end
    h
end
_hash8(s::AbstractString) = string(_fnv1a64_bytes(codeunits(s)); base = 16, pad = 16)[1:8]
_hash8(A::AbstractArray{Float64}) = string(_fnv1a64_bytes(reinterpret(UInt8, vec(collect(A)))); base = 16, pad = 16)[1:8]

_complete(dir) = isfile(joinpath(dir, "COMPLETE"))
_mark_complete(dir) = write(joinpath(dir, "COMPLETE"), "$(now())\n")

# write via a temporary file + rename, so a reader never sees a half-written file
function _atomic_write(path, content)
    tmp = path * ".tmp_$(getpid())"
    write(tmp, content)
    mv(tmp, path; force = true)
end

_owner_text() = "host = $(gethostname())\npid = $(getpid())\nslurm_job_id = $(get(ENV, "SLURM_JOB_ID", "none"))\nstarted = $(now())\n"

# A lock held longer than this without a heartbeat (lockdir/heartbeat mtime) is taken to be left behind by a
# cancelled job. Holders heartbeat at least every reconstruction; the longest unheartbeated step is
# a lens design (~15 min for 2000 iterations at 10-30 cm), so this is generous.
const LIBRARY_LOCK_STALE_SECONDS = 2 * 3600.0

# Runs f(heartbeat) while holding the lock directory `lockdir`. If another job holds it, waits
# (polling) until it's released or goes stale. Callers re-check for a COMPLETE result inside f,
# since the previous holder has usually just produced it.
function with_library_lock(f, lockdir; poll = 30.0, stale = LIBRARY_LOCK_STALE_SECONDS, verbose = true)
    announced = false
    while true
        acquired = try
            mkdir(lockdir); true
        catch err
            isdir(lockdir) || rethrow()
            false
        end
        acquired && break
        age = time() - max(mtime(lockdir), mtime(joinpath(lockdir, "heartbeat")))   # mtime = 0 if missing
        if age > stale
            @warn "Removing stale library lock (no heartbeat for $(round(age / 60, digits = 1)) min)" lockdir
            rm(lockdir; recursive = true, force = true)
            continue
        end
        if verbose && !announced
            owner = isfile(joinpath(lockdir, "owner.txt")) ? replace(read(joinpath(lockdir, "owner.txt"), String), "\n" => "; ") : "unknown"
            @info "Waiting for another job's library lock" lockdir owner
            announced = true
        end
        sleep(poll)
    end
    write(joinpath(lockdir, "owner.txt"), _owner_text())
    heartbeat() = (touch(joinpath(lockdir, "heartbeat")); nothing)
    heartbeat()
    try
        f(heartbeat)
    finally
        rm(lockdir; recursive = true, force = true)
    end
end

# ---------------------------------------------------------------------------------------------
# setup

function setup_key_text(php, imghp, rechp)
    io = IOBuffer()
    println(io, "baseline_cache_version = ", BASELINE_CACHE_VERSION)
    write_param_lines(io, :php, php)
    write_param_lines(io, :imghp, imghp)
    println(io, "rechp (all fields except α_init, β_init):")
    for f in fieldnames(typeof(rechp))
        f in (:α_init, :β_init) && continue
        write_param_lines(io, f, getfield(rechp, f); indent = "  ")
    end
    println(io, "PSF_scale reference = uniform lens, gpu_choose_PSF_scale!")
    String(take!(io))
end

_short(x) = (s = string(round(x, sigdigits = 3)); endswith(s, ".0") ? s[1:end-2] : s)

function setup_label(php, imghp)
    near_μm, far_μm = -imghp.PSF_zub_μm, -imghp.PSF_zlb_μm
    dist = far_μm >= 1e6 ? "$(_short(near_μm / 1e6))-$(_short(far_μm / 1e6))m" : "$(_short(near_μm / 1e4))-$(_short(far_μm / 1e4))cm"
    "$(dist)_fo$(php.freq_order)_z$(imghp.PSF_zlen)"
end

"""
    baseline_setup(g, php, imghp, rechp; root = baselines_root(), verbose = true)

Finds or creates this setup's folder, and its PSF_scale (from the uniform lens, computed once and
saved). Sets that PSF_scale on g's PSF model. Returns (; dir, label, key_text, PSF_scale).
"""
function baseline_setup(g, php, imghp, rechp; root = baselines_root(), verbose = true)
    mkpath(root)
    key_text = setup_key_text(php, imghp, rechp)
    label = setup_label(php, imghp)
    dir = joinpath(root, "$(label)_$(_hash8(key_text))")
    if !isdir(dir)
        with_library_lock(joinpath(root, ".lock_index"); verbose) do _
            isdir(dir) && return
            mkdir(dir)
            _atomic_write(joinpath(dir, "setup.txt"), key_text)
            index = joinpath(root, "index.csv")
            isfile(index) || write(index, "setup,created,lambda_um,freq_order,distance,PSF_zlen,objN,imgN,noise\n")
            open(index, "a") do io
                println(io, join((basename(dir), now(), "$(php.λlb_μm)-$(php.λub_μm)", php.freq_order,
                    "$(-imghp.PSF_zub_μm)-$(-imghp.PSF_zlb_μm)um", imghp.PSF_zlen, imghp.objN, imghp.imgN,
                    replace(string(imghp.noise_type), "," => ";")), ","))
            end
            verbose && @info "Created baseline setup" dir
        end
    end
    isfile(joinpath(dir, "setup.txt")) || _atomic_write(joinpath(dir, "setup.txt"), key_text)

    scale_file = joinpath(dir, "psf_scale.jld2")
    if !isfile(scale_file)
        with_library_lock(joinpath(dir, ".lock_psf_scale"); verbose) do _
            isfile(scale_file) && return
            verbose && @info "Computing the setup's PSF_scale from the uniform lens"
            PSF_scale, mean_reference = gpu_choose_PSF_scale!(g, initialize_geoms(php, "uniform"), php, imghp)
            _atomic_write(joinpath(dir, "psf_scale.txt"),
                "PSF_scale = $PSF_scale\nchosen from the uniform lens: mean(image) of the seeded reference object = 1 (gpu_choose_PSF_scale!)\n" *
                "mean(image) at PSF_scale = 1: $mean_reference\ncomputed $(now())\n")
            tmp = scale_file * ".tmp_$(getpid())"
            jldsave(tmp; PSF_scale, mean_reference)
            mv(tmp, scale_file; force = true)
        end
    end
    PSF_scale = JLD2.load(scale_file, "PSF_scale")
    gpu_set_PSF_scale!(g.pm, PSF_scale)
    verbose && @info "Baseline setup" dir PSF_scale
    (; dir, label, key_text, PSF_scale)
end

# ---------------------------------------------------------------------------------------------
# lenses

_load_lens(dir) = (saved = JLD2.load(joinpath(dir, "lens.jld2"));
    (; dir, geoms = unflatten_square_matrix(JLD2.load(joinpath(dir, "geoms.jld2"), "geoms_flat")),
       geoms_hash = saved["geoms_hash"], spec_text = saved["spec_text"], kind = saved["kind"], source = saved["source"]))

# most recently created COMPLETE lens folder whose spec text matches
function _find_lens_by_spec(setup_dir, spec_text)
    best, best_time = nothing, ""
    for name in readdir(setup_dir)
        d = joinpath(setup_dir, name)
        (isdir(d) && _complete(d) && isfile(joinpath(d, "lens.jld2"))) || continue
        saved = JLD2.load(joinpath(d, "lens.jld2"))
        saved["spec_text"] == spec_text || continue
        if string(saved["created"]) > best_time
            best, best_time = d, string(saved["created"])
        end
    end
    best
end

function _find_lens_by_hash(setup_dir, geoms_hash)
    for name in readdir(setup_dir)
        d = joinpath(setup_dir, name)
        isdir(d) && endswith(name, "_" * geoms_hash) && _complete(d) && return d
    end
    nothing
end

# Writes a lens folder (geoms, description, plots at the setup's PSF_scale) and marks it COMPLETE.
# Leaves g's kernels at these geoms.
function _create_lens_entry(setup, g, geoms, php, imghp; kind, spec_text, source, design = nothing, verbose = true)
    geoms_hash = _hash8(geoms)
    dir = joinpath(setup.dir, "$(kind)_$(geoms_hash)")
    if _complete(dir)
        verbose && @info "Lens entry already exists (identical geoms)" dir
        return _load_lens(dir)
    end
    isdir(dir) && rm(dir; recursive = true)       # leftover from a cancelled job
    mkdir(dir)
    created = now()
    geoms_flat = vec(collect(geoms))
    jldsave(joinpath(dir, "geoms.jld2"); geoms_flat)
    design_history = design === nothing ? Float64[] : design.objective_history
    design_return_value = design === nothing ? "" : string(design.return_value)
    jldsave(joinpath(dir, "lens.jld2"); kind, spec_text, geoms_hash, source, created, design_history, design_return_value)
    open(joinpath(dir, "lens.txt"), "w") do io
        println(io, "kind = ", kind)
        println(io, "geoms_hash = ", geoms_hash)
        println(io, "source = ", source)
        println(io, "created = ", created)
        if design !== nothing
            println(io, "design: ", length(design.objective_history), " evaluations, return value ", design.return_value,
                    ", optimal objective ", design.objective_opt)
            isempty(get(design, :summary, "")) || print(io, "design summary:\n", design.summary)
        end
        println(io, isempty(spec_text) ? "spec: none (found by geoms hash)" : "spec:\n" * spec_text)
    end
    plot_geoms(geoms_flat, php; savefile = joinpath(dir, "geoms.png"))
    history_plot = design === nothing ? "" : get(design, :history_plot, "")
    if !isempty(history_plot) && isfile(history_plot)
        cp(history_plot, joinpath(dir, "design_objective_history.png"); force = true)   # training and test loss
    else
        isempty(design_history) || plot_objective_function_history(design_history; savefile = joinpath(dir, "design_objective_history.png"))
    end
    gpu_set_PSF_scale!(g.pm, setup.PSF_scale)
    PSFs = gpu_PSFs_at(g, geoms)
    lens_title = "$kind lens ($geoms_hash), PSF_scale = $(round(setup.PSF_scale, sigdigits = 4))"
    for normalize in (false, true), (suffix, view) in (("crop48", (; crop = 48, bin = 1)), ("full", (; crop = typemax(Int), bin = 4)))
        plot_PSFs_mosaic(PSFs, g.PSF_zcoords, g.freqs, php; view..., normalize,
            title = "$lens_title, " * (normalize ? "each PSF divided by its total" : "raw"),
            savefile = joinpath(dir, "PSFs_mosaic_$(suffix)_$(normalize ? "normalized" : "raw").png"))
    end
    plot_PSFs_mosaic(PSFs, g.PSF_zcoords, g.freqs, php; crop = typemax(Int), bin = 4, log_scale = true,
        title = "$lens_title, raw", savefile = joinpath(dir, "PSFs_mosaic_full_log.png"))
    _mark_complete(dir)
    verbose && @info "Created lens entry" dir
    _load_lens(dir)
end

"""
    library_lens(setup, spec::AbstractLensSpec, g, php, imghp; force_redesign = false, device, verbose)
    library_lens(setup, geoms::AbstractMatrix, g, php, imghp; kind, source, verbose)

The library entry for a lens: (; dir, geoms, geoms_hash, spec_text, kind, source). With a spec:
the library's entry made from that spec if there is one (newest first); otherwise the geoms from
lens_geoms (inversedesign/ or a new design), added as a new entry. force_redesign = true designs
anew and adds another entry (which later lookups then prefer). With geoms: found by hash, or added.
"""
function library_lens(setup, spec::AbstractLensSpec, g, php, imghp; force_redesign = false, device = g.gim.device, verbose = true)
    spec_text = lens_spec_text(spec, php, imghp)
    if !force_redesign
        hit = _find_lens_by_spec(setup.dir, spec_text)
        if hit !== nothing
            verbose && @info "Library hit: lens found by spec" hit
            return _load_lens(hit)
        end
    end
    with_library_lock(joinpath(setup.dir, ".lock_spec_$(_hash8(spec_text))"); verbose) do heartbeat
        if !force_redesign
            hit = _find_lens_by_spec(setup.dir, spec_text)
            hit === nothing || return _load_lens(hit)
        end
        lg = lens_geoms(spec, php, imghp, setup; device, force_redesign, verbose)
        heartbeat()
        _create_lens_entry(setup, g, lg.geoms, php, imghp; kind = lens_kind(spec), spec_text, source = lg.source, design = lg.design, verbose)
    end
end

function library_lens(setup, geoms::AbstractMatrix, g, php, imghp; kind, source, verbose = true)
    h = _hash8(geoms)
    hit = _find_lens_by_hash(setup.dir, h)
    hit === nothing || return _load_lens(hit)
    with_library_lock(joinpath(setup.dir, ".lock_geoms_$h"); verbose) do _
        hit = _find_lens_by_hash(setup.dir, h)
        hit === nothing || return _load_lens(hit)
        _create_lens_entry(setup, g, geoms, php, imghp; kind, spec_text = "", source, verbose)
    end
end

# ---------------------------------------------------------------------------------------------
# tuning

function tune_key_text(tunehp::TuneHyperParams)
    io = IOBuffer()
    write_param_lines(io, :tunehp, tunehp)
    String(take!(io))
end
tune_folder_name(tunehp::TuneHyperParams) = "tune_K$(tunehp.K)_seed$(tunehp.seed)_$(_hash8(tune_key_text(tunehp)))"

# A fixed, seeded set of K (object, noise) draws: a deterministic function of (imghp, seed, tag),
# with the global RNG restored afterwards. The first k draws are the same for any K >= k.
function seeded_draws(imghp, K, seed, tag)
    saved_rng = copy(Random.default_rng())
    Random.seed!(_fnv1a64_bytes(codeunits("baseline $tag set\nseed = $seed\n")))
    try
        [(get_object(imghp), generate_noise(imghp)) for _ in 1:K]
    finally
        copy!(Random.default_rng(), saved_rng)
    end
end
tuning_set(imghp, tunehp::TuneHyperParams) = seeded_draws(imghp, tunehp.K, tunehp.seed, "tuning")

_L_parts(object, object_opt) = (sum(abs2, object.Tmap .- object_opt.Tmap) / sum(abs2, object.Tmap),
                                sum(abs2, object.zmap .- object_opt.zmap) / sum(abs2, object.zmap))

# Reconstructs each draw at (α, β) with the kernels currently loaded in gim; per-draw errors.
function score_αβ(gim, draws, noisy_images, α, β, jhp; heartbeat = () -> nothing)
    n = length(draws)
    L_T, L_z, iters, rv = zeros(n), zeros(n), zeros(Int, n), Vector{String}(undef, n)
    results = Vector{Any}(undef, n)
    t = @elapsed for k in 1:n
        r = gpu_reconstruct_Tmap_and_zmap(gim, noisy_images[k], α, β, jhp; objective_scale = :auto)
        L_T[k], L_z[k] = _L_parts(draws[k][1], r.object_opt)
        iters[k] = length(r.objective_history)
        rv[k] = string(r.return_value)
        results[k] = r
        heartbeat()
    end
    L = L_T .+ L_z
    (; α, β, L, L_T, L_z, mean_L = mean(L), iters, return_values = rv, time_s = t, results)
end

_row(stage, s) = merge((; stage, α = s.α, β = s.β, mean_L = s.mean_L, std_L = length(s.L) > 1 ? std(s.L) : 0.0,
                          mean_L_T = mean(s.L_T), mean_L_z = mean(s.L_z),
                          mean_reconstruction_iterations = mean(s.iters), max_reconstruction_iterations = maximum(s.iters),
                          n_maxeval_reached = count(==("MAXEVAL_REACHED"), s.return_values), time_s = s.time_s),
                       NamedTuple{Tuple(Symbol("L_$k") for k in eachindex(s.L))}(Tuple(s.L)))

_log_grid(bounds, ppd) = (n = max(2, round(Int, log10(bounds[2] / bounds[1]) * ppd) + 1);
                          exp10.(range(log10(bounds[1]), log10(bounds[2]), length = n)))

"""
    library_tuning(setup, lens, tunehp, g, jhp; verbose = true)

The tuned (α, β) of a library lens: cached in lens.dir/tune_K.._seed.._<hash>/, or computed (broad
sweep, then Nelder-Mead refinement in log10 α, log10 β, scoring mean L over the tuning set) and
saved. Returns (; dir, α, β, mean_L, warnings, ...). Leaves g's kernels at the lens's geoms.
"""
function library_tuning(setup, lens, tunehp::TuneHyperParams, g, jhp; verbose = true)
    tdir = joinpath(lens.dir, tune_folder_name(tunehp))
    if _complete(tdir)
        verbose && @info "Library hit: tuning found" tdir
        return _load_tuning(tdir)
    end
    with_library_lock(tdir * ".lock"; verbose) do heartbeat
        _complete(tdir) && return _load_tuning(tdir)
        isdir(tdir) && rm(tdir; recursive = true)      # leftover from a cancelled job
        mkdir(tdir)
        _tune_lens!(tdir, setup, lens, tunehp, g, jhp, heartbeat; verbose)
        _load_tuning(tdir)
    end
end

function _load_tuning(tdir)
    r = JLD2.load(joinpath(tdir, "result.jld2"))
    (; dir = tdir, α = r["α"], β = r["β"], mean_L = r["mean_L"], L = r["L"], warnings = r["warnings"], rows = r["rows"])
end

function _tune_lens!(tdir, setup, lens, tunehp, g, jhp, heartbeat; verbose = true)
    @unpack php, imghp = jhp
    t_start = time()
    gpu_set_PSF_scale!(g.pm, setup.PSF_scale)
    gpu_compute_fftPSFs!(g.pm, g.gim, lens.geoms)
    draws = tuning_set(imghp, tunehp)
    noisy = [gpu_make_noisy_image(g.gim, o, n, imghp.noise_type) for (o, n) in draws]

    rows = NamedTuple[]
    scored = Dict{Tuple{Float64, Float64}, Any}()
    function evaluate(α, β, stage)
        key = (α, β)
        haskey(scored, key) && return scored[key].mean_L
        s = score_αβ(g.gim, draws, noisy, α, β, jhp; heartbeat)
        scored[key] = s
        push!(rows, _row(stage, s))
        verbose && @info "tuning $(lens.kind) [$stage $(length(rows))]" α β mean_L = round(s.mean_L, sigdigits = 5) time_s = round(s.time_s, digits = 1) max_iters = maximum(s.iters)
        isfinite(s.mean_L) ? s.mean_L : Inf
    end

    # broad sweep
    αs, βs = _log_grid(tunehp.α_range, tunehp.points_per_decade), _log_grid(tunehp.β_range, tunehp.points_per_decade)
    Lgrid = [evaluate(α, β, "sweep") for β in βs, α in αs]          # rows β, columns α
    ib, ia = Tuple(argmin(Lgrid))
    sweep_best = (αs[ia], βs[ib])
    edge = ia in (1, length(αs)) || ib in (1, length(βs))
    finite = filter(isfinite, Lgrid)
    flat_range = isempty(finite) ? NaN : (maximum(finite) - minimum(finite)) / minimum(finite)

    # refinement around the best sweep point
    refine_path = Tuple{Float64, Float64}[]
    refine_return = "none"
    if tunehp.refine == :nelder_mead
        lo = [log10(tunehp.α_range[1]), log10(tunehp.β_range[1])]
        hi = [log10(tunehp.α_range[2]), log10(tunehp.β_range[2])]
        opt = Opt(:LN_NELDERMEAD, 2)
        opt.lower_bounds, opt.upper_bounds = lo, hi
        opt.min_objective = (x, grad) -> (push!(refine_path, (exp10(x[1]), exp10(x[2]))); evaluate(exp10(x[1]), exp10(x[2]), "refine"))
        opt.maxeval = tunehp.refine_maxeval
        opt.xtol_abs = fill(tunehp.refine_xtol_log / log(10), 2)    # relative step in α, β -> decades
        step = 0.5 / tunehp.points_per_decade                       # half the sweep spacing, in decades
        initial_step!(opt, [step, step])
        _, _, ret = NLopt.optimize(opt, [log10(sweep_best[1]), log10(sweep_best[2])])
        refine_return = string(ret)
    elseif tunehp.refine != :none
        error("TuneHyperParams.refine = $(tunehp.refine): expected :nelder_mead or :none")
    end

    # result: the best of everything evaluated
    best_key = argmin(k -> (m = scored[k].mean_L; isfinite(m) ? m : Inf), collect(keys(scored)))
    best = scored[best_key]
    α, β = best.α, best.β
    tol = tunehp.refine_xtol_log
    at_bound = any(abs(log(α / b)) < tol for b in tunehp.α_range) || any(abs(log(β / b)) < tol for b in tunehp.β_range)
    warnings = String[]
    (edge || at_bound) && push!(warnings, "best point on the edge of the sweep range -- widen α_range / β_range " *
        "(sweep best α = $(sweep_best[1]), β = $(sweep_best[2]); chosen α = $α, β = $β)")
    flat_range < 0.01 && push!(warnings, "L nearly flat across the sweep (max/min - 1 = $(round(100 * flat_range, sigdigits = 2))%): " *
        "α and β barely matter for this lens")

    # outputs
    sweep_rows = filter(r -> r.stage == "sweep", rows)
    refine_rows = filter(r -> r.stage == "refine", rows)
    CSV.write(joinpath(tdir, "sweep.csv"), DataFrame(sweep_rows))
    isempty(refine_rows) || CSV.write(joinpath(tdir, "refine.csv"), DataFrame(refine_rows))
    _plot_sweep_heatmap(αs, βs, Lgrid, refine_path, (α, β), joinpath(tdir, "sweep_heatmap.png"); title = "$(lens.kind) lens ($(lens.geoms_hash))")
    isempty(refine_rows) || _plot_refine_history([r.mean_L for r in refine_rows], minimum(Lgrid), joinpath(tdir, "refine_history.png"))
    for k in 1:min(2, length(draws))
        object, noise = draws[k]
        r = best.results[k]
        plot_reconstruction_results(object, r.object_opt, noisy[k], gpu_make_image(g.gim, r.object_opt);
            extra_title = "$(lens.kind) lens, tuning draw $k, α = $(round(α, sigdigits = 4)), β = $(round(β, sigdigits = 4)): L = $(round(best.L[k], sigdigits = 4))",
            savefile = joinpath(tdir, "reconstruction_$k.png"))
    end
    elapsed = time() - t_start
    mean_L, L = best.mean_L, best.L
    jldsave(joinpath(tdir, "result.jld2"); α, β, mean_L, L, L_T = best.L_T, L_z = best.L_z, warnings, rows,
            sweep_α = αs, sweep_β = βs, sweep_mean_L = Lgrid, refine_path, refine_return, tunehp_text = tune_key_text(tunehp),
            PSF_scale = setup.PSF_scale, geoms_hash = lens.geoms_hash, elapsed_s = elapsed)
    open(joinpath(tdir, "result.txt"), "w") do io
        println(io, "α = $α\nβ = $β")
        println(io, "mean L = $(mean_L)  (std over the $(length(L)) tuning draws $(length(L) > 1 ? std(L) : 0.0))")
        println(io, "mean L_T = $(mean(best.L_T)), mean L_z = $(mean(best.L_z))")
        println(io, "per-draw L = ", L)
        println(io, "best sweep point: α = $(sweep_best[1]), β = $(sweep_best[2]), mean L = $(minimum(Lgrid))")
        println(io, "evaluations: $(length(sweep_rows)) sweep + $(length(refine_rows)) refine (Nelder-Mead return value: $refine_return)")
        println(io, "warnings: ", isempty(warnings) ? "none" : "")
        foreach(w -> println(io, "  - ", w), warnings)
    end
    open(joinpath(tdir, "tune.txt"), "w") do io
        print(io, tune_key_text(tunehp))
        println(io, "lens = $(lens.dir)\nsetup = $(setup.dir)\nPSF_scale = $(setup.PSF_scale)")
        println(io, "tuning set: $(tunehp.K) seeded draws (seed $(tunehp.seed)); reconstruction settings from rechp (see setup.txt)")
        println(io, "elapsed = $(round(elapsed / 60, digits = 1)) min")
        print(io, _owner_text())
        print(io, _git_provenance())
    end
    _mark_complete(tdir)
    verbose && @info "Tuned $(lens.kind) lens" α β mean_L warnings tdir
    nothing
end

function _plot_sweep_heatmap(αs, βs, Lgrid, refine_path, chosen, savefile; title = "")
    la, lb = log10.(αs), log10.(βs)
    ha = length(la) > 1 ? (la[2] - la[1]) / 2 : 0.5
    hb = length(lb) > 1 ? (lb[2] - lb[1]) / 2 : 0.5
    fig, ax = subplots(figsize = (6.5, 5))
    M = [isfinite(x) && x > 0 ? x : NaN for x in Lgrid]
    im = ax.imshow(M, origin = "lower", extent = (la[1] - ha, la[end] + ha, lb[1] - hb, lb[end] + hb),
                   aspect = "auto", cmap = "viridis_r", norm = matplotlib.colors.LogNorm())
    fig.colorbar(im, ax = ax, label = "mean L over the tuning set")
    for (i, b) in enumerate(lb), (j, a) in enumerate(la)
        isfinite(M[i, j]) && ax.text(a, b, string(round(M[i, j], sigdigits = 3)), ha = "center", va = "center", fontsize = 7, color = "w")
    end
    if !isempty(refine_path)
        ax.plot(log10.(first.(refine_path)), log10.(last.(refine_path)), "w.-", ms = 4, lw = 0.8, label = "refinement")
    end
    ax.plot([log10(chosen[1])], [log10(chosen[2])], "r*", ms = 14, label = "chosen")
    ax.set_xlabel("log10 α"); ax.set_ylabel("log10 β"); ax.legend(loc = "upper left", fontsize = 8)
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(savefile, dpi = 120)
    plotclose()
end

# Ls: the refinement's evaluations in order; sweep_best_L: where it started from (the best sweep point)
function _plot_refine_history(Ls, sweep_best_L, savefile)
    fig, ax = subplots(figsize = (5, 3.5))
    ax.plot(1:length(Ls), Ls, "o-", ms = 3, label = "evaluation")
    ax.plot(0:length(Ls), accumulate(min, [sweep_best_L; Ls]), "k--", label = "best so far")
    ax.plot([0], [sweep_best_L], "rs", ms = 6, label = "best sweep point (start)")
    ax.set_xlabel("refinement evaluation"); ax.set_ylabel("mean L over the tuning set"); ax.legend()
    fig.tight_layout()
    fig.savefig(savefile, dpi = 120)
    plotclose()
end

"""
    sweep_reconstructions_gpu(setup, lens, tunehp, g, jhp; draw = 1, test_object = "", verbose = true)

Visual companion to a finished tuning (tdir = lens.dir/tune_..): reconstructs tuning draw `draw` at
every (α, β) point of the tuning's broad sweep, and at its chosen point, with the same PSFs, noisy
image and reconstruction settings, and saves into tdir
  - sweep_reconstructions_Tmap.png, sweep_reconstructions_zmap.png: one panel per sweep point
    (columns α, rows β, β increasing upwards as in sweep_heatmap.png; one colour scale per figure,
    the ground truth's), titled with that reconstruction's L; the sweep's best point (by mean L over
    the tuning set) outlined; the ground truth and the chosen point's reconstruction alongside
  - sweep_reconstructions.jld2: the reconstructions, their L, and the L the tuning saved for them
Each recomputed L is compared with the tuning's saved per-draw L (identical for a tuning made with
the deterministic n2f kernels on the same node type). The tuning itself is not modified.
test_object = "MIT" or "Gaussian" (default_extra_test_objects): reconstruct that object instead, with
the same seeded noise as the end-of-run evaluation's reconstructions of it; files are then named
sweep_reconstructions_<test_object>_{Tmap,zmap}.png / .jld2, the panel with the lowest L for that
object is also outlined (green), and there is no saved L to compare with (max_rel_diff = NaN).
Returns (; tdir, max_rel_diff, files).
"""
function sweep_reconstructions_gpu(setup, lens, tunehp::TuneHyperParams, g, jhp; draw = 1, test_object = "", verbose = true)
    @unpack php, imghp = jhp
    tdir = joinpath(lens.dir, tune_folder_name(tunehp))
    _complete(tdir) || error("no finished tuning at $tdir")
    saved = JLD2.load(joinpath(tdir, "result.jld2"))
    αs, βs, rows = saved["sweep_α"], saved["sweep_β"], saved["rows"]
    α_chosen, β_chosen = saved["α"], saved["β"]
    1 <= draw <= tunehp.K || error("draw = $draw: the tuning set has $(tunehp.K) draws")
    on_draw = isempty(test_object)
    saved_L(α, β) = (i = findfirst(r -> r.α == α && r.β == β, rows); (!on_draw || i === nothing) ? NaN : getproperty(rows[i], Symbol("L_$draw")))

    gpu_set_PSF_scale!(g.pm, setup.PSF_scale)
    gpu_compute_fftPSFs!(g.pm, g.gim, lens.geoms)
    if on_draw
        object, noise = tuning_set(imghp, tunehp)[draw]
    else
        extras = default_extra_test_objects(php, imghp)
        i = findfirst(p -> first(p) == test_object, extras)
        i === nothing && error("test_object = \"$test_object\": expected one of $(first.(extras))")
        (_, _), extra_draws = _draw_test_objects(php, imghp, extras[i:i])
        object, noise = last(only(extra_draws))
    end
    what = on_draw ? "tuning draw $draw" : "$test_object test object"
    prefix = on_draw ? "sweep_reconstructions" : "sweep_reconstructions_$(test_object)"
    noisy = gpu_make_noisy_image(g.gim, object, noise, imghp.noise_type)

    function recon(α, β)
        r = gpu_reconstruct_Tmap_and_zmap(g.gim, noisy, α, β, jhp; objective_scale = :auto)
        L = sum(_L_parts(object, r.object_opt))
        (; Tmap = Array(r.object_opt.Tmap), zmap = Array(r.object_opt.zmap), L, saved_L = saved_L(α, β),
           iterations = length(r.objective_history), return_value = string(r.return_value))
    end
    t = @elapsed begin
        grid = Matrix{Any}(undef, length(βs), length(αs))            # rows β, columns α
        for (ia, α) in enumerate(αs), (ib, β) in enumerate(βs)
            grid[ib, ia] = recon(α, β)
            verbose && @info "sweep reconstruction" α β L = round(grid[ib, ia].L, sigdigits = 5) saved_L = round(grid[ib, ia].saved_L, sigdigits = 5)
        end
        chosen = recon(α_chosen, β_chosen)
    end
    all_recs = [vec(grid); chosen]
    rel = [abs(r.L - r.saved_L) / abs(r.saved_L) for r in all_recs]
    max_rel_diff = on_draw ? maximum(rel) : NaN
    mean_L_grid = saved["sweep_mean_L"]
    ib_best, ia_best = Tuple(argmin(mean_L_grid))
    # for a test object: also the panel with the lowest L for that object (may differ from the tuning's best)
    ib_obj, ia_obj = Tuple(argmin([isfinite(r.L) ? r.L : Inf for r in grid]))

    jldsave(joinpath(tdir, "$prefix.jld2"); draw = on_draw ? draw : 0, test_object, sweep_α = αs, sweep_β = βs, object, noisy_image = Array(noisy),
            grid, chosen, α_chosen, β_chosen, max_rel_diff, elapsed_s = t)
    files = String[]
    for (field, name, cmap, unit) in ((:Tmap, "Tmap", "magma", "T (K)"), (:zmap, "zmap", ColorMap(colorschemes[:devon].colors), "z (in units of php.wavcen)"))
        truth = getproperty(object, field)
        vmin, vmax = extrema(truth)
        nb, na = length(βs), length(αs)
        fig, axes = subplots(nb, na + 1; figsize = (2.0 * (na + 1) + 1.0, 2.0 * nb + 1.2), squeeze = false)
        im = nothing
        for (ia, α) in enumerate(αs), (ib, β) in enumerate(βs)
            ax = axes[nb - ib, ia]                                   # β increasing upwards
            r = grid[ib, ia]
            im = ax.imshow(getproperty(r, field), cmap = cmap, vmin = vmin, vmax = vmax)
            ax.set_title("L = $(round(r.L, sigdigits = 3))", fontsize = 9)
            ax.set_xticks(Float64[]); ax.set_yticks(Float64[])
            if (ib, ia) == (ib_best, ia_best)
                for s in ("left", "right", "top", "bottom"); ax.spines[s].set_color("red"); ax.spines[s].set_linewidth(3); end
            end
            if !on_draw && (ib, ia) == (ib_obj, ia_obj)
                both = (ib, ia) == (ib_best, ia_best)
                for s in (both ? ("left", "top") : ("left", "right", "top", "bottom")); ax.spines[s].set_color("limegreen"); ax.spines[s].set_linewidth(3); end
            end
            ib == 1 && ax.set_xlabel("α = $(round(α, sigdigits = 3))", fontsize = 9)
            ia == 1 && ax.set_ylabel("β = $(round(β, sigdigits = 3))", fontsize = 9)
        end
        for ib in 1:nb
            axes[ib - 1, 0].axis("off")
        end
        ax = axes[0, 0]; ax.axis("on")
        ax.imshow(truth, cmap = cmap, vmin = vmin, vmax = vmax); ax.set_title("ground truth", fontsize = 9)
        ax.set_xticks(Float64[]); ax.set_yticks(Float64[])
        if nb >= 2
            ax = axes[1, 0]; ax.axis("on")
            ax.imshow(getproperty(chosen, field), cmap = cmap, vmin = vmin, vmax = vmax)
            ax.set_title("chosen point\nL = $(round(chosen.L, sigdigits = 3))", fontsize = 9)
            ax.set_xticks(Float64[]); ax.set_yticks(Float64[])
            ax.set_xlabel("α = $(round(α_chosen, sigdigits = 3))\nβ = $(round(β_chosen, sigdigits = 3))", fontsize = 8)
        end
        fig.colorbar(im, ax = axes, shrink = 0.6, label = unit)
        fig.suptitle("$(lens.kind) lens ($(lens.geoms_hash)), $what: reconstructed $name at every sweep point\n" *
                     "(red outline: best sweep point by mean L over the $(tunehp.K) tuning draws" *
                     (on_draw ? ")" : (ib_obj, ia_obj) == (ib_best, ia_best) ? "; it is also the sweep point with the lowest L for the $test_object object: green top and left edges)" :
                                     "; green outline: sweep point with the lowest L for the $test_object object)"), fontsize = 11)
        f = joinpath(tdir, "$(prefix)_$name.png")
        fig.savefig(f, dpi = 110, bbox_inches = "tight")
        plotclose()
        push!(files, f)
    end
    verbose && @info "Sweep reconstructions saved" tdir max_rel_diff minutes = round(t / 60, digits = 1)
    (; tdir, max_rel_diff, files)
end

# ---------------------------------------------------------------------------------------------
# the end-to-end job's starting point

# The starting lens opthp describes: its geoms_init spec, or the spec matching the older
# geoms_init_type string; "loaded" returns (; path) instead (a lens without a spec).
function start_lens_spec(opthp::OptimizeHyperParams)
    if opthp.geoms_init !== nothing
        isempty(opthp.geoms_init_type) ||
            error("OptimizeHyperParams: give geoms_init or geoms_init_type, not both (got $(opthp.geoms_init) and \"$(opthp.geoms_init_type)\")")
        return opthp.geoms_init
    end
    opthp.geoms_init_type in ("", "uniform") && return UniformLens()
    opthp.geoms_init_type == "monochromatic" && return MonochromaticLens()
    opthp.geoms_init_type == "achromatic" && return AchromaticLens()
    opthp.geoms_init_type == "loaded" && return (; path = opthp.geoms_init_path)
    error("Unrecognized geoms_init_type: \"$(opthp.geoms_init_type)\"")
end

"""
    resolve_start_gpu(g, jhp, tunehp; device = g.gim.device, verbose = true)

The end-to-end job's starting point, from the baseline library: the setup (its PSF_scale, from the
uniform lens), the starting lens (opthp's spec; designed and added if missing), and α, β, each one
of (rechp.α_init / β_init):
  - a number: used as is;
  - :tuned: the starting lens's tuned value;
  - :tuned_monochromatic: the monochromatic lens's (MonochromaticLens()) tuned value, whatever the
    starting lens -- e.g. a uniform starting lens with α/β at which a focusing lens reconstructs
    well (at 1-2 m this kept the run out of a poor-reconstruction regime that the uniform lens's own
    tuned α/β led to).
Tunings (and the monochromatic lens) are taken from the library, or tuned with tunehp / designed and
added if missing. α and β must not come from two different tunings. Leaves g at the setup's
PSF_scale with the starting lens's kernels loaded.
Returns (; setup, lens, tuning, αβ_lens, geoms, α, β, PSF_scale, α_source, β_source): tuning is
the tuning α/β came from (nothing if both literal) and αβ_lens the lens it belongs to.
"""
function resolve_start_gpu(g, jhp::JobHyperParams, tunehp::TuneHyperParams; device = g.gim.device, verbose = true)
    @unpack php, imghp, rechp, opthp = jhp
    tuned_sources = (:tuned, :tuned_monochromatic)
    for (name, v) in ((:α_init, rechp.α_init), (:β_init, rechp.β_init))
        v === :auto && error("rechp.$name = :auto: the single-draw α/β pre-optimization was removed from the GPU path -- use :tuned (baseline library) or a number")
        (v isa Symbol && !(v in tuned_sources)) && error("rechp.$name = :$v: expected a number, :tuned or :tuned_monochromatic")
    end
    sources = unique(filter(v -> v isa Symbol, [rechp.α_init, rechp.β_init]))
    length(sources) <= 1 || error("rechp.α_init = :$(rechp.α_init) and β_init = :$(rechp.β_init) would take α and β from two different tunings -- use the same one for both")
    setup = baseline_setup(g, php, imghp, rechp; verbose)
    spec = start_lens_spec(opthp)
    lens = spec isa AbstractLensSpec ? library_lens(setup, spec, g, php, imghp; device, verbose) :
           library_lens(setup, load_geoms(php, spec.path), g, php, imghp; kind = "loaded", source = abspath(spec.path), verbose)
    source = isempty(sources) ? nothing : only(sources)
    αβ_lens = source === nothing ? nothing :
              source === :tuned ? lens : library_lens(setup, MonochromaticLens(), g, php, imghp; device, verbose)
    tuning = αβ_lens === nothing ? nothing : library_tuning(setup, αβ_lens, tunehp, g, jhp; verbose)
    describe(v) = v === :tuned ? "tuned, starting lens ($(tuning.dir))" :
                  v === :tuned_monochromatic ? "tuned, monochromatic lens ($(tuning.dir))" : "literal (rechp)"
    α = rechp.α_init isa Symbol ? tuning.α : Float64(rechp.α_init)
    β = rechp.β_init isa Symbol ? tuning.β : Float64(rechp.β_init)
    α_source, β_source = describe(rechp.α_init), describe(rechp.β_init)
    gpu_set_PSF_scale!(g.pm, setup.PSF_scale)
    gpu_compute_fftPSFs!(g.pm, g.gim, lens.geoms)
    verbose && @info "End-to-end starting point" lens = lens.dir α α_source β β_source PSF_scale = setup.PSF_scale
    (; setup, lens, tuning, αβ_lens, geoms = lens.geoms, α, β, PSF_scale = setup.PSF_scale, α_source, β_source)
end

# Copies the library entries a run used into run_folder/baselines_used/ (everything except the
# lens's 32 MB geoms.jld2; only the tuning folder actually used): setup.txt, psf_scale.txt, the lens
# folder's files, and its tuning folder. `role` (e.g. "start") is recorded in baselines_used.txt
# along with where each entry lives in the library and the values the run took from it.
function save_baselines_used(run_folder, setup, lens, tuning = nothing; role = "start", notes = "")
    dest = joinpath(run_folder, "baselines_used")
    mkpath(dest)
    for f in ("setup.txt", "psf_scale.txt")
        isfile(joinpath(setup.dir, f)) && cp(joinpath(setup.dir, f), joinpath(dest, f); force = true)
    end
    lens_dest = joinpath(dest, basename(lens.dir))
    mkpath(lens_dest)
    for f in readdir(lens.dir)
        src = joinpath(lens.dir, f)
        (isfile(src) && f != "geoms.jld2") && cp(src, joinpath(lens_dest, f); force = true)
    end
    if tuning !== nothing
        cp(tuning.dir, joinpath(lens_dest, basename(tuning.dir)); force = true)
    end
    open(joinpath(dest, "baselines_used.txt"), "a") do io
        println(io, "[$role]")
        println(io, "setup  = ", abspath(setup.dir))
        println(io, "lens   = ", abspath(lens.dir), "   (geoms hash ", lens.geoms_hash, ")")
        println(io, "tuning = ", tuning === nothing ? "none" : abspath(tuning.dir))
        isempty(notes) || println(io, notes)
        println(io)
    end
    dest
end

# ---------------------------------------------------------------------------------------------
# entry point

"""
    tune_baseline_gpu(spec, jhp, tunehp; g = nothing, zchunk = 9, device = CuArray, force_redesign = false, verbose = true)

Setup (and its PSF_scale), lens entry and tuning for one lens spec, each from the library or
computed and added to it. Returns (; setup, lens, tuning).
"""
function tune_baseline_gpu(spec::AbstractLensSpec, jhp::JobHyperParams, tunehp::TuneHyperParams;
                           g = nothing, zchunk = 9, device = CuArray, force_redesign = false, verbose = true)
    @unpack php, imghp, rechp = jhp
    g === nothing && (g = gpu_setup(php, imghp; zchunk, device))
    setup = baseline_setup(g, php, imghp, rechp; verbose)
    lens = library_lens(setup, spec, g, php, imghp; force_redesign, device, verbose)
    tuning = library_tuning(setup, lens, tunehp, g, jhp; verbose)
    (; setup, lens, tuning)
end

# ---------------------------------------------------------------------------------------------
# end-of-run evaluation

test_set(imghp, evalhp::EvaluateHyperParams) = seeded_draws(imghp, evalhp.K, evalhp.seed, "test")

_mean_se(x) = (mean(x), length(x) > 1 ? std(x) / sqrt(length(x)) : 0.0)

"""
    evaluate_run_gpu(g, run_folder, tunehp, evalhp; extra_test_objects, device = g.gim.device, verbose = true)

Scores a run's lens against the baselines on a fixed, seeded test set (evalhp.K draws, the same for
every category), at its latest checkpoint (the final state once the run has finished). Categories:
  - each evalhp.baselines lens with its tuned α/β (from the baseline library; tuned if missing)
  - "end-to-end (trained α, β)": the run's lens and its own α/β, at the run's PSF_scale
  - "end-to-end (re-tuned α, β)" (evalhp.retune_final): the run's lens with α/β tuned like a baseline;
    the lens and its tuning are also added to the library (kind "endtoend")
  - "starting point" (evalhp.include_initial): the run's starting lens and starting α/β at the run's
    PSF_scale -- left out if identical to a baseline category (same geoms, α, β and PSF_scale)
Tuned categories are scored at the setup's PSF_scale (from the uniform lens), the others at the
run's own (the same for any run started from the uniform lens, or through the library).

Writes run_folder/evaluation_<datetime>/ (summary.txt, scores.csv, evaluation.jld2, comparison
plots, reconstruction comparisons, final_lens_retune/) and adds the baselines' library entries to
run_folder/baselines_used/. Returns (; dir, categories, summary).
"""
function evaluate_run_gpu(g, run_folder, tunehp::TuneHyperParams, evalhp::EvaluateHyperParams;
                          extra_test_objects = Pair{String, AbstractObjectType}[], device = g.gim.device, verbose = true)
    t_start = time()
    allunique(lens_label.(evalhp.baselines)) || error("evalhp.baselines: two baselines share a label: $(lens_label.(evalhp.baselines))")
    state = load_checkpoint_state(run_folder)
    php, imghp, rechp = state.php, state.imghp, state.rechp
    jhp = JobHyperParams(php = php, imghp = imghp, opthp = state.opthp, rechp = rechp)
    iteration = state.history[end].iteration
    eval_dir = joinpath(run_folder, "evaluation_$(now())")
    mkdir(eval_dir)
    verbose && @info "Evaluating run" run_folder iteration eval_dir

    setup = baseline_setup(g, php, imghp, rechp; verbose)
    run_scale = state.PSF_scale
    same_scale = isapprox(run_scale, setup.PSF_scale; rtol = 1e-8)
    final_geoms = unflatten_square_matrix(state.geoms_opt_flat)
    init_geoms = unflatten_square_matrix(state.geoms_init_flat)

    # categories: (; key, label, geoms, α, β, PSF_scale, lens_dir, tuning_dir, note)
    cats = NamedTuple[]
    for spec in evalhp.baselines
        lens = library_lens(setup, spec, g, php, imghp; device, verbose)
        tuning = library_tuning(setup, lens, tunehp, g, jhp; verbose)
        save_baselines_used(run_folder, setup, lens, tuning; role = "baseline $(lens_label(spec)), $(basename(eval_dir))")
        push!(cats, (; key = lens_label(spec), label = "$(lens_label(spec)) (tuned α, β)", geoms = lens.geoms, α = tuning.α, β = tuning.β,
                       PSF_scale = setup.PSF_scale, lens_dir = lens.dir, tuning_dir = tuning.dir, note = join(tuning.warnings, "; ")))
    end
    push!(cats, (; key = "endtoend_trained", label = "end-to-end (trained α, β)", geoms = final_geoms, α = state.α_opt, β = state.β_opt,
                   PSF_scale = run_scale, lens_dir = "", tuning_dir = "", note = "iteration $iteration"))
    if evalhp.retune_final
        lens = library_lens(setup, final_geoms, g, php, imghp; kind = "endtoend", source = "$(abspath(run_folder)) (iteration $iteration)", verbose)
        tuning = library_tuning(setup, lens, tunehp, g, jhp; verbose)
        retune_dir = joinpath(eval_dir, "final_lens_retune")
        cp(tuning.dir, retune_dir)
        write(joinpath(retune_dir, "library_entry.txt"),
            "also saved in: $(abspath(tuning.dir))\nlens: $(abspath(lens.dir))\ngeoms hash: $(lens.geoms_hash)\n")
        push!(cats, (; key = "endtoend_retuned", label = "end-to-end (re-tuned α, β)", geoms = final_geoms, α = tuning.α, β = tuning.β,
                       PSF_scale = setup.PSF_scale, lens_dir = lens.dir, tuning_dir = tuning.dir, note = join(tuning.warnings, "; ")))
    end
    skipped_initial = ""
    if evalhp.include_initial
        α0, β0 = state.history[1].α, state.history[1].β
        # history stores α, β as exp(log(·)), so compare to roundoff, not bit-for-bit
        dup = findfirst(c -> c.geoms == init_geoms && isapprox(c.α, α0; rtol = 1e-10) && isapprox(c.β, β0; rtol = 1e-10) &&
                             isapprox(c.PSF_scale, run_scale; rtol = 1e-8), cats)
        if dup === nothing
            push!(cats, (; key = "start", label = "starting point (starting α, β)", geoms = init_geoms, α = α0, β = β0,
                           PSF_scale = run_scale, lens_dir = "", tuning_dir = "", note = "iteration 0"))
        else
            skipped_initial = "starting point (starting lens, α = $α0, β = $β0) is identical to \"$(cats[dup].label)\" -- not scored separately"
        end
    end

    # score every category on the same test draws
    draws = test_set(imghp, evalhp)
    (_, _), extra_draws = _draw_test_objects(php, imghp, evalhp.example_objects ? extra_test_objects : Pair{String, AbstractObjectType}[])
    scores = Dict{String, Any}()
    examples = Dict{String, Any}()        # key => [(object_opt, L) per example object]
    for c in cats
        gpu_set_PSF_scale!(g.pm, c.PSF_scale)
        gpu_compute_fftPSFs!(g.pm, g.gim, c.geoms)
        noisy = [gpu_make_noisy_image(g.gim, o, n, imghp.noise_type) for (o, n) in draws]
        s = score_αβ(g.gim, draws, noisy, c.α, c.β, jhp)
        scores[c.key] = s
        ex = [(s.results[k].object_opt, s.L[k]) for k in 1:min(evalhp.n_examples, length(draws))]
        for (_, (obj, noise)) in extra_draws
            r = gpu_reconstruct_Tmap_and_zmap(g.gim, gpu_make_noisy_image(g.gim, obj, noise, imghp.noise_type), c.α, c.β, jhp; objective_scale = :auto)
            push!(ex, (r.object_opt, sum(_L_parts(obj, r.object_opt))))
        end
        examples[c.key] = ex
        verbose && @info "Scored $(c.label)" mean_L = round(s.mean_L, sigdigits = 5) α = c.α β = c.β time_s = round(s.time_s, digits = 1)
    end

    # outputs
    ref = scores["endtoend_trained"]
    summary = map(cats) do c
        s = scores[c.key]
        mL, seL = _mean_se(s.L)
        d = s.L .- ref.L
        md, sed = _mean_se(d)
        (; category = c.label, α = c.α, β = c.β, PSF_scale = c.PSF_scale, mean_L = mL, se_L = seL,
           mean_L_T = mean(s.L_T), mean_L_z = mean(s.L_z), mean_diff_vs_endtoend = md, se_diff_vs_endtoend = sed,
           n_endtoend_better = count(<(0), ref.L .- s.L), K = length(s.L))
    end
    CSV.write(joinpath(eval_dir, "summary.csv"), DataFrame(summary))
    long = [(; category = c.label, draw = k, L = scores[c.key].L[k], L_T = scores[c.key].L_T[k], L_z = scores[c.key].L_z[k],
               reconstruction_iterations = scores[c.key].iters[k], return_value = scores[c.key].return_values[k])
            for c in cats for k in eachindex(draws)]
    CSV.write(joinpath(eval_dir, "scores.csv"), DataFrame(long))
    jldsave(joinpath(eval_dir, "evaluation.jld2"); summary, long, categories = [Base.structdiff(c, (; geoms = nothing)) for c in cats],
            iteration, run_PSF_scale = run_scale, setup_PSF_scale = setup.PSF_scale, evalhp_text = sprint(write_param_lines, :evalhp, evalhp),
            tunehp_text = tune_key_text(tunehp), test_draws = draws)
    _plot_evaluation_comparison(summary, joinpath(eval_dir, "comparison.png"); title = "$(basename(run_folder)), iteration $iteration, $(length(draws)) test draws")
    _plot_paired_differences([c.label for c in cats], [scores[c.key].L .- ref.L for c in cats], joinpath(eval_dir, "paired_differences.png"))
    ex_objects = [[draws[k][1] for k in 1:min(evalhp.n_examples, length(draws))]; [obj for (_, (obj, _)) in extra_draws]]
    ex_names = [["test draw $k" for k in 1:min(evalhp.n_examples, length(draws))]; [name for (name, _) in extra_draws]]
    for (i, (obj, name)) in enumerate(zip(ex_objects, ex_names))
        _plot_reconstruction_comparison(obj, [(c.label, examples[c.key][i]...) for c in cats],
            joinpath(eval_dir, "reconstructions_$(replace(name, " " => "_")).png"); title = "$name -- $(basename(run_folder)), iteration $iteration")
    end
    elapsed = time() - t_start
    open(joinpath(eval_dir, "summary.txt"), "w") do io
        println(io, "run: $(abspath(run_folder)) at iteration $iteration")
        println(io, "test set: $(length(draws)) seeded draws (seed $(evalhp.seed)); reconstruction settings from the run's rechp")
        println(io, "setup: $(abspath(setup.dir))  (PSF_scale $(setup.PSF_scale), from the uniform lens)")
        println(io, "run PSF_scale: $run_scale", same_scale ? " (same as the setup's)" :
            "  -- DIFFERENT from the setup's: the run's own α/β categories are scored at the run's scale, tuned ones at the setup's")
        println(io)
        f(x) = string(round(x, sigdigits = 4))
        println(io, rpad("category", 44), lpad("α", 12), lpad("β", 12), lpad("mean L", 11), lpad("± s.e.", 11), lpad("L_T", 11), lpad("L_z", 11),
                "   vs end-to-end (trained): mean ΔL ± s.e., # draws where end-to-end is better")
        for r in summary
            println(io, rpad(r.category, 44), lpad(f(r.α), 12), lpad(f(r.β), 12), lpad(f(r.mean_L), 11), lpad(f(r.se_L), 11),
                    lpad(f(r.mean_L_T), 11), lpad(f(r.mean_L_z), 11), "   ", r.mean_diff_vs_endtoend >= 0 ? "+" : "", f(r.mean_diff_vs_endtoend),
                    " ± ", f(r.se_diff_vs_endtoend), ", ", r.n_endtoend_better, "/", r.K)
        end
        println(io)
        isempty(skipped_initial) || println(io, skipped_initial)
        for c in cats
            isempty(c.note) || println(io, "$(c.label): $(c.note)")
            isempty(c.lens_dir) || println(io, "  lens: $(abspath(c.lens_dir))")
            isempty(c.tuning_dir) || println(io, "  tuning: $(abspath(c.tuning_dir))")
        end
        println(io, "\nelapsed: $(round(elapsed / 60, digits = 1)) min")
        print(io, _owner_text())
        print(io, _git_provenance())
    end
    verbose && @info "Evaluation done" eval_dir minutes = round(elapsed / 60, digits = 1)
    (; dir = eval_dir, categories = cats, summary)
end

function _plot_evaluation_comparison(summary, savefile; title = "")
    n = length(summary)
    fig, axes = subplots(1, 3, figsize = (15, 0.6 * n + 1.8), sharey = true)
    y = collect(0:n-1)
    labels = [r.category for r in summary]
    for (ax, field, name) in zip(axes, (:mean_L, :mean_L_T, :mean_L_z), ("L (total)", "L_T (temperature)", "L_z (depth)"))
        vals = [getfield(r, field) for r in summary]
        err = field == :mean_L ? [r.se_L for r in summary] : nothing
        ax.barh(y, vals; xerr = err, color = ["C$(i % 10)" for i in 0:n-1], alpha = 0.85, capsize = 3)
        for (i, (yi, v)) in enumerate(zip(y, vals))
            ax.text(v + (err === nothing ? 0.0 : err[i]), yi, "  $(round(v, sigdigits = 3))", va = "center", fontsize = 8)
        end
        ax.set_xlabel("mean $name over the test set")
        ax.set_xlim(0, 1.35 * maximum(vals .+ (err === nothing ? 0.0 : err)))
    end
    axes[0].set_yticks(y); axes[0].set_yticklabels(labels); axes[0].invert_yaxis()
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(savefile, dpi = 120)
    plotclose()
end

# per-draw L(category) - L(end-to-end, trained α/β): below 0 = that category did better on that draw
function _plot_paired_differences(labels, diffs, savefile)
    n = length(labels)
    fig, ax = subplots(figsize = (8, 0.6 * n + 1.5))
    for (i, d) in enumerate(diffs)
        ax.plot(d, fill(i - 1, length(d)) .+ 0.12 .* (rand(length(d)) .- 0.5), "o", ms = 3, alpha = 0.5, color = "C$((i - 1) % 10)")
        m, se = _mean_se(d)
        ax.errorbar([m], [i - 1], xerr = [se], fmt = "kD", ms = 5, capsize = 3)
    end
    ax.axvline(0, color = "gray", lw = 1)
    ax.set_yticks(collect(0:n-1)); ax.set_yticklabels(labels); ax.invert_yaxis()
    ax.set_xlabel("L(category) − L(end-to-end, trained α, β), per test draw   (◆ mean ± s.e.)")
    fig.tight_layout()
    fig.savefig(savefile, dpi = 120)
    plotclose()
end

# one test object: ground truth and every category's reconstruction, T (top row) and z (bottom row)
function _plot_reconstruction_comparison(object, recons, savefile; title = "")
    n = length(recons) + 1
    # one extra narrow column for the two colorbars, so every panel is the same size
    fig, axes = subplots(2, n + 1, figsize = (2.6 * n + 0.8, 5.4), squeeze = false,
                         gridspec_kw = Dict("width_ratios" => [fill(1.0, n); 0.07]))
    Tlims = (minimum(object.Tmap), maximum(object.Tmap))
    zlims = (minimum(object.zmap), maximum(object.zmap))
    panels = [("ground truth", object, NaN); [(lab, o, L) for (lab, o, L) in recons]]
    for (j, (lab, o, L)) in enumerate(panels)
        imT = axes[0, j-1].imshow(o.Tmap, cmap = "magma", vmin = Tlims[1], vmax = Tlims[2])
        imz = axes[1, j-1].imshow(o.zmap, cmap = "viridis", vmin = zlims[1], vmax = zlims[2])
        axes[0, j-1].set_title(isnan(L) ? lab : "$lab\nL = $(round(L, sigdigits = 3))", fontsize = 8)
        axes[0, j-1].axis("off"); axes[1, j-1].axis("off")
        j == n && (fig.colorbar(imT, cax = axes[0, n], label = "T (K)"); fig.colorbar(imz, cax = axes[1, n], label = "z (unitless)"))
    end
    fig.suptitle(title, fontsize = 10)
    fig.tight_layout()
    fig.savefig(savefile, dpi = 110)
    plotclose()
end
