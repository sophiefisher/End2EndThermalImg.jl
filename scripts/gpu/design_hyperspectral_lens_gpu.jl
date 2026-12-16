using End2EndThermalImg
using CUDA
using Logging
using PythonPlot
using Dates
const E = End2EndThermalImg

# Hyperspectral baseline lenses (src/gpu_hyperspectral.jl): E2E_Julia's channel reconstruction
# (Tikhonov + CG, fixed α, no noise) with our PSFs. Two modes, submitted with
# cluster_scripts/run_design_hyperspectral_lens_gpu.sh:
#
#   sweep   For each channel configuration: the loss at the UNIFORM lens vs α, to choose the
#           design's fixed α. α is given relative to d̄ = mean diag(AᵀA) at the uniform lens
#           (E2E_Julia's drivers used α ≈ 0.03-0.5 d̄). Noise-free training makes the loss fall as
#           α -> 0 (until CG can't converge), so look for where the curve flattens, not a minimum.
#           Writes hyperspectral_sweeps/<setup>_<datetime>.{csv,png}; nothing in the library.
#     sbatch --export=ALL,E2E_PARAMS=scripts/params/production_10-30cm.jl,E2E_HS_MODE=sweep cluster_scripts/run_design_hyperspectral_lens_gpu.sh
#
#   design  Designs one configuration from the uniform lens (inversedesign/hyperspectral_lens_<datetime>/,
#           with checkpoints), then adds it to the baseline library as a HyperspectralLens entry.
#     sbatch --export=ALL,E2E_PARAMS=scripts/params/production_10-30cm.jl,E2E_HS_CHANNELS=4x4,E2E_HS_ALPHA_REL=0.03 cluster_scripts/run_design_hyperspectral_lens_gpu.sh
#
# Env vars:
#   E2E_PARAMS          parameter-set file (default scripts/params/production_10-30cm.jl)
#   E2E_HS_MODE         sweep | design (default design)
#   E2E_HS_CHANNELS     n_freqs x n_depths, "+"-separated for sweep (default 4x4+16x1+8x2+2x8+1x16
#                       for sweep, 4x4 for design)
#   E2E_HS_ALPHA        design: the absolute α, or
#   E2E_HS_ALPHA_REL    design: α / d̄ (converted to an absolute α at the uniform lens; the lens's
#                       identity is the absolute α)
#   E2E_HS_ALPHAS_REL   sweep: "+"-separated α / d̄ values (default 1e-6 ... 10, half decades)
#   E2E_HS_NTRAIN       training objects (default 4)       E2E_HS_SEED      their seed (default 1)
#   E2E_HS_MAXEVAL      design evaluations (default 1000)  E2E_HS_CG_RELTOL (default 1e-8)
#   E2E_HS_CG_MAXITER   (default 1000)                     E2E_ZCHUNK       (default 9)
#   E2E_DEVICE          cpu: run on plain Arrays (tiny local tests; default gpu)

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.functional() ? CUDA.name(CUDA.device()) : "none")
println("threads = ", Threads.nthreads(), "   host = ", gethostname())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
println("params_file = ", params_file)
include(params_file)

mode = get(ENV, "E2E_HS_MODE", "design")
mode in ("sweep", "design") || error("E2E_HS_MODE: expected sweep or design, got $mode")
parse_channels(s) = map(split(s, '+'; keepempty = false)) do c
    parts = split(c, 'x')
    length(parts) == 2 || error("E2E_HS_CHANNELS: expected n_freqs x n_depths like 4x4, got \"$c\"")
    (parse(Int, parts[1]), parse(Int, parts[2]))
end
configs = parse_channels(get(ENV, "E2E_HS_CHANNELS", mode == "sweep" ? "4x4+16x1+8x2+2x8+1x16" : "4x4"))
ntrain = parse(Int, get(ENV, "E2E_HS_NTRAIN", "4"))
seed = parse(Int, get(ENV, "E2E_HS_SEED", "1"))
maxeval = parse(Int, get(ENV, "E2E_HS_MAXEVAL", "1000"))
cg_reltol = parse(Float64, get(ENV, "E2E_HS_CG_RELTOL", "1e-8"))
cg_maxiter = parse(Int, get(ENV, "E2E_HS_CG_MAXITER", "1000"))
zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9"))
device = get(ENV, "E2E_DEVICE", "gpu") == "cpu" ? Array : CuArray

println("\n--- params ---")
for (label, x) in ((:php, php), (:imghp, imghp))
    E.write_param_lines(stdout, label, x)
    println()
end
println("mode = $mode   channels = $configs   ntrain = $ntrain   seed = $seed   cg_reltol = $cg_reltol   cg_maxiter = $cg_maxiter")
for (nf, nz) in configs
    nf * nz * imghp.objN^2 > imghp.imgN^2 &&
        println("NOTE: $(nf)x$(nz) = $(nf * nz) channels: $(nf * nz * imghp.objN^2) unknowns > $(imghp.imgN^2) image pixels (underdetermined)")
end

println("\n--- setup ---")
@time g = E.gpu_setup(php, imghp; zchunk, device)
setup = E.baseline_setup(g, php, imghp, rechp)
geoms_uniform = E.initialize_geoms(php, "uniform")

# d̄ = mean diag(AᵀA) at the uniform lens, for a channel configuration
function uniform_lens_scale(nf, nz)
    model = E.hyperspectral_model(php, imghp, nf, nz, setup.PSF_scale; device, zchunk = nz)
    (; model, d̄ = E.hyperspectral_mean_diag(model, geoms_uniform))
end

if mode == "sweep"
    rels = haskey(ENV, "E2E_HS_ALPHAS_REL") ? parse.(Float64, split(ENV["E2E_HS_ALPHAS_REL"], '+'; keepempty = false)) :
           10.0 .^ (-6:0.5:1)
    folder = "hyperspectral_sweeps"; mkpath(folder)
    out_stem = joinpath(folder, "$(setup.label)_$(now())")
    rows = String["setup,n_freqs,n_depths,alpha_rel,alpha,mean_diag,loss,cg_iterations_max,ntrain,seed,cg_reltol,cg_maxiter"]
    fig, ax = subplots(figsize = (6.5, 4.5))
    for (nf, nz) in configs
        println("\n--- sweep $(nf)x$(nz) ---")
        sc = uniform_lens_scale(nf, nz)
        println("channels: λ (μm) = ", round.(sc.model.ch.λ_μm, digits = 3), "   z (μm) = ", round.(sc.model.ch.z_μm, sigdigits = 5))
        println("mean diag(AᵀA) at the uniform lens = ", sc.d̄)
        U = E.hyperspectral_training_objects(imghp.objN, nf * nz, ntrain; seed)
        U_device = device(U)
        t = @elapsed sw = E.hyperspectral_α_sweep(sc.model, geoms_uniform, U_device, rels .* sc.d̄; cg_reltol, cg_maxiter)
        println("sweep time = ", round(t, digits = 1), " s")
        for k in eachindex(rels)
            push!(rows, join((basename(setup.dir), nf, nz, rels[k], sw.α[k], sc.d̄, sw.loss[k], sw.cg_iterations_max[k], ntrain, seed, cg_reltol, cg_maxiter), ","))
        end
        ax.semilogx(rels, sw.loss; marker = "o", label = "$(nf) × $(nz)")
    end
    ax.axvspan(0.03, 0.5; color = "0.85", label = "E2E_Julia drivers")
    ax.set_xlabel("α / mean diag(AᵀA) at the uniform lens"); ax.set_ylabel("loss (mean relative error)")
    ax.set_title("$(setup.label): hyperspectral loss at the uniform lens"; fontsize = 10)
    ax.legend(; fontsize = 8); ax.grid(true; which = "both", alpha = 0.3)
    fig.savefig("$(out_stem).png"; dpi = 150, bbox_inches = "tight")
    write("$(out_stem).csv", join(rows, "\n") * "\n")
    println("\nsweep_csv = $(out_stem).csv\nsweep_png = $(out_stem).png")
else
    length(configs) == 1 || error("design mode takes one channel configuration, got $configs")
    nf, nz = only(configs)
    s = uniform_lens_scale(nf, nz)
    α = if haskey(ENV, "E2E_HS_ALPHA")
        parse(Float64, ENV["E2E_HS_ALPHA"])
    elseif haskey(ENV, "E2E_HS_ALPHA_REL")
        parse(Float64, ENV["E2E_HS_ALPHA_REL"]) * s.d̄
    else
        error("design mode needs E2E_HS_ALPHA or E2E_HS_ALPHA_REL")
    end
    s = nothing; GC.gc(true); device === CuArray && CUDA.reclaim()
    spec = HyperspectralLens(; n_freqs = nf, n_depths = nz, α, ntrain, seed, maxeval, cg_reltol, cg_maxiter)
    println("\n--- design $(nf)x$(nz) ---")
    spec_text = E.lens_spec_text(spec, php, imghp)
    print(spec_text)
    # designed outside the library lock (a design can take hours, longer than the lock's staleness
    # limit); library_lens then finds it in inversedesign/. Skipped if the library or inversedesign/
    # already has this lens.
    existing = something(E._find_lens_by_spec(setup.dir, spec_text),
        E.find_matching_hyperspectral_design(php, imghp,
            E.hyperspectral_design_settings(spec, E.hyperspectral_channels(php, imghp, nf, nz), setup.PSF_scale)), Some(nothing))
    if existing === nothing
        out = E.design_hyperspectral_lens_gpu(php, imghp, spec, setup.PSF_scale; device, zchunk = min(nz, zchunk))
        println("run_folder = ", out.run_folder)
        println("loss: initial = $(out.loss_history[1])   final = $(out.loss_opt)   evaluations = $(length(out.loss_history))   return = $(out.return_value)")
    else
        println("already designed: ", existing, " -- not redesigning")
    end
    lens = E.library_lens(setup, spec, g, php, imghp; device)
    println("lens_folder = ", lens.dir)
end

println("\n=== Done ===")
