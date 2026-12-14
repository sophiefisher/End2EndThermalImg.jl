using End2EndThermalImg
using CUDA
using Logging
const E = End2EndThermalImg

# Designs an achromatic lens on one GPU (design_achromatic_lens_gpu, src/gpu_inversedesign.jl) for a
# production parameter set: maximizes the minimum, over every Chebyshev frequency, of the raw centre
# PSF pixel at the centre PSF depth. Saves to inversedesign/achromatic_lens_<datetime>/, where the
# baseline library's AchromaticLens finds it (if the settings match). Design only -- no library entry
# or α/β tuning (for those: cluster_scripts/run_tune_baseline_gpu.sh with E2E_LENS=achromatic).
# Also writes the design's PSF mosaics (the same three plots a library lens entry gets) into the run
# folder, at the PSF_scale the library would use (from the uniform lens, gpu_choose_PSF_scale!).
#
# Env vars:
#   E2E_PARAMS     parameter-set file (default scripts/params/production_10-30cm.jl)
#   E2E_FORCE_NEW  "1": design a new lens even if a matching one already exists in inversedesign/
#   E2E_MAXEVAL / E2E_XTOL_REL / E2E_INEQ_TOL   design settings (default AchromaticLens(): 2000, 1e-8, 1e-8)
#   E2E_ZCHUNK     PSF depths per batched n2f FFT for the mosaics (default 9)
#   E2E_LOG_EVERY  print a flushed progress line (t, worst-case centre value, GPU s, NLopt s) every
#                  this many constraint evaluations (default 1; 0 = off)
#   E2E_MMA_VERBOSITY  NLopt's MMA "verbosity" parameter: MMA's own inner-iteration / dual printouts
#                  (default 1; 0 = off)
#   E2E_DUAL_MAXEVAL / E2E_DUAL_FTOL_REL  MMA's dual-subproblem limits; unset = NLopt's defaults
#                  (100000, 1e-14). Recorded in the design's settings only when set.
#
# Run via: sbatch --export=ALL,E2E_PARAMS=... cluster_scripts/run_design_achromatic_lens_gpu.sh

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
println("params_file = ", params_file)
include(params_file)
for (label, x) in ((:php, php), (:imghp, imghp))
    E.write_param_lines(stdout, label, x)
    println()
end
PSF_zcoords = E.get_PSF_zcoords(imghp)
freqs = E.get_freq_chebpoints(php)
println("design depth (centre PSF_zcoord) = ", PSF_zcoords[cld(length(PSF_zcoords), 2)] * php.wavcen, " μm;  ",
        length(freqs), " frequencies (", php.λlb_μm, "-", php.λub_μm, " μm)")

d = AchromaticLens()
maxeval = parse(Int, get(ENV, "E2E_MAXEVAL", string(d.maxeval)))
xtol_rel = parse(Float64, get(ENV, "E2E_XTOL_REL", string(d.xtol_rel)))
ineq_tol = parse(Float64, get(ENV, "E2E_INEQ_TOL", string(d.ineq_tol)))
log_every = parse(Int, get(ENV, "E2E_LOG_EVERY", "1"))
mma_verbosity = parse(Int, get(ENV, "E2E_MMA_VERBOSITY", "1"))
dual_maxeval = haskey(ENV, "E2E_DUAL_MAXEVAL") ? parse(Int, ENV["E2E_DUAL_MAXEVAL"]) : nothing
dual_ftol_rel = haskey(ENV, "E2E_DUAL_FTOL_REL") ? parse(Float64, ENV["E2E_DUAL_FTOL_REL"]) : nothing
settings = (; geoms_init_type = "uniform", xtol_rel, maxeval, ineq_tol, target_objective = 1.0,
              (dual_maxeval === nothing ? (;) : (; dual_maxeval))...,
              (dual_ftol_rel === nothing ? (;) : (; dual_ftol_rel))...)
println("settings = ", settings)
println("log_every = ", log_every, "   mma_verbosity = ", mma_verbosity,
        "   dual limits: ", dual_maxeval === nothing && dual_ftol_rel === nothing ? "NLopt defaults" : "set (see settings)")
flush(stdout)

match = E.find_matching_design("achromatic", php, imghp; design_settings = settings)
if match !== nothing && get(ENV, "E2E_FORCE_NEW", "0") != "1"
    println("\nA matching design already exists: ", match, "  (set E2E_FORCE_NEW=1 to design a new one anyway)")
    run_folder = match
else
    println("\n--- designing (GPU) ---")
    flush(stdout)
    t = @elapsed out = E.design_achromatic_lens_gpu(php, imghp; maxeval, xtol_rel, ineq_tol,
                                                    log_every, mma_verbosity, dual_maxeval, dual_ftol_rel)
    run_folder = out.run_folder
    n = length(out.objective_history)
    println("design time = ", round(t, digits = 1), " s  (", round(t / n, digits = 3), " s per evaluation)   evaluations = ", n)
    println("total GPU time = ", round(sum(out.gpu_seconds_history), digits = 1), " s;  total NLopt time = ",
            round(sum(out.nlopt_seconds_history) + out.nlopt_seconds_final, digits = 1), " s")
    println("t_opt = ", out.objective_opt, "   worst-case centre value = ", out.worst_center_final, "   return_value = ", out.return_value)
end

println("\n--- PSF mosaics at the library's PSF_scale (uniform lens) ---")
geoms = E.load_geoms(php, run_folder)
@time g = E.gpu_setup(php, imghp; zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9")))
PSF_scale, _ = E.gpu_choose_PSF_scale!(g, E.initialize_geoms(php, "uniform"), php, imghp)
PSFs = E.gpu_PSFs_at(g, geoms)
title = "achromatic lens, PSF_scale = $(round(PSF_scale, sigdigits = 4))"
for normalize in (false, true)
    E.plot_PSFs_mosaic(PSFs, g.PSF_zcoords, g.freqs, php; crop = 48, normalize,
        title = "$title, " * (normalize ? "each PSF divided by its total" : "raw"),
        savefile = joinpath(run_folder, "PSFs_mosaic_crop48_$(normalize ? "normalized" : "raw").png"))
end
E.plot_PSFs_mosaic(PSFs, g.PSF_zcoords, g.freqs, php; crop = typemax(Int), bin = 4, log_scale = true,
    title = "$title, raw", savefile = joinpath(run_folder, "PSFs_mosaic_full_log.png"))

println("\n=== Done ===")
println("run_folder = ", run_folder)
