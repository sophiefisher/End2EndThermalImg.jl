using End2EndThermalImg
using CUDA
using Logging
const E = End2EndThermalImg

# Designs a monochromatic lens on one GPU (design_monochromatic_lens_gpu, src/gpu_inversedesign.jl)
# for a production parameter set: maximizes the centre PSF pixel at the centre frequency and the
# centre PSF depth. Saves to inversedesign/monochromatic_lens_<datetime>/ exactly like the CPU
# design_monochromatic_lens, so geoms_init_type = "monochromatic" (find_or_design_monochromatic_lens)
# reuses it afterwards, and a convergence study can load it (its results.jld2 has geoms_opt_flat).
#
# Env vars:
#   E2E_PARAMS     parameter-set file (default scripts/params/production_10-30cm.jl)
#   E2E_FORCE_NEW  "1": design a new lens even if a matching one already exists in inversedesign/
#   E2E_MAXEVAL    MMA iterations (default 500, as the CPU version)
#   E2E_PLOT_PSFS  "0" to skip plotting every (freq, z) PSF of the design (default: plot)
#
# Run via: sbatch cluster_scripts/run_design_monochromatic_lens_gpu.sh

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
println("design depth (centre PSF_zcoord) = ", PSF_zcoords[cld(length(PSF_zcoords), 2)], " (unitless) = ",
        PSF_zcoords[cld(length(PSF_zcoords), 2)] * php.wavcen, " μm;  design frequency index ", cld(length(freqs), 2), "/", length(freqs))

maxeval = parse(Int, get(ENV, "E2E_MAXEVAL", "500"))
plot_PSFs = get(ENV, "E2E_PLOT_PSFS", "1") != "0"
design(php, imghp) = E.design_monochromatic_lens_gpu(php, imghp; maxeval, plot_PSFs)

match = E.find_matching_monochromatic_design(php, imghp)
if match !== nothing && get(ENV, "E2E_FORCE_NEW", "0") != "1"
    println("\nA matching design already exists: ", match, "  (set E2E_FORCE_NEW=1 to design a new one anyway)")
    run_folder = match
else
    println("\n--- designing (GPU, maxeval = $maxeval) ---")
    t = @elapsed out = design(php, imghp)
    run_folder = dirname(out.results_file)
    println("design time = ", round(t, digits = 1), " s   objective_opt = ", out.objective_opt, "   return_value = ", out.return_value,
            "   evaluations = ", length(out.objective_history))
end

println("\n=== Done ===")
println("run_folder = ", run_folder)
