using End2EndThermalImg
using CUDA
using Logging
const E = End2EndThermalImg

# Tunes α/β for one or more baseline lenses on one GPU, filling the baseline library
# (baselines/, src/gpu_baselines.jl): the setup's PSF_scale (uniform lens), each lens (designed if
# neither the library nor inversedesign/ has it), and its tuning (broad sweep + Nelder-Mead over the
# tuning set). Anything already in the library is reused. Submit with
# cluster_scripts/run_tune_baseline_gpu.sh, e.g.
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_10-30cm.jl,E2E_LENS=monochromatic cluster_scripts/run_tune_baseline_gpu.sh
#
# Env vars:
#   E2E_PARAMS          parameter-set file (default scripts/params/production_10-30cm.jl). Its
#                       `tunehp` is used if it defines one, else TuneHyperParams() defaults.
#   E2E_LENS            lenses to tune, separated by "+" (sbatch --export splits on commas):
#                       uniform, monochromatic, achromatic, or the name of an existing lens entry in
#                       this setup's library folder (e.g. hyperspectral_9e4a0ad6), whose spec is
#                       rebuilt from its saved settings (lens_spec_from_entry) -- one sbatch per lens
#                       tunes several in parallel (default "uniform+monochromatic")
#   E2E_FORCE_REDESIGN  "1": design the monochromatic / achromatic lens anew (a new library entry)
#                       even if one exists
#   E2E_ZCHUNK          PSF depths per batched n2f FFT (default 9)

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
println("params_file = ", params_file)
include(params_file)
tunehp = @isdefined(tunehp) ? tunehp : TuneHyperParams()

lens_names = split(get(ENV, "E2E_LENS", "uniform+monochromatic"), '+'; keepempty = false)
force_redesign = get(ENV, "E2E_FORCE_REDESIGN", "0") == "1"
zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9"))

println("\n--- params ---")
for (label, x) in ((:php, php), (:imghp, imghp), (:rechp, rechp), (:tunehp, tunehp))
    E.write_param_lines(stdout, label, x)
    println()
end
println("lenses = ", lens_names, "   force_redesign = ", force_redesign)

println("\n--- setup ---")
@time g = E.gpu_setup(php, imghp; zchunk)

setup = E.baseline_setup(g, php, imghp, rechp)
specs = map(lens_names) do name
    name == "uniform" ? UniformLens() :
    name == "monochromatic" ? MonochromaticLens() :
    name == "achromatic" ? AchromaticLens() :
    isdir(joinpath(setup.dir, name)) ? E.lens_spec_from_entry(joinpath(setup.dir, name), php, imghp) :
    error("E2E_LENS: unknown lens \"$name\" (expected uniform, monochromatic, achromatic or a lens entry in $(setup.dir))")
end
println("specs = ", specs)
entries = [name in ("uniform", "monochromatic", "achromatic") ? "" : name for name in lens_names]
force_redesign && any(!isempty, entries) && error("E2E_FORCE_REDESIGN = 1 with a lens entry in E2E_LENS would design that lens anew -- not allowed")
for (spec, entry) in zip(specs, entries)
    println("\n--- ", E.lens_label(spec), " lens ---")
    t = @elapsed begin
        lens = E.library_lens(setup, spec, g, php, imghp; force_redesign)
        isempty(entry) || basename(lens.dir) == entry ||
            @warn "the library resolved this spec to a newer entry with the same settings" requested = entry used = basename(lens.dir)
        fresh = !E._complete(joinpath(lens.dir, E.tune_folder_name(tunehp)))
        tuning = E.library_tuning(setup, lens, tunehp, g, jhp)
    end
    println("lens_folder = ", lens.dir)
    println(fresh ? "new_tuning_folder = " : "cached_tuning_folder = ", tuning.dir)
    println("α = ", tuning.α, "   β = ", tuning.β, "   mean L = ", tuning.mean_L, "   time = ", round(t / 60, digits = 1), " min")
    isempty(tuning.warnings) || foreach(w -> println("WARNING: ", w), tuning.warnings)
end

println("\n=== Done ===")
