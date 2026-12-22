using End2EndThermalImg
using CUDA
using Logging
const E = End2EndThermalImg

# Pictures of a finished baseline-library tuning's sweep: reconstructs one tuning draw at every
# (α, β) point of the tuning's broad sweep (and its chosen point) and saves
# sweep_reconstructions_{Tmap,zmap}.png and sweep_reconstructions.jld2 into the tuning folder
# (sweep_reconstructions_gpu, src/gpu_baselines.jl). The tuning itself is not modified. Each
# recomputed L is checked against the per-draw L the tuning saved. Submit with
# cluster_scripts/run_plot_tuning_sweep_reconstructions_gpu.sh, e.g.
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_10-30cm.jl,E2E_LENS=hyperspectral_9b4f6937 cluster_scripts/run_plot_tuning_sweep_reconstructions_gpu.sh
#
# Env vars:
#   E2E_PARAMS   parameter-set file (default scripts/params/production_10-30cm.jl); its `tunehp`
#                selects the tuning folder
#   E2E_LENS     lenses, separated by "+": uniform, monochromatic, achromatic or the name of a lens
#                entry in this setup's library folder (e.g. hyperspectral_9b4f6937); each must
#                already have a finished tuning (default monochromatic)
#   E2E_DRAW     which tuning draw to reconstruct (default 1, the object of reconstruction_1.png)
#   E2E_TEST_OBJECT  MIT or Gaussian: reconstruct that test object instead of a tuning draw (same
#                seeded noise as the end-of-run evaluation); saved as sweep_reconstructions_<name>_*
#   E2E_ZCHUNK   PSF depths per batched n2f FFT (default 9)
#   E2E_DEVICE   "cpu": run the GPU code on the CPU (device = Array), for testing on a small problem

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.functional() ? CUDA.name(CUDA.device()) : "none", "   host = ", gethostname())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
println("params_file = ", params_file)
include(params_file)
tunehp = @isdefined(tunehp) ? tunehp : TuneHyperParams()
lens_names = split(get(ENV, "E2E_LENS", "monochromatic"), '+'; keepempty = false)
draw = parse(Int, get(ENV, "E2E_DRAW", "1"))
test_object = get(ENV, "E2E_TEST_OBJECT", "")
device = get(ENV, "E2E_DEVICE", "gpu") == "cpu" ? Array : CuArray

@time g = E.gpu_setup(php, imghp; zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9")), device)
setup = E.baseline_setup(g, php, imghp, rechp)
for name in lens_names
    spec = name == "uniform" ? UniformLens() : name == "monochromatic" ? MonochromaticLens() :
           name == "achromatic" ? AchromaticLens() :
           isdir(joinpath(setup.dir, name)) ? E.lens_spec_from_entry(joinpath(setup.dir, name), php, imghp) :
           error("E2E_LENS: unknown lens \"$name\" (expected uniform, monochromatic, achromatic or a lens entry in $(setup.dir))")
    # find the entry only: never design a lens here
    hit = E._find_lens_by_spec(setup.dir, E.lens_spec_text(spec, php, imghp))
    hit === nothing && error("no library entry for $name in $(setup.dir)")
    lens = E._load_lens(hit)
    println("\n--- ", E.lens_label(spec), " lens: ", lens.dir, " ---")
    out = E.sweep_reconstructions_gpu(setup, lens, tunehp, g, jhp; draw, test_object)
    println("tuning_folder = ", out.tdir)
    isempty(test_object) && println("largest rel. difference from the tuning's saved L = ", out.max_rel_diff,
            out.max_rel_diff <= 1e-6 ? "   (reproduced)" : "   (NOT reproduced exactly -- see the log)")
    foreach(f -> println("saved ", f), out.files)
end
println("\n=== Done ===")
