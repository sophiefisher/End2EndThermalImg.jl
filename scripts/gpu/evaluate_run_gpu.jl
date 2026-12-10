using End2EndThermalImg
using CUDA
using Logging
const E = End2EndThermalImg

# Evaluates an end-to-end run (its latest checkpoint) against the baseline lenses on one GPU --
# the same evaluation the end-to-end job runs when training ends (evaluate_run_gpu,
# src/gpu_baselines.jl). For runs that ended early, ran before this existed, or to compare against
# baselines added later. Writes run_folder/evaluation_<datetime>/. Submit with
# cluster_scripts/run_evaluate_run_gpu.sh, e.g.
#   sbatch --export=ALL,E2E_RUN_FOLDER=optdata/opt_<datetime> cluster_scripts/run_evaluate_run_gpu.sh
#
# Env vars:
#   E2E_RUN_FOLDER   the run folder (required)
#   E2E_PARAMS       optional parameter-set file, used only for its `tunehp` / `evalhp` (the physics,
#                    imaging and reconstruction settings always come from the run's checkpoint);
#                    without it, or for whichever it doesn't define, the defaults
#                    TuneHyperParams() / EvaluateHyperParams() are used
#   E2E_ZCHUNK       PSF depths per batched n2f FFT (default 9)

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

run_folder = get(ENV, "E2E_RUN_FOLDER", "")
isempty(run_folder) && error("E2E_RUN_FOLDER must be set to the optdata/opt_<datetime> run folder to evaluate")
isfile(joinpath(run_folder, "results.jld2")) || error("$run_folder has no results.jld2")
println("run_folder = ", run_folder)

tunehp, evalhp = TuneHyperParams(), EvaluateHyperParams()
if haskey(ENV, "E2E_PARAMS")
    settings = Module()
    Core.eval(settings, :(using End2EndThermalImg))
    Base.include(settings, abspath(ENV["E2E_PARAMS"]))
    isdefined(settings, :tunehp) && (tunehp = settings.tunehp)
    isdefined(settings, :evalhp) && (evalhp = settings.evalhp)
    println("tunehp / evalhp from ", ENV["E2E_PARAMS"], " (where defined)")
end

state = E.load_checkpoint_state(run_folder)
php, imghp = state.php, state.imghp
println("checkpoint at iteration ", state.history[end].iteration, ": α = ", state.α_opt, ", β = ", state.β_opt)
for (label, x) in ((:php, php), (:imghp, imghp), (:rechp, state.rechp), (:tunehp, tunehp), (:evalhp, evalhp))
    E.write_param_lines(stdout, label, x)
    println()
end

println("\n--- setup ---")
@time g = E.gpu_setup(php, imghp; zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9")))

println("\n--- evaluating ---")
@time out = E.evaluate_run_gpu(g, run_folder, tunehp, evalhp; extra_test_objects = E.default_extra_test_objects(php, imghp))
println(read(joinpath(out.dir, "summary.txt"), String))

println("\n=== Done ===")
println("evaluation_folder = ", out.dir)
