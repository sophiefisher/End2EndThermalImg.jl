using End2EndThermalImg
using CUDA
using Statistics
using Logging
const E = End2EndThermalImg

# Single-GPU-node version of scripts/endtoend_opt.jl: same parameter-set files, test objects and
# run-folder outputs, with every outer iteration computed on one GPU (src/gpu.jl, src/gpu_psf.jl,
# src/gpu_run.jl) in a single Julia process -- no Distributed workers. The starting point comes from
# the baseline library (resolve_start_gpu, src/gpu_baselines.jl): PSF_scale from the setup's uniform
# lens, the starting lens from opthp.geoms_init (or geoms_init_type), and α/β either literal or, for
# :tuned, the starting lens's tuned values, or for :tuned_monochromatic, the monochromatic lens's
# (tuned with the params file's `tunehp`, or TuneHyperParams() defaults, if the library doesn't have
# them yet). Submit with
# cluster_scripts/run_endtoend_opt_gpu.sh, e.g.
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_1-2m.jl cluster_scripts/run_endtoend_opt_gpu.sh
#
# Env vars:
#   E2E_PARAMS           parameter-set file (default scripts/params/production_10-30cm.jl)
#   E2E_ALPHA_INIT / E2E_BETA_INIT   override α_init / β_init: a number, "tuned" or "tuned_monochromatic"
#   E2E_EVALUATE         "0": skip the end-of-run evaluation against the baselines (evaluate_run_gpu,
#                        with the params file's `evalhp`, or EvaluateHyperParams() defaults). It can be
#                        run later on its own: cluster_scripts/run_evaluate_run_gpu.sh
#   E2E_ZCHUNK           PSF depths per batched n2f FFT (default 9), which bounds GPU memory
#   E2E_MAXEVAL          override opthp.maxeval (e.g. a few iterations for a smoke test). When
#                        resuming, the TOTAL iteration count to run up to (including the source's)
#   E2E_LEARNING_RATE    override opthp.learning_rate (Adam; geoms, and α/β unless the next is set)
#   E2E_LEARNING_RATE_AB override opthp.learning_rate_αβ (Adam rate for log α / log β only). Both
#                        also apply when resuming (the restored Adam moments are kept)
#   E2E_GEOMS_INIT       override the starting lens (opthp.geoms_init): uniform, monochromatic or
#                        achromatic (UniformLens() / MonochromaticLens() / AchromaticLens(), from the
#                        baseline library). With α/β :tuned they are then this lens's tuned values.
#                        Not allowed when resuming (the run continues from its own lens)
#   E2E_RESUME_FROM      a run folder (optdata/opt_<datetime>) to continue from its latest checkpoint,
#                        into a new run folder -- see resume_and_save_outer_optimization_gpu. Its own
#                        php/imghp/opthp/rechp/PSF_scale are used; E2E_ALPHA_INIT/BETA_INIT are ignored,
#                        and E2E_PARAMS (optional) only supplies `tunehp` / `evalhp` for the evaluation.

global_logger(ConsoleLogger(stdout))   # see endtoend_opt.jl
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

resume_from = get(ENV, "E2E_RESUME_FROM", "")
if isempty(resume_from)
    params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
    isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
    println("params_file = ", params_file)
    parse_αβ_init(s) = s == "tuned" ? :tuned : s == "tuned_monochromatic" ? :tuned_monochromatic : s == "auto" ? error("E2E_ALPHA_INIT/E2E_BETA_INIT = auto was removed -- use tuned or a number") : parse(Float64, s)
    αβ_init_override = (haskey(ENV, "E2E_ALPHA_INIT") ? parse_αβ_init(ENV["E2E_ALPHA_INIT"]) : nothing,
                        haskey(ENV, "E2E_BETA_INIT") ? parse_αβ_init(ENV["E2E_BETA_INIT"]) : nothing)
    include(params_file)
else
    isfile(joinpath(resume_from, "results.jld2")) || error("E2E_RESUME_FROM has no results.jld2: $resume_from")
    println("resuming from ", resume_from)
    checkpoint = E.load_checkpoint_state(resume_from)
    php, imghp, opthp, rechp = checkpoint.php, checkpoint.imghp, checkpoint.opthp, checkpoint.rechp
    println("checkpoint at iteration ", checkpoint.history[end].iteration, ": α = ", checkpoint.α_opt, ", β = ", checkpoint.β_opt)
    jhp = JobHyperParams(php = php, imghp = imghp, opthp = opthp, rechp = rechp)
    if haskey(ENV, "E2E_PARAMS")      # only for its tunehp / evalhp
        _settings = Module()
        Core.eval(_settings, :(using End2EndThermalImg))
        Base.include(_settings, abspath(ENV["E2E_PARAMS"]))
        isdefined(_settings, :tunehp) && (tunehp = _settings.tunehp)
        isdefined(_settings, :evalhp) && (evalhp = _settings.evalhp)
    end
end
tunehp = @isdefined(tunehp) ? tunehp : TuneHyperParams()
evalhp = get(ENV, "E2E_EVALUATE", "1") == "0" ? nothing : (@isdefined(evalhp) ? evalhp : EvaluateHyperParams())
zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9"))
# E2E_MAXEVAL: override opthp.maxeval (number of outer iterations), e.g. for a short smoke test;
# E2E_LEARNING_RATE / E2E_LEARNING_RATE_AB: override opthp.learning_rate / learning_rate_αβ
opthp_overrides = (; (haskey(ENV, "E2E_MAXEVAL") ? (; maxeval = parse(Int, ENV["E2E_MAXEVAL"])) : (;))...,
                     (haskey(ENV, "E2E_LEARNING_RATE") ? (; learning_rate = parse(Float64, ENV["E2E_LEARNING_RATE"])) : (;))...,
                     (haskey(ENV, "E2E_LEARNING_RATE_AB") ? (; learning_rate_αβ = parse(Float64, ENV["E2E_LEARNING_RATE_AB"])) : (;))...)
# E2E_GEOMS_INIT: override the starting lens (a fresh run only)
if haskey(ENV, "E2E_GEOMS_INIT")
    isempty(resume_from) || error("E2E_GEOMS_INIT cannot be used with E2E_RESUME_FROM (the run continues from its own lens)")
    name = ENV["E2E_GEOMS_INIT"]
    spec = name == "uniform" ? UniformLens() : name == "monochromatic" ? MonochromaticLens() : name == "achromatic" ? AchromaticLens() :
           error("E2E_GEOMS_INIT: unknown lens \"$name\" (expected uniform, monochromatic or achromatic)")
    opthp_overrides = (; opthp_overrides..., geoms_init = spec, geoms_init_type = "")
end
if !isempty(opthp_overrides)
    println("opthp overrides from the environment: ", opthp_overrides)
    opthp = OptimizeHyperParams(opthp; opthp_overrides...)
    jhp = JobHyperParams(php = php, imghp = imghp, opthp = opthp, rechp = rechp)
end

println("\n--- job params ---")
for (label, x) in ((:php, php), (:imghp, imghp), (:opthp, opthp), (:rechp, rechp), (:tunehp, tunehp), (:evalhp, evalhp))
    E.write_param_lines(stdout, label, x)
    println()
end

println("\n--- system params ---")
@time system_params = E.compute_system_parameters(php, imghp, rechp)

println("\n--- setup ---")
@time g = E.gpu_setup(php, imghp; zchunk)
if isempty(resume_from)
    println("\n--- starting point (baseline library) ---")
    @time start = E.resolve_start_gpu(g, jhp, tunehp)
    println("setup      = ", start.setup.dir, "   PSF_scale = ", start.PSF_scale)
    println("start lens = ", start.lens.dir)
    (start.αβ_lens === nothing || start.αβ_lens.dir == start.lens.dir) || println("α/β lens   = ", start.αβ_lens.dir)
    println("α = ", start.α, "  [", start.α_source, "]")
    println("β = ", start.β, "  [", start.β_source, "]")
    start.tuning === nothing || foreach(w -> println("WARNING (tuning): ", w), start.tuning.warnings)
end

# extra human-readable test objects (MIT logo, Gaussian) -- same as endtoend_opt.jl
extra_test_objects = E.default_extra_test_objects(php, imghp)

if isempty(resume_from)
    println("\n--- running outer optimization on the GPU (", opthp.maxeval, " iterations; α = ", start.α, ", β = ", start.β, ") ---")
    out = E.run_and_save_outer_optimization_gpu(g, start.geoms, start.α, start.β, jhp, start.PSF_scale, system_params;
        verbose = true, extra_test_objects = extra_test_objects, start, tunehp, evalhp)
else
    println("\n--- resuming outer optimization on the GPU (iterations ", checkpoint.history[end].iteration + 1, " to ", opthp.maxeval, ") ---")
    out = E.resume_and_save_outer_optimization_gpu(g, resume_from, jhp, system_params;
        verbose = true, extra_test_objects = extra_test_objects, tunehp, evalhp)
end

println("\n=== Done ===")
println("run_folder   = ", out.run_folder)
println("results_file = ", out.results_file)
println("final α      = ", out.α)
println("final β      = ", out.β)
println("final L      = ", out.history[end].L)
out.evaluation === nothing || println("evaluation   = ", out.evaluation.dir)
