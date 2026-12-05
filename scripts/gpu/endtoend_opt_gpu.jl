using End2EndThermalImg
using CUDA
using Statistics
using Logging
const E = End2EndThermalImg

# Single-GPU-node version of scripts/endtoend_opt.jl: same parameter-set files, overrides,
# starting geoms, PSF_scale choice, test objects and run-folder outputs, with every outer iteration
# computed on one GPU (src/gpu.jl, src/gpu_psf.jl, src/gpu_run.jl) in a single Julia process -- no
# Distributed workers. Submit with cluster_scripts/run_endtoend_opt_gpu.sh, e.g.
#   sbatch --export=ALL,E2E_PARAMS=scripts/params/production_1-2m.jl cluster_scripts/run_endtoend_opt_gpu.sh
#
# Env vars, as in endtoend_opt.jl: E2E_PARAMS (default scripts/params/production_10-30cm.jl),
# E2E_ALPHA_INIT / E2E_BETA_INIT (literal values only -- :auto isn't supported on the GPU path yet).
# Plus E2E_ZCHUNK (default 9): PSF depths per batched n2f FFT, which bounds GPU memory; and
# E2E_MAXEVAL: override opthp.maxeval (e.g. a few iterations for a smoke test).

global_logger(ConsoleLogger(stdout))   # see endtoend_opt.jl
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))
println("threads = ", Threads.nthreads())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
println("params_file = ", params_file)
parse_αβ_init(s) = s == "auto" ? :auto : parse(Float64, s)
αβ_init_override = (haskey(ENV, "E2E_ALPHA_INIT") ? parse_αβ_init(ENV["E2E_ALPHA_INIT"]) : nothing,
                    haskey(ENV, "E2E_BETA_INIT") ? parse_αβ_init(ENV["E2E_BETA_INIT"]) : nothing)
include(params_file)
zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9"))
# E2E_MAXEVAL: override opthp.maxeval (number of outer iterations), e.g. for a short smoke test
if haskey(ENV, "E2E_MAXEVAL")
    opthp = OptimizeHyperParams(opthp; maxeval = parse(Int, ENV["E2E_MAXEVAL"]))
    jhp = JobHyperParams(php = php, imghp = imghp, opthp = opthp, rechp = rechp)
end

println("\n--- job params ---")
for (label, x) in ((:php, php), (:imghp, imghp), (:opthp, opthp), (:rechp, rechp))
    E.write_param_lines(stdout, label, x)
    println()
end

println("\n--- system params ---")
@time system_params = E.compute_system_parameters(php, imghp, rechp)

println("\n--- setup ---")
@time g = E.gpu_setup(php, imghp; zchunk)
geoms = E.initialize_geoms(php, opthp; imghp = imghp)

println("\n--- choosing PSF_scale ---")
PSF_scale, mean_ref = E.gpu_choose_PSF_scale!(g, geoms, php, imghp)
println("chosen PSF_scale = ", PSF_scale, "  (mean(image) at reference_scale=1.0 was ", mean_ref, ")")

# extra human-readable test objects -- same as endtoend_opt.jl
Tlb, Tub = E.get_object_Textent(imghp.object_type)
zlb_μm, zub_μm = E.get_object_zextent(imghp.object_type)
mit_object_type = LoadedObject(
    Tmap_path = "objdata/MIT$(imghp.objN).csv",
    zmap_path = "objdata/MIT$(imghp.objN)_zmap.csv",
    Tlb = Tlb, Tub = Tub, zlb_μm = zlb_μm, zub_μm = zub_μm,
    php = php
)
gaussian_object_type = GaussianObject(
    Tlb = Tlb, Tub = Tub, std_dev_T = imghp.objN / 4,
    zlb_μm = zlb_μm, zub_μm = zub_μm, std_dev_z = imghp.objN / 4,
    php = php
)
extra_test_objects = ["MIT" => mit_object_type, "Gaussian" => gaussian_object_type]

println("\n--- running outer optimization on the GPU (", opthp.maxeval, " iterations) ---")
out = E.run_and_save_outer_optimization_gpu(g, geoms, rechp.α_init, rechp.β_init, jhp, PSF_scale, system_params;
    verbose = true, extra_test_objects = extra_test_objects)

println("\n=== Done ===")
println("run_folder   = ", out.run_folder)
println("results_file = ", out.results_file)
println("final α      = ", out.α)
println("final β      = ", out.β)
println("final L      = ", out.history[end].L)
