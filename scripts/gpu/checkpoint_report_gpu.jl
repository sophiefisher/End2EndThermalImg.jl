using End2EndThermalImg
using CUDA
using Logging
const E = End2EndThermalImg

# Single-GPU-node version of scripts/checkpoint_report.jl: regenerates the initial-vs-checkpoint
# comparison artifacts (reconstruction_checkpoint*.png, PSFs_{initial,checkpoint}.png,
# geoms_comparison_checkpoint.png) for a run folder from its latest checkpoint. Works for runs from
# either endtoend_opt.jl or endtoend_opt_gpu.jl. Submit with cluster_scripts/run_checkpoint_report_gpu.sh:
#   E2E_RUN_FOLDER=optdata/opt_<datetime> sbatch cluster_scripts/run_checkpoint_report_gpu.sh

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))

run_folder = get(ENV, "E2E_RUN_FOLDER", "")
isempty(run_folder) && error("E2E_RUN_FOLDER must be set to the optdata/opt_<datetime> run folder to report on")
isdir(run_folder) || error("E2E_RUN_FOLDER does not exist: $run_folder")
isfile(joinpath(run_folder, "results.jld2")) || error("$run_folder has no results.jld2 -- nothing to report on")

println("\n--- loading checkpoint from ", run_folder, " ---")
state = E.load_checkpoint_state(run_folder)
php, imghp, opthp, rechp = state.php, state.imghp, state.opthp, state.rechp
iteration = state.history[end].iteration
println("checkpoint at iteration ", iteration, "  α = ", state.α_opt, "  β = ", state.β_opt, "  PSF_scale = ", state.PSF_scale)
jhp = JobHyperParams(php = php, imghp = imghp, opthp = opthp, rechp = rechp)

println("\n--- setup ---")
@time g = E.gpu_setup(php, imghp; zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9")))
E.gpu_set_PSF_scale!(g.pm, state.PSF_scale)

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

println("\n--- computing checkpoint report (GPU) ---")
@time E.save_checkpoint_report_gpu(g, run_folder, iteration, state.geoms_init_flat, state.geoms_opt_flat,
    state.α_opt, state.β_opt, jhp; extra_test_objects = extra_test_objects, verbose = true)

println("\n=== Done ===")
println("run_folder = ", run_folder)
println("iteration  = ", iteration)
