using End2EndThermalImg
using CUDA
using Logging
const E = End2EndThermalImg

# Adds PSF mosaics to finished end-to-end run folders (e.g. plot types added after the run): for each
# run, the initial and latest-saved (results.jld2) geoms' PSFs at the run's PSF_scale, drawn by
# _gpu_save_PSF_mosaics (src/gpu_run.jl) with the same names and shared color scales a new run gets.
# Only the requested plot types are drawn, so the run's other files are untouched.
#
# Env vars:
#   E2E_RUN_FOLDERS  space-separated run folders (optdata/opt_<datetime> ...)
#   E2E_MOSAICS      space-separated plot types (default "full_raw full_normalized"; any of
#                    crop48 full_raw full_normalized full_log)
#   E2E_ZCHUNK       PSF depths per batched n2f FFT (default 9)
#
# Run via: sbatch --export=ALL,E2E_RUN_FOLDERS="optdata/opt_a optdata/opt_b" cluster_scripts/run_add_run_PSF_mosaics_gpu.sh

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.name(CUDA.device()))

run_folders = split(get(ENV, "E2E_RUN_FOLDERS", ""))
isempty(run_folders) && error("E2E_RUN_FOLDERS must list at least one run folder")
only = split(get(ENV, "E2E_MOSAICS", "full_raw full_normalized"))
zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9"))
println("plot types = ", join(only, ", "))

g = nothing
g_key = ""
for rf in run_folders
    isfile(joinpath(rf, "results.jld2")) || error("no results.jld2 in $rf")
    s = E.load_checkpoint_state(rf)
    it = s.history[end].iteration
    key = sprint(E.write_param_lines, :php, s.php) * sprint(E.write_param_lines, :imghp, s.imghp)
    if key != g_key      # (re)build the GPU model only when the setup changes
        global g, g_key
        g === nothing || E.gpu_release!(g)
        println("\n--- setup for ", rf, " ---")
        @time g = E.gpu_setup(s.php, s.imghp; zchunk)
        g_key = key
    end
    E.gpu_set_PSF_scale!(g.pm, s.PSF_scale)
    PSFs_initial = E.gpu_PSFs_at(g, E.unflatten_square_matrix(s.geoms_init_flat))
    PSFs_final = E.gpu_PSFs_at(g, E.unflatten_square_matrix(s.geoms_opt_flat))
    E._gpu_save_PSF_mosaics(g, rf, PSFs_initial, PSFs_final, s.php; only)
    println(rf, " (iteration ", it, "): wrote ", join(["PSFs_{initial,final}_$(o).png" for o in only], ", "))
    flush(stdout)
end
println("\n=== Done ===")
