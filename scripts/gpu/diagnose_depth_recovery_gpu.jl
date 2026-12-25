using End2EndThermalImg
using CUDA
using Logging
using Statistics
using Printf
using Dates
using JLD2
using CSV
using DataFrames
const E = End2EndThermalImg

# Can the depth map be recovered at all with a given lens? (Test A, 10-30 cm.) For each lens and
# test object, reconstructs the same noisy image several ways and compares them:
#   flat start, lens β        the standard reconstruction (rechp's uniform_offset start)
#   flat start, weak β        the same with β = E2E_BETA_WEAK (depth almost unregularized)
#   true start, lens β / weak β   started from the true (T, z) -- does the truth stay put?
#   T fixed, weak β           T held at the truth, only z reconstructed (from the flat start)
#   linear: ...               the flat-start-weak-β and T-fixed variants again with linear
#                             interpolation between PSF depth nodes (smoothness_order = 0, which
#                             has a nonzero z-slope at the nodes; the noisy image is regenerated
#                             with that model too)
# For each it records L_T, L_z, how far z moved from the start, how many z values sit on a PSF depth
# node, and the reconstruction objective at the result vs at the true object (same α, β, image).
# If the objective at the result is LOWER than at the truth while the depth is wrong, the image
# doesn't pin the depth down (at this noise level and regularization); if it is HIGHER, a better
# (truer) solution exists that the reconstruction didn't find.
# Lens PSFs, α and β come from the baseline library (tuned α/β) or a run folder (trained α/β); the
# library and the run folders are only read. Writes depth_diagnostics/depth_recovery_<datetime>/.
# Submit with cluster_scripts/run_diagnose_depth_recovery_gpu.sh.
#
# Env vars:
#   E2E_PARAMS      parameter-set file (default scripts/params/production_10-30cm.jl); its tunehp
#                   picks the library tunings, its evalhp.seed the test draws
#   E2E_LENS        lenses separated by "+": uniform, monochromatic, achromatic, a lens entry name in
#                   the setup's library folder (e.g. hyperspectral_dd1f874f), or a run folder
#                   (optdata/opt_<datetime>, its latest checkpoint)
#   E2E_K           number of test draws (default 4), plus the MIT object
#   E2E_BETA_WEAK   the weak β (default 1e-12)
#   E2E_ZCHUNK      PSF depths per batched n2f FFT (default 9)
#   E2E_DEVICE      "cpu": run on the CPU (device = Array), for testing on a small problem

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), "   device = ", CUDA.functional() ? CUDA.name(CUDA.device()) : "none", "   host = ", gethostname())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
isfile(params_file) || error("E2E_PARAMS does not exist: $params_file")
println("params_file = ", params_file)
include(params_file)
tunehp = @isdefined(tunehp) ? tunehp : TuneHyperParams()
evalhp = @isdefined(evalhp) ? evalhp : EvaluateHyperParams()
lens_names = split(get(ENV, "E2E_LENS", "uniform+monochromatic+hyperspectral_dd1f874f+optdata/opt_2026-12-23T11:49:33.849+optdata/opt_2026-12-22T15:14:42.484"), '+'; keepempty = false)
K = parse(Int, get(ENV, "E2E_K", "4"))
β_weak = parse(Float64, get(ENV, "E2E_BETA_WEAK", "1e-12"))
device = get(ENV, "E2E_DEVICE", "gpu") == "cpu" ? Array : CuArray

out_dir = joinpath("depth_diagnostics", "depth_recovery_$(now())")
mkpath(out_dir)
println("out_dir = ", out_dir)
cp(params_file, joinpath(out_dir, "params_file.jl"))

@time g = E.gpu_setup(php, imghp; zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9")), device)
setup = E.baseline_setup(g, php, imghp, rechp)
smooth0 = Float64(imghp.smoothness_order)
T_background, z_middle = rechp.T_background, rechp.z_middle

# --- lenses: (; label, geoms, α, β, PSF_scale, source) -- found only, never designed or tuned here
function find_lens(name)
    if isfile(joinpath(name, "results.jld2"))
        st = E.load_checkpoint_state(name)
        E.setup_key_text(st.php, st.imghp, st.rechp) == E.setup_key_text(php, imghp, rechp) ||
            error("run folder $name has different php/imghp/rechp from $params_file")
        it = st.history[end].iteration
        return (; label = "end-to-end $(basename(name)) (it. $it)", geoms = E.unflatten_square_matrix(st.geoms_opt_flat),
                  α = st.α_opt, β = st.β_opt, PSF_scale = st.PSF_scale, source = "$(abspath(name)) iteration $it, trained α/β")
    end
    dir = if name in ("uniform", "monochromatic", "achromatic")
        spec = name == "uniform" ? UniformLens() : name == "monochromatic" ? MonochromaticLens() : AchromaticLens()
        E._find_lens_by_spec(setup.dir, E.lens_spec_text(spec, php, imghp))
    else
        isdir(joinpath(setup.dir, name)) ? joinpath(setup.dir, name) : nothing
    end
    dir === nothing && error("E2E_LENS: no library entry or run folder \"$name\" (library: $(setup.dir))")
    lens = E._load_lens(dir)
    tdir = joinpath(dir, E.tune_folder_name(tunehp))
    E._complete(tdir) || error("lens $dir has no finished tuning $(basename(tdir))")
    t = E._load_tuning(tdir)
    (; label = "$(lens.kind) $(basename(dir))", geoms = lens.geoms, α = t.α, β = t.β, PSF_scale = setup.PSF_scale,
       source = "$(abspath(dir)), tuned α/β from $(basename(tdir))")
end
lenses = [find_lens(n) for n in lens_names]
for l in lenses
    println("lens: ", l.label, "   α = ", l.α, "   β = ", l.β, "\n      ", l.source)
end

# --- test objects: K seeded test-set draws (the evaluation's) + the MIT logo
objects = [("test draw $k", o, n) for (k, (o, n)) in enumerate(E.seeded_draws(imghp, K, evalhp.seed, "test"))]
extras = E.default_extra_test_objects(php, imghp)
imit = findfirst(p -> first(p) == "MIT", extras)
if imit !== nothing
    (_, _), extra_draws = E._draw_test_objects(php, imghp, extras[imit:imit])
    push!(objects, ("MIT", last(only(extra_draws))...))
end

# --- helpers
n_obj = imghp.objN^2
z_start = E.initialize_object(imghp, rechp).zmap
node(z) = (z .- imghp.PSF_zlb) ./ imghp.PSF_Δz                 # PSF depth node coordinate, 0 .. PSF_zlen-1
u_start = node(z_start[1])

objective(obj, noisy_gpu, α, β) = E.gpu_objective(g.gim, E.flatten_object(obj), noisy_gpu, α, β, T_background, z_middle)

# z-only reconstruction with T held fixed: rechp's algorithm, scaling, bounds and stopping criteria
function reconstruct_z_only(noisy, Tmap, zinit, β)
    noisy_gpu = g.gim.device(noisy)
    zs = abs(z_middle)
    T_flat = vec(Tmap)
    fg(zflat) = E.gpu_objective_and_gradient(g.gim, [T_flat; zflat], noisy_gpu, 0.0, β, T_background, z_middle)
    f0 = fg(vec(zinit))[1]
    sc = (isfinite(f0) && f0 > 0) ? 10 / f0 : 1.0
    ncalls = Ref(0)
    opt = E.NLopt.Opt(rechp.algorithm, n_obj)
    E.NLopt.lower_bounds!(opt, fill(imghp.PSF_zlb / zs, n_obj))
    E.NLopt.upper_bounds!(opt, fill(imghp.PSF_zub / zs, n_obj))
    E.NLopt.min_objective!(opt, (x, grad) -> begin
        ncalls[] += 1
        v, gr = fg(x .* zs)
        length(grad) > 0 && (grad .= sc .* gr[n_obj+1:end] .* zs)
        sc * v
    end)
    E.NLopt.xtol_rel!(opt, rechp.xtol_rel); E.NLopt.ftol_rel!(opt, rechp.ftol_rel); E.NLopt.ftol_abs!(opt, rechp.ftol_abs)
    E.NLopt.maxeval!(opt, rechp.maxeval)
    _, xopt, ret = E.NLopt.optimize!(opt, vec(zinit) ./ zs)
    (; object_opt = (; Tmap = copy(Tmap), zmap = reshape(xopt .* zs, imghp.objN, imghp.objN)), return_value = ret, iterations = ncalls[])
end

function full_recon(noisy, α, β, init)
    r = E.gpu_reconstruct_Tmap_and_zmap(g.gim, noisy, α, β, jhp; objective_scale = :auto, object_init = init)
    (; object_opt = (; Tmap = Array(r.object_opt.Tmap), zmap = Array(r.object_opt.zmap)), return_value = r.return_value,
       iterations = length(r.objective_history))
end

rows = NamedTuple[]
saved = Dict{String, Any}()
t_all = @elapsed for l in lenses
    E.gpu_set_PSF_scale!(g.pm, l.PSF_scale)
    E.gpu_compute_fftPSFs!(g.pm, g.gim, l.geoms)
    for (objname, object, noise) in objects
        truth = (; Tmap = object.Tmap, zmap = object.zmap)
        flat = (; Tmap = object.Tmap, zmap = fill(z_middle, size(object.zmap)))
        recs = Tuple{String, Any, Float64}[]
        for linear in (false, true)
            g.gim.smoothness_order = linear ? 0.0 : smooth0
            clean = E.gpu_make_image(g.gim, object)
            noisy = E.apply_noise(imghp.noise_type, clean, noise)
            noisy_gpu = g.gim.device(noisy)
            E_noise = sum(abs2, noisy .- clean)
            variants = linear ?
                [("linear: flat start, weak β", () -> full_recon(noisy, l.α, β_weak, nothing), l.α, β_weak),
                 ("linear: T fixed, weak β", () -> reconstruct_z_only(noisy, object.Tmap, z_start, β_weak), 0.0, β_weak)] :
                [("flat start, lens β", () -> full_recon(noisy, l.α, l.β, nothing), l.α, l.β),
                 ("flat start, weak β", () -> full_recon(noisy, l.α, β_weak, nothing), l.α, β_weak),
                 ("true start, lens β", () -> full_recon(noisy, l.α, l.β, truth), l.α, l.β),
                 ("true start, weak β", () -> full_recon(noisy, l.α, β_weak, truth), l.α, β_weak),
                 ("T fixed, weak β", () -> reconstruct_z_only(noisy, object.Tmap, z_start, β_weak), 0.0, β_weak)]
            for (vname, run, α, β) in variants
                t = @elapsed r = run()
                o = r.object_opt
                L_T, L_z = E._L_parts(object, o)
                u, ut = node(o.zmap), node(object.zmap)
                interior = (u .> 0.05) .& (u .< imghp.PSF_zlen - 1 - 0.05)
                f_rec, f_true = objective(o, noisy_gpu, α, β), objective(truth, noisy_gpu, α, β)
                D_rec, D_true = objective(o, noisy_gpu, 0.0, 0.0), objective(truth, noisy_gpu, 0.0, 0.0)
                row = (; lens = l.label, object = objname, variant = vname, α, β, L = L_T + L_z, L_T, L_z,
                         L_z_flat = E._L_parts(object, flat)[2],
                         f_rec_over_f_true = f_rec / f_true, D_rec_over_E_noise = D_rec / E_noise, D_true_over_E_noise = D_true / E_noise,
                         corr_z = std(o.zmap) > 0 ? cor(vec(o.zmap), vec(object.zmap)) : 0.0,
                         mean_abs_node_shift = mean(abs.(u .- u_start)), frac_within_1_node_of_start = mean(abs.(u .- u_start) .<= 1),
                         frac_on_node = mean((abs.(u .- round.(u)) .< 0.05) .& interior), frac_at_z_bounds = mean(.!interior .& ((u .<= 0.05) .| (u .>= imghp.PSF_zlen - 1 - 0.05))),
                         iterations = r.iterations, return_value = string(r.return_value), time_s = t)
                push!(rows, row)
                push!(recs, (vname, o, L_T + L_z))
                @printf("%-45s %-12s %-28s L_T %.4f  L_z %.4f (flat %.4f)  f_rec/f_true %.4f  D_rec/E_noise %.3f  corr_z %+.2f  on-node %.2f  %4d its  %5.1f s\n",
                        l.label, objname, vname, L_T, L_z, row.L_z_flat, row.f_rec_over_f_true, row.D_rec_over_E_noise, row.corr_z, row.frac_on_node, r.iterations, t)
                flush(stdout)
            end
        end
        g.gim.smoothness_order = smooth0
        saved["$(l.label) | $objname"] = (; object = truth, recs)
        fname = replace("recon_$(l.label)_$(objname)", r"[^A-Za-z0-9_.-]+" => "_") * ".png"
        E._plot_reconstruction_comparison(truth, recs, joinpath(out_dir, fname);
            title = "$(l.label), $objname   (α = $(round(l.α, sigdigits = 3)), lens β = $(round(l.β, sigdigits = 3)), weak β = $β_weak)")
    end
end

df = DataFrame(rows)
CSV.write(joinpath(out_dir, "results.csv"), df)
jldsave(joinpath(out_dir, "results.jld2"); rows, saved, lens_names, K, β_weak, lenses = [(; l.label, l.α, l.β, l.PSF_scale, l.source) for l in lenses])

# summary: per lens and variant, means over the objects (and the count where the result's objective
# is below the truth's)
open(joinpath(out_dir, "summary.txt"), "w") do io
    for out in (io, stdout)
        println(out, "\nDepth-recovery diagnostic   ", out_dir, "\nparams: ", params_file, "\nobjects: ", join(first.(objects), ", "),
                "\nweak β = ", β_weak, "   total time ", round(t_all / 60, digits = 1), " min\n")
        println(out, "f_rec/f_true < 1: the reconstruction found an objective below the true object's (the image doesn't pin the answer down);")
        println(out, "> 1: the truth scores better, so the reconstruction stopped short of it. D/E_noise: data misfit / noise energy (truth ≈ 1).\n")
        for l in lenses
            println(out, "== ", l.label, "   (α = ", round(l.α, sigdigits = 4), ", lens β = ", round(l.β, sigdigits = 4), ")")
            @printf(out, "  %-28s %8s %8s %8s %10s %13s %12s %8s %9s %9s\n", "variant", "L_T", "L_z", "L_z flat", "corr_z", "f_rec<f_true", "D_rec/E_n", "on-node", "|Δnode|", "its")
            sub = df[df.lens .== l.label, :]
            for v in unique(sub.variant)
                s = sub[sub.variant .== v, :]
                @printf(out, "  %-28s %8.4f %8.4f %8.4f %+10.2f %8d / %-3d %12.3f %8.2f %9.1f %9.0f\n", v, mean(s.L_T), mean(s.L_z), mean(s.L_z_flat),
                        mean(s.corr_z), count(<(1), s.f_rec_over_f_true), nrow(s), mean(s.D_rec_over_E_noise), mean(s.frac_on_node), mean(s.mean_abs_node_shift), mean(s.iterations))
            end
            println(out)
        end
    end
end
println("\n=== Done ===")
println("out_dir = ", out_dir)
