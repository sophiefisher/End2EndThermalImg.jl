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

# Can the depth map be recovered with a given lens, and can a staged reconstruction find it? For
# each lens and test object, reconstructs the same noisy image (production forward model) several
# ways and compares them. "joint" = T and z reconstructed together, "T fixed" = T held at the truth
# and only z reconstructed; all start from rechp's flat (uniform_offset) start.
#   flat start, lens β             the standard reconstruction (joint)
#   flat start, weak β             the same with β = E2E_BETA_WEAK (depth almost unregularized)
#   T fixed, weak β                single stage, T at the truth
#   coarse-to-fine, joint / T fixed   stages on a subset of the PSF depth nodes (E2E_C2F_NODES,
#                                  e.g. 5, 9, 17, 33, 65 = every 16th, 8th, ... node), each started
#                                  from the previous stage's result, weak β throughout
#   β continuation, joint / T fixed   stages on the full grid with β from the lens's β down to the
#                                  weak β, ÷E2E_BETA_FACTOR per stage
#   coarse-to-fine + β continuation, joint   the coarse-to-fine stages with β lowered geometrically
#                                  from the lens's β to the weak β alongside them
# Every stage but the last uses linear interpolation between depth nodes (smoothness_order = 0): the
# production smooth step has zero z-slope at every node, and the flat start (node 32.5 of 0..64) sits
# right next to coarse node 32, and a strong-β result sits exactly on node 32. The last stage is
# always the production objective (all nodes, production smoothness_order, the variant's final β), so
# its result is what the end-to-end implicit-differentiation gradient would be taken at.
# For each it records L_T, L_z, how far z moved from the start, how many z values sit on a PSF depth
# node, and the data misfit at the result over the misfit at the truth (= the noise energy). For the
# T-fixed variants a ratio well above 1 means a better (truer) depth map exists that the optimizer
# didn't reach. For the joint variants (E2E_MINRES) it also runs the end-to-end gradient's minres
# adjoint solve at the result (with the variant's final β), recording whether it converges.
# Per-stage results go to stages.csv.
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
#   E2E_C2F_NODES   coarse-to-fine node counts, comma-separated (default 5,9,17,33,65); each n must
#                   have (PSF_zlen - 1) divisible by n - 1, and PSF_zlen is appended if missing
#   E2E_BETA_FACTOR β-continuation step (default 10)
#   E2E_MINRES      "0": skip the minres check (default "1")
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
c2f_nodes = parse.(Int, split(get(ENV, "E2E_C2F_NODES", "5,9,17,33,65"), ','; keepempty = false))
β_factor = parse(Float64, get(ENV, "E2E_BETA_FACTOR", "10"))
do_minres = get(ENV, "E2E_MINRES", "1") != "0"
device = get(ENV, "E2E_DEVICE", "gpu") == "cpu" ? Array : CuArray
last(c2f_nodes) == imghp.PSF_zlen || push!(c2f_nodes, imghp.PSF_zlen)
for n in c2f_nodes
    (n >= 2 && (imghp.PSF_zlen - 1) % (n - 1) == 0) ||
        error("E2E_C2F_NODES: $n nodes don't evenly subsample PSF_zlen = $(imghp.PSF_zlen) (need (PSF_zlen - 1) divisible by n - 1)")
end
β_factor > 1 || error("E2E_BETA_FACTOR must be > 1")
println("coarse-to-fine nodes: ", c2f_nodes, "   β-continuation factor: ", β_factor, "   minres check: ", do_minres)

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
nZ = imghp.PSF_zlen
flat_start = E.initialize_object(imghp, rechp)
z_start = flat_start.zmap
node(z) = (z .- imghp.PSF_zlb) ./ imghp.PSF_Δz                 # PSF depth node coordinate, 0 .. PSF_zlen-1
u_start = node(z_start[1])

# the production objective (g.gim with smoothness_order = smooth0)
objective(obj, noisy_gpu, α, β) = E.gpu_objective(g.gim, E.flatten_object(obj), noisy_gpu, α, β, T_background, z_middle)

# An imager on every `stride`-th PSF depth node of g.gim, sharing its current PSFs (same depth range,
# Δz × stride), with linear interpolation between those nodes. Rebuilt per lens.
function subgrid_imager(gim, stride)
    iZs = collect(1:stride:gim.nZ)
    ks = vec([iF + (iZ - 1) * gim.nF for iF in 1:gim.nF, iZ in iZs])
    fftK = gim.fftK[:, :, ks]
    padbuf = similar(fftK)
    accbuf = similar(gim.accbuf)
    E.GPUImager(fftK, gim.w4, gim.freqs4, gim.zc4[:, :, :, iZs], gim.nF, length(iZs), gim.objN, gim.imgN, gim.P,
                gim.Δz * stride, 0.0, gim.wavcen, padbuf, accbuf, gim.device,
                E.plan_fft!(padbuf, (1, 2)), E.plan_ifft!(padbuf, (1, 2)), E.plan_fft!(accbuf), E.plan_ifft!(accbuf))
end
release_imager!(im) = (for a in (im.fftK, im.padbuf, im.accbuf); a isa CuArray && CUDA.unsafe_free!(a); end; nothing)

# z-only reconstruction with T held fixed, on imager `im`: rechp's algorithm, scaling, bounds and
# stopping criteria
function reconstruct_z_only(im, noisy, Tmap, zinit, β)
    noisy_gpu = im.device(noisy)
    zs = abs(z_middle)
    T_flat = vec(Tmap)
    fg(zflat) = E.gpu_objective_and_gradient(im, [T_flat; zflat], noisy_gpu, 0.0, β, T_background, z_middle)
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

function reconstruct_joint(im, noisy, α, β, init)
    r = E.gpu_reconstruct_Tmap_and_zmap(im, noisy, α, β, jhp; objective_scale = :auto, object_init = init)
    (; object_opt = (; Tmap = Array(r.object_opt.Tmap), zmap = Array(r.object_opt.zmap)), return_value = r.return_value,
       iterations = length(r.objective_history))
end

# Runs `stages` [(nodes, β), ...] from the flat start, each stage started from the previous result.
# mode :joint reconstructs (T, z) with α; :zonly holds T at the truth. Every stage but the last uses
# linear interpolation; the last is the production objective, so it must be on all nodes.
function run_staged(mode, noisy, object, α, stages, coarse)
    first(last(stages)) == nZ || error("the last stage must use all $nZ nodes")
    cur = (; Tmap = copy(flat_start.Tmap), zmap = copy(flat_start.zmap))
    its = 0
    ret = nothing
    stage_out = NamedTuple[]
    try
        for (s, (n, β)) in enumerate(stages)
            final = s == length(stages)
            im = n == nZ ? g.gim : coarse[n]
            n == nZ && (g.gim.smoothness_order = final ? smooth0 : 0.0)
            t = @elapsed r = mode == :joint ? reconstruct_joint(im, noisy, α, β, cur) :
                                              reconstruct_z_only(im, noisy, object.Tmap, cur.zmap, β)
            cur = r.object_opt
            its += r.iterations
            ret = r.return_value
            push!(stage_out, (; stage = s, nodes = n, β, linear = !final, iterations = r.iterations,
                                return_value = string(r.return_value), time_s = t, object_opt = cur))
        end
    finally
        g.gim.smoothness_order = smooth0
    end
    (; object_opt = cur, return_value = ret, iterations = its, stages = stage_out)
end

# The end-to-end gradient's adjoint solve (gpu_outer_iteration's b, Hessian and minres!) at a joint
# result, with that result's α, β -- does it converge?
function minres_check(object, o, noise, α, β)
    idx = E.get_free_and_active_indices(o, imghp)
    N = length(idx.free_T) + length(idx.free_z)
    N == 0 && return (; minres_converged = missing, minres_iters = 0, n_free = 0, t_minres = 0.0)
    b = [vec(2 .* (object.Tmap .- o.Tmap) ./ sum(abs2, object.Tmap))[idx.free_T];
         vec(2 .* (object.zmap .- o.zmap) ./ sum(abs2, object.zmap))[idx.free_z]]
    A = E.gpu_build_hessian_operator(g.gim, object, o, noise, imghp.noise_type, α, β, php, imghp)
    t = @elapsed (_, h) = E.IterativeSolvers.minres!(zeros(N), A, b; log = true)
    (; minres_converged = h.isconverged, minres_iters = h.iters, n_free = N, t_minres = t)
end

# --- stage schedules
single(β) = [(nZ, β)]
c2f(β) = [(n, β) for n in c2f_nodes]
# β from βs down to β_weak, ÷β_factor per stage (the last step may be smaller)
function β_list(βs)
    βs <= β_weak && return [β_weak]
    k = floor(Int, log(βs / β_weak) / log(β_factor) - 1e-9)
    [[βs / β_factor^j for j in 0:k]; β_weak]
end
cont(βs) = [(nZ, b) for b in β_list(βs)]
function c2f_cont(βs)
    S = length(c2f_nodes)
    (S == 1 || βs <= β_weak) && return c2f(β_weak)
    [(n, βs * (β_weak / βs)^((s - 1) / (S - 1))) for (s, n) in enumerate(c2f_nodes)]
end
describe(stages) = join(["$(n) nodes β=$(round(β, sigdigits = 3))" for (n, β) in stages], " → ")

rows = NamedTuple[]
stage_rows = NamedTuple[]
saved = Dict{String, Any}()
t_all = @elapsed for l in lenses
    E.gpu_set_PSF_scale!(g.pm, l.PSF_scale)
    E.gpu_compute_fftPSFs!(g.pm, g.gim, l.geoms)
    coarse = Dict(n => subgrid_imager(g.gim, (nZ - 1) ÷ (n - 1)) for n in c2f_nodes if n < nZ)
    variants = [("flat start, lens β", :joint, single(l.β), l.α),
                ("flat start, weak β", :joint, single(β_weak), l.α),
                ("T fixed, weak β", :zonly, single(β_weak), 0.0),
                ("coarse-to-fine, T fixed", :zonly, c2f(β_weak), 0.0),
                ("coarse-to-fine, joint", :joint, c2f(β_weak), l.α),
                ("β continuation, T fixed", :zonly, cont(l.β), 0.0),
                ("β continuation, joint", :joint, cont(l.β), l.α),
                ("coarse-to-fine + β cont., joint", :joint, c2f_cont(l.β), l.α)]
    for (vname, _, stages, _) in variants
        println("  ", l.label, " | ", vname, ": ", describe(stages))
    end
    for (objname, object, noise) in objects
        truth = (; Tmap = object.Tmap, zmap = object.zmap)
        flat = (; Tmap = object.Tmap, zmap = fill(z_middle, size(object.zmap)))
        L_z_flat = E._L_parts(object, flat)[2]
        recs = Tuple{String, Any, Float64}[]
        clean = E.gpu_make_image(g.gim, object)
        noisy = E.apply_noise(imghp.noise_type, clean, noise)
        noisy_gpu = g.gim.device(noisy)
        E_noise = sum(abs2, noisy .- clean)
        D_true = objective(truth, noisy_gpu, 0.0, 0.0)
        for (vname, mode, stages, α) in variants
            β = last(last(stages))
            t = @elapsed r = run_staged(mode, noisy, object, α, stages, coarse)
            o = r.object_opt
            L_T, L_z = E._L_parts(object, o)
            u = node(o.zmap)
            interior = (u .> 0.05) .& (u .< nZ - 1 - 0.05)
            D_rec = objective(o, noisy_gpu, 0.0, 0.0)
            mr = (do_minres && mode == :joint) ? minres_check(object, o, noise, α, β) :
                 (; minres_converged = missing, minres_iters = missing, n_free = missing, t_minres = missing)
            row = (; lens = l.label, object = objname, variant = vname, mode = string(mode), α, β_final = β,
                     n_stages = length(stages), L = L_T + L_z, L_T, L_z, L_z_flat,
                     D_rec_over_E_noise = D_rec / E_noise, D_true_over_E_noise = D_true / E_noise,
                     corr_z = std(o.zmap) > 0 ? cor(vec(o.zmap), vec(object.zmap)) : 0.0,
                     mean_abs_node_shift = mean(abs.(u .- u_start)), frac_within_1_node_of_start = mean(abs.(u .- u_start) .<= 1),
                     frac_on_node = mean((abs.(u .- round.(u)) .< 0.05) .& interior), frac_at_z_bounds = mean(.!interior .& ((u .<= 0.05) .| (u .>= nZ - 1 - 0.05))),
                     iterations = r.iterations, return_value = string(r.return_value), time_s = t, mr...)
            push!(rows, row)
            push!(recs, (vname, o, L_T + L_z))
            for st in r.stages
                sLT, sLz = E._L_parts(object, st.object_opt)
                push!(stage_rows, (; lens = l.label, object = objname, variant = vname, st.stage, st.nodes, st.β, st.linear,
                                     L_T = sLT, L_z = sLz, L_z_flat, D_over_E_noise = objective(st.object_opt, noisy_gpu, 0.0, 0.0) / E_noise,
                                     st.iterations, st.return_value, st.time_s))
                length(r.stages) > 1 && @printf("      stage %d (%2d nodes, β %.2e%s): L_T %.4f  L_z %.4f  D/E_noise %.3f  %4d its\n",
                        st.stage, st.nodes, st.β, st.linear ? ", linear" : "", sLT, sLz, last(stage_rows).D_over_E_noise, st.iterations)
            end
            @printf("%-45s %-12s %-32s L_T %.4f  L_z %.4f (flat %.4f)  D_rec/E_noise %.3f  corr_z %+.2f  on-node %.2f  %5d its  %6.1f s%s\n",
                    l.label, objname, vname, L_T, L_z, L_z_flat, row.D_rec_over_E_noise, row.corr_z, row.frac_on_node, r.iterations, t,
                    mode == :joint && do_minres ? "  minres $(mr.minres_converged === true ? "converged" : "NOT converged") ($(mr.minres_iters) its)" : "")
            flush(stdout)
        end
        saved["$(l.label) | $objname"] = (; object = truth, recs)
        fname = replace("recon_$(l.label)_$(objname)", r"[^A-Za-z0-9_.-]+" => "_") * ".png"
        E._plot_reconstruction_comparison(truth, recs, joinpath(out_dir, fname);
            title = "$(l.label), $objname   (α = $(round(l.α, sigdigits = 3)), lens β = $(round(l.β, sigdigits = 3)), weak β = $β_weak)")
    end
    foreach(release_imager!, values(coarse))
end

df = DataFrame(rows)
CSV.write(joinpath(out_dir, "results.csv"), df)
CSV.write(joinpath(out_dir, "stages.csv"), DataFrame(stage_rows))
jldsave(joinpath(out_dir, "results.jld2"); rows, stage_rows, saved, lens_names, K, β_weak, c2f_nodes, β_factor,
        lenses = [(; l.label, l.α, l.β, l.PSF_scale, l.source) for l in lenses])

# summary: per lens and variant, means over the objects
open(joinpath(out_dir, "summary.txt"), "w") do io
    for out in (io, stdout)
        println(out, "\nDepth-recovery diagnostic   ", out_dir, "\nparams: ", params_file, "\nobjects: ", join(first.(objects), ", "),
                "\nweak β = ", β_weak, "   coarse-to-fine nodes ", c2f_nodes, "   β-continuation factor ", β_factor,
                "   total time ", round(t_all / 60, digits = 1), " min\n")
        println(out, "D_rec/E_n: data misfit at the result / at the truth (= the noise energy). T-fixed variants: > 1 means a truer")
        println(out, "depth map exists that the optimizer didn't reach. Joint variants: judge by L_z vs L_z flat (and L_T); the misfit")
        println(out, "can go below 1 by fitting noise. minres: adjoint solves converged / run (joint variants), mean minres iterations.\n")
        for l in lenses
            println(out, "== ", l.label, "   (α = ", round(l.α, sigdigits = 4), ", lens β = ", round(l.β, sigdigits = 4), ")")
            @printf(out, "  %-32s %8s %8s %8s %8s %8s %11s %8s %9s %8s %10s %8s\n", "variant", "L", "L_T", "L_z", "L_z flat", "corr_z",
                    "D_rec/E_n", "on-node", "|Δnode|", "its", "minres", "mr its")
            sub = df[df.lens .== l.label, :]
            for v in unique(sub.variant)
                s = sub[sub.variant .== v, :]
                conv = collect(skipmissing(s.minres_converged))
                mrs = isempty(conv) ? "-" : "$(count(conv)) / $(length(conv))"
                mri = isempty(conv) ? "-" : string(round(Int, mean(skipmissing(s.minres_iters))))
                @printf(out, "  %-32s %8.4f %8.4f %8.4f %8.4f %+8.2f %11.3f %8.2f %9.1f %8.0f %10s %8s\n", v, mean(s.L), mean(s.L_T), mean(s.L_z),
                        mean(s.L_z_flat), mean(s.corr_z), mean(s.D_rec_over_E_noise), mean(s.frac_on_node), mean(s.mean_abs_node_shift),
                        mean(s.iterations), mrs, mri)
            end
            println(out)
        end
    end
end
println("\n=== Done ===")
println("out_dir = ", out_dir)
