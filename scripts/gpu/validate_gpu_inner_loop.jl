using End2EndThermalImg
using CUDA
using LinearAlgebra
using Statistics
using Random
using Printf
const E = End2EndThermalImg

# Validates the single-GPU inner-loop implementation (src/gpu.jl) against the existing CPU code on
# identical inputs, and times both. Runs as ONE process on one GPU node (cluster_scripts/
# run_validate_gpu_inner_loop.sh): the CPU reference uses the serial (non-distributed) functions
# from forward.jl/backward.jl -- make_image_from_3D, Zygote through reconstruction_objective,
# build_hessian_operator -- which compute exactly what the distributed production path computes,
# just without the pmap sharding. (So the CPU timings below are single-node serial timings, not the
# 8-node production timings; those are in the time_outer_iteration.jl profiling log.)
#
# Checks, in order (each compares GPU vs CPU as a relative L2 difference):
#   1. image formation (noiseless image of the test object)
#   2. reconstruction objective value + (T, z) gradient, at two points
#   3. Hessian-vector product, at an object_opt with some T/z pixels pinned at their bounds
#      (exercises the active-variable compaction), plus a symmetry check
#   4. timings of 2 and 3 (CPU serial vs GPU)
#   5. the first few LD_LBFGS iterations of a reconstruction (objective trajectories), then a full
#      GPU reconstruction (and optionally a full CPU one)
#   6. the first few minres iterations of the adjoint solve, then a full GPU adjoint solve
#
# Env vars: E2E_PARAMS (parameter set, default scripts/params/production_1-2m.jl),
# E2E_GEOMS ("random" (default) or "uniform"), E2E_FULL_CPU_RECON ("1" to also run a full CPU
# reconstruction for comparison; default "0" -- slow).

CUDA.allowscalar(false)
println("CUDA functional: ", CUDA.functional())
CUDA.versioninfo()
println("threads = ", Threads.nthreads())

params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_1-2m.jl"))
println("params_file = ", params_file)
include(params_file)
geoms_type = get(ENV, "E2E_GEOMS", "random")
run_full_cpu_recon = get(ENV, "E2E_FULL_CPU_RECON", "0") == "1"

relerr(a, b) = norm(a .- b) / norm(b)
function report(label, a, b)
    e = relerr(a, b)
    @printf("  %-55s rel. diff = %.3e   (|ref| = %.3e)\n", label, e, norm(b))
    e
end

# --- CPU setup (serial, threaded), not timed ---
println("\n--- CPU setup ---")
freqs = E.get_freq_chebpoints(php)
weights = E.get_clenshaw_curtis_quadrature_weights(php)
PSF_zcoords = E.get_PSF_zcoords(imghp)
surrogates = E.load_surrogate_models(php)
plans_n2f, plans_PSF = E.get_fft_plans(php, imghp)
plan_PSF = plans_PSF[1]
@time n2f_kernels = E.get_n2f_kernels(freqs, plans_n2f, php, imghp)
@time incidents = E.get_incident_fields(freqs, PSF_zcoords, php)

geoms = if geoms_type == "uniform"
    E.initialize_geoms(php, "uniform")
else
    Random.seed!(2)
    rand(php.pillar_width_lb:eps():php.pillar_width_ub, php.num_unit_cells, php.num_unit_cells)
end
println("geoms_type = ", geoms_type, "  extrema = ", extrema(geoms))

@time fftPSFs_unit = E.get_fftPSFs(freqs, incidents, surrogates, geoms, n2f_kernels, plans_n2f, plans_PSF, php, imghp, 1.0)
object_reference = E.with_tuning_rng(php, imghp) do
    E.get_object(imghp)
end
PSF_scale = E.choose_PSF_scale(E.make_image_from_3D(object_reference, fftPSFs_unit, weights, plan_PSF, php, imghp), 1.0; target_mean = 1.0)
fftPSFs = [PSF_scale .* K for K in fftPSFs_unit]     # PSF/fftPSF/image are exactly linear in PSF_scale
println("PSF_scale = ", PSF_scale, "   nF x nZ = ", size(fftPSFs))
incidents = nothing; n2f_kernels = nothing; fftPSFs_unit = nothing; GC.gc()

test_object, test_noise = E.with_tuning_rng(php, imghp) do
    (E.get_object(imghp), E.generate_noise(imghp))
end
noisy_image = E.make_noisy_image_from_3D(test_object, fftPSFs, weights, test_noise, imghp.noise_type, plan_PSF, php, imghp)
# α/β as numbers: :tuned (baseline library) isn't resolved here, so timing/validation falls back to
# the previous production values
α = rechp.α_init isa Real ? rechp.α_init : 1e-7
β = rechp.β_init isa Real ? rechp.β_init : 1e-12
(rechp.α_init isa Real && rechp.β_init isa Real) || println("α_init/β_init = :tuned -- using α = $α, β = $β")
Tb, zm = rechp.T_background, rechp.z_middle
println("α = $α  β = $β")

# --- GPU setup ---
println("\n--- GPU setup ---")
@time gim = E.gpu_imager(fftPSFs, weights, freqs, php, imghp)
noisy_gpu = CuArray(noisy_image)

# --- 1. image formation ---
println("\n=== 1. image formation ===")
img_cpu = E.make_image_from_3D(test_object, fftPSFs, weights, plan_PSF, php, imghp)
img_gpu = E.gpu_make_image(gim, test_object)
report("noiseless image", img_gpu, img_cpu)
report("noisy image", E.gpu_make_noisy_image(gim, test_object, test_noise, imghp.noise_type), noisy_image)

# --- 2. objective + gradient ---
println("\n=== 2. objective value + gradient ===")
cpu_obj(x) = E.reconstruction_objective(x, noisy_image, fftPSFs, weights, plan_PSF, α, β, Tb, zm, php, imghp)
n = imghp.objN^2
x_init = E.flatten_object(E.initialize_object(imghp, rechp))
Random.seed!(7)
x_pert = let
    T = test_object.Tmap .+ 5 .* randn(size(test_object.Tmap))
    z = clamp.(test_object.zmap .+ 0.3 * imghp.PSF_Δz .* randn(size(test_object.zmap)), imghp.PSF_zlb, imghp.PSF_zub)
    [vec(T); vec(z)]
end
for (label, x) in (("initial guess (uniform_offset)", x_init), ("perturbed true object", x_pert))
    println(" at $label:")
    r_cpu = E.Zygote.withgradient(cpu_obj, x)
    v_gpu, g_gpu = E.gpu_objective_and_gradient(gim, x, noisy_gpu, α, β, Tb, zm)
    report("objective value", [v_gpu], [r_cpu.val])
    report("gradient, T block", g_gpu[1:n], r_cpu.grad[1][1:n])
    report("gradient, z block", g_gpu[n+1:end], r_cpu.grad[1][n+1:end])
end

# --- 3. Hessian-vector product ---
println("\n=== 3. Hessian-vector product ===")
object_opt = let
    T = copy(reshape(x_pert[1:n], imghp.objN, imghp.objN))
    z = copy(reshape(x_pert[n+1:end], imghp.objN, imghp.objN))
    T[1:3] .= E.T_LOWER_BOUND          # a few pinned (active) pixels of each kind
    z[4:6] .= imghp.PSF_zlb
    z[7:8] .= imghp.PSF_zub
    (; Tmap = T, zmap = z)
end
idx = E.get_free_and_active_indices(object_opt, imghp)
println("  active T = $(length(idx.active_T)), active z = $(length(idx.active_z))")
@time A_cpu = E.build_hessian_operator(test_object, object_opt, fftPSFs, freqs, weights, plans_PSF, test_noise, imghp.noise_type, α, β, php, imghp)
@time A_gpu = E.gpu_build_hessian_operator(gim, test_object, object_opt, test_noise, imghp.noise_type, α, β, php, imghp)
N = size(A_cpu, 1)
Random.seed!(11)
for trial in 1:3
    v = randn(N)
    report("Hv (random v #$trial)", A_gpu * v, A_cpu * v)
end
u, v = randn(N), randn(N)
@printf("  symmetry: |<u,Hv> - <Hu,v>| / |<u,Hv>| = %.3e (GPU), %.3e (CPU)\n",
        abs(dot(u, A_gpu * v) - dot(A_gpu * u, v)) / abs(dot(u, A_gpu * v)),
        abs(dot(u, A_cpu * v) - dot(A_cpu * u, v)) / abs(dot(u, A_cpu * v)))

# --- 4. timings ---
println("\n=== 4. timings (after warm-up) ===")
function time_avg(f, n)
    f()                                     # warm-up
    t = @elapsed for _ in 1:n
        f()
    end
    t / n
end
t_cpu_grad = time_avg(() -> E.Zygote.withgradient(cpu_obj, x_pert), 3)
t_gpu_grad = time_avg(() -> (E.gpu_objective_and_gradient(gim, x_pert, noisy_gpu, α, β, Tb, zm); CUDA.synchronize()), 50)
vN = randn(N); Hv = similar(vN)
t_cpu_hvp = time_avg(() -> mul!(Hv, A_cpu, vN), 3)
t_gpu_hvp = time_avg(() -> (mul!(Hv, A_gpu, vN); CUDA.synchronize()), 50)
@printf("  objective+gradient : CPU serial %.4f s   GPU %.5f s   speedup %.1fx\n", t_cpu_grad, t_gpu_grad, t_cpu_grad / t_gpu_grad)
@printf("  Hessian-vector prod: CPU serial %.4f s   GPU %.5f s   speedup %.1fx\n", t_cpu_hvp, t_gpu_hvp, t_cpu_hvp / t_gpu_hvp)
println("  (production 8-node CPU, from time_outer_iteration.jl: ~0.7 s per objective+gradient, ~0.5 s per Hessian-vector product, at freq_order = 40)")

# --- 5. reconstruction ---
println("\n=== 5. reconstruction ===")
with_maxeval(rechp, maxeval) = ReconstructionHyperParams(
    object_init_type = rechp.object_init_type, T_background = rechp.T_background, z_middle_μm = rechp.z_middle_μm,
    algorithm = rechp.algorithm, α_init = rechp.α_init, β_init = rechp.β_init, maxeval = maxeval,
    xtol_rel = rechp.xtol_rel, ftol_rel = rechp.ftol_rel, ftol_abs = rechp.ftol_abs, php = php)

# CPU reference reconstruction: reconstruct_Tmap_and_zmap_distributed's exact NLopt setup
# (objective_scale = :auto, T/z rescaling, bounds), but with the serial Zygote objective instead of
# the distributed one -- reconstruct_Tmap_and_zmap (forward.jl) predates objective_scale, so it isn't
# a like-for-like reference.
function cpu_reconstruct(noisy_image, α, β, rechp_used)
    T_background, z_middle = rechp_used.T_background, rechp_used.z_middle
    history = Float64[]
    x0 = E.flatten_object(E.initialize_object(imghp, rechp_used))
    obj(x) = E.reconstruction_objective(x, noisy_image, fftPSFs, weights, plan_PSF, α, β, T_background, z_middle, php, imghp)
    f0 = obj(x0)
    scale = 10 / f0
    scale_vec = [fill(T_background, n); fill(abs(z_middle), n)]
    function f(xs, grad)
        r = E.Zygote.withgradient(obj, xs .* scale_vec)
        grad .= scale .* r.grad[1] .* scale_vec
        push!(history, r.val)
        scale * r.val
    end
    opt = E.Opt(rechp_used.algorithm, 2n)
    E.lower_bounds!(opt, [fill(E.T_LOWER_BOUND, n); fill(imghp.PSF_zlb, n)] ./ scale_vec)
    E.upper_bounds!(opt, [fill(Inf, n); fill(imghp.PSF_zub, n)] ./ scale_vec)
    E.min_objective!(opt, f)
    E.xtol_rel!(opt, rechp_used.xtol_rel); E.ftol_rel!(opt, rechp_used.ftol_rel); E.ftol_abs!(opt, rechp_used.ftol_abs)
    E.maxeval!(opt, rechp_used.maxeval)
    (fopt, xopt, ret) = E.NLopt.optimize!(opt, x0 ./ scale_vec)
    (; object_opt = E.unflatten_object(xopt .* scale_vec), return_value = ret, objective_history = history)
end

n_traj = 30
rechp_short = with_maxeval(rechp, n_traj)
jhp_short = JobHyperParams(php = php, imghp = imghp, opthp = opthp, rechp = rechp_short)
t_cpu_short = @elapsed r_cpu_short = cpu_reconstruct(noisy_image, α, β, rechp_short)
t_gpu_short = @elapsed r_gpu_short = E.gpu_reconstruct_Tmap_and_zmap(gim, noisy_image, α, β, jhp_short; objective_scale = :auto)
println(" first $n_traj LD_LBFGS evaluations (objective trajectories):")
for k in (1, 2, 5, 10, 20, n_traj)
    k <= min(length(r_cpu_short.objective_history), length(r_gpu_short.objective_history)) || continue
    @printf("   eval %3d: CPU %.10e   GPU %.10e   rel. diff %.2e\n", k, r_cpu_short.objective_history[k],
            r_gpu_short.objective_history[k], abs(r_gpu_short.objective_history[k] - r_cpu_short.objective_history[k]) / abs(r_cpu_short.objective_history[k]))
end
report("object after $n_traj evals, Tmap", r_gpu_short.object_opt.Tmap, r_cpu_short.object_opt.Tmap)
report("object after $n_traj evals, zmap", r_gpu_short.object_opt.zmap, r_cpu_short.object_opt.zmap)
@printf("  wall-clock for %d evals: CPU serial %.1f s, GPU %.2f s\n", n_traj, t_cpu_short, t_gpu_short)

println("\n full GPU reconstruction (maxeval = $(rechp.maxeval), xtol_rel = $(rechp.xtol_rel)):")
t_gpu_full = @elapsed r_gpu_full = E.gpu_reconstruct_Tmap_and_zmap(gim, noisy_image, α, β, jhp; objective_scale = :auto)
L_gpu = E.L_reconstruction_error(test_object, r_gpu_full.object_opt)
@printf("  GPU: %s after %d evals, L = %.6f, %.1f s (%.4f s/eval)\n", r_gpu_full.return_value,
        length(r_gpu_full.objective_history), L_gpu, t_gpu_full, t_gpu_full / length(r_gpu_full.objective_history))
if run_full_cpu_recon
    t_cpu_full = @elapsed r_cpu_full = cpu_reconstruct(noisy_image, α, β, rechp)
    L_cpu = E.L_reconstruction_error(test_object, r_cpu_full.object_opt)
    @printf("  CPU: %s after %d evals, L = %.6f, %.1f s\n", r_cpu_full.return_value, length(r_cpu_full.objective_history), L_cpu, t_cpu_full)
end

# --- 6. adjoint solve ---
println("\n=== 6. adjoint (minres) solve ===")
object_opt_rec = r_gpu_full.object_opt
idx_rec = E.get_free_and_active_indices(object_opt_rec, imghp)
b = [vec(2 .* (test_object.Tmap .- object_opt_rec.Tmap) ./ sum(abs2, test_object.Tmap))[idx_rec.free_T];
     vec(2 .* (test_object.zmap .- object_opt_rec.zmap) ./ sum(abs2, test_object.zmap))[idx_rec.free_z]]
A_cpu_rec = E.build_hessian_operator(test_object, object_opt_rec, fftPSFs, freqs, weights, plans_PSF, test_noise, imghp.noise_type, α, β, php, imghp)
A_gpu_rec = E.gpu_build_hessian_operator(gim, test_object, object_opt_rec, test_noise, imghp.noise_type, α, β, php, imghp)
k_iters = 20
Λ_cpu_k, _ = E.IterativeSolvers.minres!(zeros(length(b)), A_cpu_rec, b; maxiter = k_iters, log = true)
Λ_gpu_k, _ = E.IterativeSolvers.minres!(zeros(length(b)), A_gpu_rec, b; maxiter = k_iters, log = true)
report("Λ after $k_iters minres iterations", Λ_gpu_k, Λ_cpu_k)
t_gpu_minres = @elapsed (Λ_gpu, hist_gpu) = E.IterativeSolvers.minres!(zeros(length(b)), A_gpu_rec, b; log = true)
println("  full GPU minres: ", hist_gpu, @sprintf(" in %.1f s", t_gpu_minres))
println("  (production 8-node CPU, from time_outer_iteration.jl: ~1050 s for the full 2048-iteration solve, at freq_order = 40)")

println("\n=== Done ===")
