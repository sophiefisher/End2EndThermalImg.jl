using End2EndThermalImg
using CUDA
using Printf
using Random
const E = End2EndThermalImg

# Narrows down the corrupted achromatic gradients on the GPU (job 6492364) now that every step of the
# adjoint matches the CPU on its own (check_adjoint_steps_gpu.jl, job 6492636). Production-size
# achromatic model (all frequencies, centre depth), random lens; four variants against a CPU
# reference, repeated:
#   A. gpu_achromatic_centers as is (forward + one-hot ΔPSF + gpu_Δgeoms_per_freq)
#   B. the same 41-frequency loop (gpu_Δgeoms_per_freq) with a random ΔPSF instead of one-hot
#   C. one-hot ΔPSF, our own per-frequency loop with a device synchronize after each frequency
#   D. one-hot ΔPSF through the summed adjoint gpu_Δgeoms_from_ΔPSF (as training uses)
#
# Env vars:
#   E2E_PARAMS   parameter-set file (default scripts/params/production_1-2m.jl); its php/imghp as is
#   E2E_REPEATS  repeats of every variant (default 3)

CUDA.functional() && CUDA.allowscalar(false)
println("CUDA functional = ", CUDA.functional(), CUDA.functional() ? "   device = $(CUDA.name(CUDA.device()))" : "",
        "   threads = ", Threads.nthreads())
include(abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_1-2m.jl")))
repeats = parse(Int, get(ENV, "E2E_REPEATS", "3"))
gpu = CUDA.functional() ? CuArray : Array
sync() = CUDA.functional() && CUDA.synchronize()

m_g = E.gpu_achromatic_lens_model(php, imghp; device = gpu)
m_c = E.gpu_achromatic_lens_model(php, imghp; device = Array)
pm_g, pm_c = m_g.pm, m_c.pm
N, nF = pm_c.Nuc, pm_c.nF
for pm in (pm_g, pm_c); E.gpu_set_PSF_scale!(pm, 1.0); end
v0, _ = E.gpu_achromatic_centers(pm_c, E.initialize_geoms(php, "uniform"); gradient = false)
for pm in (pm_g, pm_c); E.gpu_set_PSF_scale!(pm, 1 / minimum(v0)); end
Random.seed!(1)
lb, ub = php.pillar_width_lb, php.pillar_width_ub
geoms = lb .+ (ub - lb) .* (0.25 .+ 0.5 .* rand(N, N))

reldiff(A, B) = maximum(abs, A .- B) / max(maximum(abs, B), eps())
c = cld(pm_c.psfN, 2)
function onehot(pm)
    PSF = E.gpu_PSFs(pm)
    Δ = similar(PSF); fill!(Δ, 0)
    view(Δ, c:c, c:c, :) .= 1.0
    Δ
end
ΔPSF_rand_host = randn(pm_c.psfN, pm_c.psfN, nF)

# CPU references
t = @elapsed begin
    _, G1_c = E.gpu_achromatic_centers(pm_c, geoms; gradient = true)                       # one-hot, per frequency
    E.gpu_far_fields!(pm_c, geoms)
    Gr_c = E.gpu_Δgeoms_per_freq(pm_c, ΔPSF_rand_host)                                      # random, per frequency
end
G1sum_c = dropdims(sum(G1_c; dims = 3); dims = 3)
@printf("CPU references: %.0f s\n", t)

variants = [
    "A. gpu_achromatic_centers (one-hot, per frequency)" => (() -> E.gpu_achromatic_centers(pm_g, geoms; gradient = true)[2], G1_c),
    "B. gpu_Δgeoms_per_freq, random ΔPSF" => (() -> (E.gpu_far_fields!(pm_g, geoms);
                                                    E.gpu_Δgeoms_per_freq(pm_g, E._to_device(pm_g, ΔPSF_rand_host))), Gr_c),
    "C. one-hot, own loop, synchronize per frequency" => (() -> begin
            E.gpu_far_fields!(pm_g, geoms)
            Δ = onehot(pm_g)
            zc = E._to_device(pm_g, reshape(pm_g.zc, 1, 1, pm_g.nZ))
            out = Array{Float64}(undef, N, N, nF)
            Δg = similar(pm_g.x0)
            for iF in 1:nF
                fill!(Δg, 0)
                E._add_Δgeoms_freq!(Δg, pm_g, Δ, iF, zc)
                sync()
                out[:, :, iF] .= Array(Δg)
            end
            out
        end, G1_c),
    "D. one-hot, summed (gpu_Δgeoms_from_ΔPSF)" => (() -> (E.gpu_far_fields!(pm_g, geoms);
                                                          E.gpu_Δgeoms_from_ΔPSF(pm_g, onehot(pm_g))), G1sum_c),
]
bad = Dict(name => 0 for (name, _) in variants)
for r in 1:repeats, (name, (f, ref)) in variants
    t = @elapsed G = f()
    d = reldiff(G, ref)
    nonfinite = count(!isfinite, G)
    ok = d < 1e-9 && nonfinite == 0
    ok || (bad[name] += 1)
    @printf("repeat %d  %-52s %5.1f s: rel. diff vs CPU %.3g, #nonfinite %d, max|G| %.4g %s\n",
            r, name, t, d, nonfinite, maximum(abs, G), ok ? "OK" : "BAD")
    flush(stdout)
end
println("\nSUMMARY (bad repeats out of $repeats):")
for (name, _) in variants
    println("  ", rpad(name, 52), bad[name])
end
