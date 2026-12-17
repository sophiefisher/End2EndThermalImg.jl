using End2EndThermalImg
using CUDA
using FFTW
using JLD2
using Logging
using Random
using Statistics
const E = End2EndThermalImg

# Where does the α/β tuning's run-to-run variation come from? Two re-checks of the 10-30 cm
# monochromatic lens's tuning, on healthy GPUs, disagreed with the original and with each other by
# ~0.5% (up to 11-18%) at 71 of 72 (α, β) points, while the most strongly regularized point agreed to
# 2e-10. So something upstream differs at the rounding level and weakly regularized reconstructions
# amplify it. This script runs the tuning's scoring path stage by stage and saves each stage's
# results; cluster_scripts/run_diagnose_tuning_determinism_gpu.sh runs it in several fresh processes
# on one GPU, then scripts/gpu/compare_determinism_runs.jl reports the first stage at which they
# differ:
#   1  n2f kernels (CPU) -- per-frequency checksums + a strided sample. Job 6523912 found the
#      variation started here: the kernels were then made with FFTW.MEASURE plans (timed, all FFTW
#      threads) and differed by ~1e-15 between processes. gpu_setup now uses gpu_n2f_kernels
#      (single-threaded FFTW.ESTIMATE, wisdom forgotten), which should be bitwise identical.
#   1b in-process: a few kernels recomputed with gpu_n2f_kernels (should be bitwise identical to the
#      setup's), then with a fresh MEASURE plan after FFTW.forget_wisdom() and with ESTIMATE plans
#   2  the lens's PSFs on the GPU (per-pair checksums + sample); repeated in-process
#   3  the tuning draws' noisy images (full)
#   4  reconstruction objective + gradient at the starting object, each point, draw 1 (full);
#      repeated in-process
#   5  reconstructions (as score_αβ) at each point, every draw: per-draw L, the full objective
#      history (the first evaluation at which two runs differ) and the result (full); the first
#      point/draw repeated in-process
#   6  GPU-only: seeded random PSFs at a fixed scale (mean(P1) rounded to 2 significant digits, so
#      the same in every process) loaded as the kernels, the tuning draws imaged through them, then
#      stage 4 and one reconstruction on those images -- every input is identical across processes,
#      so differences here are the GPU arithmetic itself
#
# Env vars:
#   E2E_PARAMS    parameter-set file (default scripts/params/production_10-30cm.jl)
#   E2E_LABEL     label of this process's output file (default "run")
#   E2E_OUT       output folder (default determinism_diagnostics)
#   E2E_REPEAT    "1": the in-process repeats (stages 2, 4, 5)
#   E2E_POINTS    ";"-separated α,β pairs, "tuned" = the lens's tuned α/β
#                 (default "1e-10,1e-13;tuned;1.0,1e-3": the least reproducible point of the
#                 re-checks, the tuned point, the reproducible one)
#   E2E_ZCHUNK    PSF depths per batched n2f FFT (default 9)
#   E2E_DEVICE    "cpu": device = Array (small local tests); also lets the library design a missing lens

global_logger(ConsoleLogger(stdout))
CUDA.allowscalar(false)
label = get(ENV, "E2E_LABEL", "run")
println("[$label] CUDA functional = ", CUDA.functional(), "   device = ", CUDA.functional() ? CUDA.name(CUDA.device()) : "none",
        "   host = ", gethostname(), "   threads = ", Threads.nthreads(), "   FFTW threads = ", FFTW.get_num_threads())
params_file = abspath(get(ENV, "E2E_PARAMS", "scripts/params/production_10-30cm.jl"))
include(params_file)
tunehp = @isdefined(tunehp) ? tunehp : TuneHyperParams()
device = get(ENV, "E2E_DEVICE", "gpu") == "cpu" ? Array : CuArray
zchunk = parse(Int, get(ENV, "E2E_ZCHUNK", "9"))
repeat_inprocess = get(ENV, "E2E_REPEAT", "0") == "1"
outdir = get(ENV, "E2E_OUT", "determinism_diagnostics"); mkpath(outdir)
outfile = joinpath(outdir, "$(label).jld2")

# exact checksum of an array's bytes (FNV-1a), and a fixed strided sample to size any differences
checksum(A) = E._fnv1a64_bytes(reinterpret(UInt8, vec(collect(A))))
sample(A; n = 20000) = (v = vec(collect(A)); v[1:max(1, length(v) ÷ n):end])
reldiff(a, b) = (d = maximum(abs, a .- b); d == 0 ? 0.0 : d / max(maximum(abs, b), floatmin()))
rec = Dict{String, Any}("label" => label, "host" => gethostname(), "threads" => Threads.nthreads(),
                        "device" => CUDA.functional() ? CUDA.name(CUDA.device()) : "none")
save() = jldsave(outfile; rec)
t_start = time()
stamp(s) = (println("[$label] ", s, "   (", round(time() - t_start, digits = 1), " s)"); flush(stdout))

# --- setup, lens, tuning (as recheck_tuning_gpu.jl) ---
g = E.gpu_setup(php, imghp; zchunk, device)
setup = E.baseline_setup(g, php, imghp, rechp)
lens_dir_before = readdir(setup.dir)
lens = E.library_lens(setup, MonochromaticLens(), g, php, imghp; device)
device === CuArray && readdir(setup.dir) != lens_dir_before && error("the library had no monochromatic lens for this setup")
tdir = joinpath(lens.dir, E.tune_folder_name(tunehp))
tuning = E._complete(tdir) ? E._load_tuning(tdir) : nothing
points = map(split(get(ENV, "E2E_POINTS", "1e-10,1e-13;tuned;1.0,1e-3"), ';'; keepempty = false)) do p
    p == "tuned" ? (tuning === nothing ? nothing : (tuning.α, tuning.β)) : Tuple(parse.(Float64, split(p, ',')))
end
points = filter(!isnothing, points)
rec["points"] = points; rec["lens_dir"] = lens.dir; rec["PSF_scale"] = setup.PSF_scale
rec["geoms_checksum"] = checksum(lens.geoms)
stamp("setup done; points = $points")

# --- 1: n2f kernels ---
nF = g.pm.nF
K1 = [Array(view(g.pm.Kn2f, :, :, iF)) for iF in 1:nF]
rec["n2f_checksum"] = checksum.(K1)
rec["n2f_sample"] = sample.(K1)
stamp("1 n2f kernels: $(nF) x $(size(K1[1]))")

# --- 1b: kernels replanned in-process ---
freqs = E.get_freq_chebpoints(php)
n2f_size = E.get_n2f_size(php, imghp)
fs = unique([1, cld(nF, 2), nF])
replans = Dict{String, Vector{Float64}}()
Kdet = E.gpu_n2f_kernels(freqs[fs], php, imghp)
replans["gpu_n2f_kernels (setup's method)"] = [reldiff(Kdet[i], K1[iF]) for (i, iF) in enumerate(fs)]
rec["replan_det_identical"] = all(Kdet[i] == K1[iF] for (i, iF) in enumerate(fs))
stamp("1b kernels recomputed with gpu_n2f_kernels: bitwise identical to the setup's = $(rec["replan_det_identical"])")
Kdet = nothing
for (name, mk) in (
        "MEASURE, wisdom forgotten" => () -> (FFTW.forget_wisdom(); plan_fft(zeros(ComplexF64, n2f_size, n2f_size); flags = FFTW.MEASURE)),
        "ESTIMATE" => () -> plan_fft(zeros(ComplexF64, n2f_size, n2f_size); flags = FFTW.ESTIMATE),
        "ESTIMATE, 1 FFTW thread" => () -> (nt = FFTW.get_num_threads(); FFTW.set_num_threads(1);
                                            p = plan_fft(zeros(ComplexF64, n2f_size, n2f_size); flags = FFTW.ESTIMATE);
                                            FFTW.set_num_threads(nt); p))
    plan = mk()
    replans[name] = [reldiff(E.get_n2f_kernel(freqs[iF], plan, php, imghp), K1[iF]) for iF in fs]
    stamp("1b kernels with a $name plan vs the setup's (frequencies $fs): max rel. diff = $(replans[name])")
end
rec["replans"] = replans
K1 = nothing; GC.gc()

# --- 2: PSFs ---
E.gpu_set_PSF_scale!(g.pm, setup.PSF_scale)
psfs() = (E.gpu_compute_fftPSFs!(g.pm, g.gim, lens.geoms); Array(E.gpu_PSFs(g.pm)))
P1 = psfs()
rec["psf_checksum"] = [checksum(view(P1, :, :, k)) for k in axes(P1, 3)]
rec["psf_sample"] = sample(P1; n = 200000)
if repeat_inprocess
    P2 = psfs()
    rec["psf_repeat_reldiff"] = reldiff(P2, P1)
    stamp("2 PSFs, in-process repeat: bitwise identical = $(P2 == P1), max rel. diff = $(rec["psf_repeat_reldiff"])")
    P2 = nothing
end
stamp("2 PSFs: $(size(P1))")
save()

# --- 3: noisy images ---
draws = E.tuning_set(imghp, tunehp)
noisy = [E.gpu_make_noisy_image(g.gim, o, n, imghp.noise_type) for (o, n) in draws]
rec["noisy"] = noisy
stamp("3 noisy images: $(length(noisy))")

# --- 4 / 5: objective + gradient at the start, reconstructions ---
function objgrad(α, β, y)
    x0 = E.flatten_object(E.initialize_object(imghp, rechp))
    E.gpu_objective_and_gradient(g.gim, x0, device(y), α, β, rechp.T_background, rechp.z_middle)
end
function stage45!(rec, prefix, y)
    for (ip, (α, β)) in enumerate(points)
        v, gr = objgrad(α, β, y)
        rec["$(prefix)objgrad_$ip"] = (; v, gr)
        if repeat_inprocess && prefix == ""
            v2, gr2 = objgrad(α, β, y)
            rec["objgrad_repeat_$ip"] = (; same = v2 == v && gr2 == gr, dv = abs(v2 - v) / abs(v), dg = reldiff(gr2, gr))
            stamp("4 point $ip objective/gradient, in-process repeat: $(rec["objgrad_repeat_$ip"])")
        end
    end
end
stage45!(rec, "", noisy[1])
stamp("4 objective/gradient at the starting object done")
for (ip, (α, β)) in enumerate(points)
    s = E.score_αβ(g.gim, draws, noisy, α, β, jhp)
    rec["recon_$ip"] = (; s.L, s.mean_L, s.iters, s.return_values,
                        histories = [r.objective_history for r in s.results],
                        Tmaps = [r.object_opt.Tmap for r in s.results], zmaps = [r.object_opt.zmap for r in s.results])
    stamp("5 point $ip (α = $α, β = $β): mean L = $(s.mean_L), L = $(round.(s.L, sigdigits = 6)), iterations = $(s.iters)")
    if repeat_inprocess && ip == 1
        r2 = E.gpu_reconstruct_Tmap_and_zmap(g.gim, noisy[1], α, β, jhp; objective_scale = :auto)
        h1, h2 = s.results[1].objective_history, r2.objective_history
        k = findfirst(i -> i > min(length(h1), length(h2)) || h1[i] != h2[i], 1:max(length(h1), length(h2)))
        rec["recon_repeat"] = (; same = h1 == h2 && r2.object_opt.Tmap == s.results[1].object_opt.Tmap, first_diff_eval = k,
                               L_repeat = sum(E._L_parts(draws[1][1], r2.object_opt)))
        stamp("5 point 1 draw 1, in-process repeat: $(rec["recon_repeat"])   (L first = $(s.L[1]))")
    end
    save()
end

# --- 6: GPU-only, identical seeded random PSFs and the images they make ---
gim = g.gim
syn_scale = round(mean(P1), sigdigits = 2)   # realistic magnitude, identical in every process
rec["syn_scale"] = syn_scale
Psyn = rand(Xoshiro(7), size(P1)...) .* (2 * syn_scale)
copyto!(gim.padbuf, ComplexF64.(Psyn))
gim.plan_batch_fwd * gim.padbuf
copyto!(gim.fftK, gim.padbuf)
rec["syn_fftK_checksum"] = checksum(gim.fftK)
noisy_syn = [E.gpu_make_noisy_image(gim, o, n, imghp.noise_type) for (o, n) in draws[1:1]]
rec["syn_noisy_checksum"] = checksum(noisy_syn[1])
stage45!(rec, "syn_", noisy_syn[1])
α1, β1 = points[1]
r = E.gpu_reconstruct_Tmap_and_zmap(gim, noisy_syn[1], α1, β1, jhp; objective_scale = :auto)
rec["syn_recon"] = (; history = r.objective_history, Tmap = r.object_opt.Tmap, zmap = r.object_opt.zmap)
stamp("6 GPU-only (seeded random PSFs): objective/gradient + 1 reconstruction ($(length(r.objective_history)) evaluations)")
save()
println("[$label] saved ", outfile)
