using JLD2
using Printf

# Compares the per-process outputs of scripts/gpu/diagnose_tuning_determinism.jl (one .jld2 per
# process, in the folder given as the first argument, default determinism_diagnostics) against the
# first one (by file name) and prints, stage by stage, whether they are bitwise identical and how
# large any difference is -- the first stage that differs is where the run-to-run variation starts.
#   julia --project=. scripts/gpu/compare_determinism_runs.jl determinism_diagnostics/<job>

dir = isempty(ARGS) ? "determinism_diagnostics" : ARGS[1]
files = sort(filter(f -> endswith(f, ".jld2"), readdir(dir)))
recs = [JLD2.load(joinpath(dir, f), "rec") for f in files]
ref = recs[1]
reldiff(a, b) = (d = maximum(abs, a .- b); d == 0 ? 0.0 : d / max(maximum(abs, b), floatmin()))
fmt(x) = x == 0 ? "0 (bitwise identical)" : @sprintf("%.3g", x)

println("reference: ", ref["label"], " (host ", ref["host"], ", ", ref["device"], ", threads ", ref["threads"], ")")
for r in recs
    println("  ", r["label"], ": host ", r["host"], ", threads ", r["threads"])
end
for r in recs
    haskey(r, "replans") || continue
    println("\n[", r["label"], "] 1b in-process: kernels recomputed with another plan vs the setup's (max rel. diff, a few frequencies)")
    for (k, v) in r["replans"]; println("    ", rpad(k, 28), fmt.(v)); end
    haskey(r, "psf_repeat_reldiff") && println("    2 PSFs recomputed in-process: ", fmt(r["psf_repeat_reldiff"]))
    for k in sort(filter(k -> startswith(k, "objgrad_repeat_"), collect(keys(r))))
        println("    4 ", k, ": ", r[k])
    end
    haskey(r, "recon_repeat") && println("    5 reconstruction repeated in-process: ", r["recon_repeat"])
end
for r in recs[2:end]
    println("\n===== ", r["label"], " vs ", ref["label"], " =====")
    println("geoms identical: ", r["geoms_checksum"] == ref["geoms_checksum"], "   PSF_scale identical: ", r["PSF_scale"] == ref["PSF_scale"])
    same = r["n2f_checksum"] .== ref["n2f_checksum"]
    println("1 n2f kernels: ", count(same), "/", length(same), " frequencies bitwise identical;  sample max rel. diff = ",
            fmt(maximum(reldiff(a, b) for (a, b) in zip(r["n2f_sample"], ref["n2f_sample"]))))
    same = r["psf_checksum"] .== ref["psf_checksum"]
    println("2 PSFs: ", count(same), "/", length(same), " (freq, z) pairs bitwise identical;  sample max rel. diff = ",
            fmt(reldiff(r["psf_sample"], ref["psf_sample"])))
    println("3 noisy images: max rel. diff = ", fmt(maximum(reldiff(a, b) for (a, b) in zip(r["noisy"], ref["noisy"]))))
    for pre in ("", "syn_")
        pre == "syn_" && println("6 GPU-only (seeded random PSFs", haskey(ref, "syn_scale") ? " at scale $(ref["syn_scale"])" : "",
                                 "; scale identical: ", get(r, "syn_scale", NaN) == get(ref, "syn_scale", NaN),
                                 ", fftK identical: ", r["syn_fftK_checksum"] == ref["syn_fftK_checksum"],
                                 haskey(ref, "syn_noisy_checksum") ? ", noisy image identical: $(r["syn_noisy_checksum"] == ref["syn_noisy_checksum"])" : "", ")")
        for ip in eachindex(ref["points"])
            k = "$(pre)objgrad_$ip"; haskey(r, k) || continue
            a, b = r[k], ref[k]
            println("  4 point $ip ", ref["points"][ip], ": objective ", fmt(abs(a.v - b.v) / abs(b.v)), ", gradient ", fmt(reldiff(a.gr, b.gr)))
        end
    end
    for ip in eachindex(ref["points"])
        k = "recon_$ip"; haskey(r, k) || continue
        a, b = r[k], ref[k]
        firsts = map(zip(a.histories, b.histories)) do (h1, h2)
            findfirst(i -> i > min(length(h1), length(h2)) || h1[i] != h2[i], 1:max(length(h1), length(h2)))
        end
        println("5 point $ip ", ref["points"][ip], ": mean L ", a.mean_L, " vs ", b.mean_L, " (rel. ", fmt(abs(a.mean_L - b.mean_L) / b.mean_L), ")")
        println("    per draw: first differing evaluation = ", firsts, "   of ", length.(b.histories), " evaluations;  L rel. diff = ",
                [@sprintf("%.2g", abs(x - y) / y) for (x, y) in zip(a.L, b.L)])
    end
    if haskey(r, "syn_recon")
        h1, h2 = r["syn_recon"].history, ref["syn_recon"].history
        k = findfirst(i -> i > min(length(h1), length(h2)) || h1[i] != h2[i], 1:max(length(h1), length(h2)))
        println("6 GPU-only reconstruction: first differing evaluation = ", k, " of ", length(h2), ";  Tmap rel. diff = ",
                fmt(reldiff(r["syn_recon"].Tmap, ref["syn_recon"].Tmap)))
    end
end
