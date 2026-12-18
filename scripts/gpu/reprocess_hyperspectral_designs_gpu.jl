# Rebuilds the newer hyperspectral design outputs (summary.txt, training/test loss plot, training and
# test reconstructions with % errors, numbers 1-16 figures) for finished design runs, from their
# results.jld2, into <run_folder>/reprocessed/. The run folders' own files are not changed.
# Only the start and end of the test-loss curve exist for these runs (they predate test_every).
#   E2E_RUN_FOLDERS   comma-separated run folders (inversedesign/hyperspectral_lens_...)
#   E2E_DEVICE        gpu (default) or cpu
using End2EndThermalImg, JLD2, LinearAlgebra
const USE_GPU = get(ENV, "E2E_DEVICE", "gpu") != "cpu"
USE_GPU && @eval using CUDA
const DEVICE = USE_GPU ? @eval(CuArray) : Array
const E = End2EndThermalImg

for run_folder in split(ENV["E2E_RUN_FOLDERS"], ",")
    println("\n=== ", run_folder)
    r = JLD2.load(joinpath(run_folder, "results.jld2"))
    ds, php, imghp, PSF_scale = r["design_settings"], r["php"], r["imghp"], r["PSF_scale"]
    spec = HyperspectralLens(; ds.n_freqs, ds.n_depths, ds.α, ds.optimize_α, ds.α_decades, ds.noise_scale, ds.ntrain,
                             ds.seed, blur_px = get(ds, :blur_px, 0.0), ds.maxeval, ds.xtol_rel, ds.cg_reltol, ds.cg_maxiter)
    @assert E.hyperspectral_design_settings(spec, E.hyperspectral_channels(php, imghp, spec.n_freqs, spec.n_depths), PSF_scale) == ds
    out = mkpath(joinpath(run_folder, "reprocessed"))
    model = E.hyperspectral_model(php, imghp, spec.n_freqs, spec.n_depths, PSF_scale; device = DEVICE)
    ch = model.ch
    nC = spec.n_freqs * spec.n_depths
    ntest = r["ntest"]
    to_device(A) = copyto!(similar(model.gim.padbuf, Float64, size(A)), A)
    train = E.hyperspectral_training_set(imghp.objN, imghp.imgN, nC, spec.ntrain; seed = spec.seed, spec.blur_px)
    test = E.hyperspectral_training_set(imghp.objN, imghp.imgN, nC, ntest; seed = spec.seed + 1000, spec.blur_px)
    cg = (; cg_reltol = spec.cg_reltol, cg_maxiter = spec.cg_maxiter)
    noise = (; noise_scale = spec.noise_scale)
    Nuc = php.num_unit_cells
    geoms_init = E.initialize_geoms(php, "uniform")
    geoms_opt = reshape(r["geoms_opt_flat"], Nuc, Nuc)
    α_opt = r["α_opt"]
    loss_history = r["loss_history"]
    best_eval = argmin(loss_history)

    # check: the regenerated objects and noise reproduce the saved losses
    U, ξ, Ut, ξt = to_device(train.U), to_device(train.ξ), to_device(test.U), to_device(test.ξ)
    L(g, a, Us, ξs) = E.hyperspectral_loss_and_gradient(model, g, Us, a; ξ = ξs, noise..., gradient = false, cg...).loss
    println("check, recomputed vs saved: training final ", L(geoms_opt, α_opt, U, ξ), " vs ", r["loss_opt"],
            "   test final ", L(geoms_opt, α_opt, Ut, ξt), " vs ", r["test_loss_final"])

    summary = E._hs_summary_text(; run_folder, spec, ntest, return_value = r["return_value"], n_evals = length(loss_history),
        best_eval, α_opt, train_initial = loss_history[1], train_final = r["loss_opt"],
        test_loss_initial = r["test_loss_initial"], test_loss_final = r["test_loss_final"], design_seconds = r["design_seconds"])
    write(joinpath(out, "summary.txt"), summary)
    print(summary)
    E._plot_hs_loss_history(loss_history, [1], [r["test_loss_initial"]], best_eval, r["test_loss_final"], spec.ntrain, ntest;
        savefile = joinpath(out, "loss_history.png"))
    for (tag, geoms, α) in (("initial", geoms_init, spec.α), ("final", geoms_opt, α_opt))
        for (set, label, Us, ξs) in (("train", "training object 1", U, ξ), ("test", "test object 1 (not used in training)", Ut, ξt))
            u = Us[:, :, :, 1]
            Û = E.hyperspectral_reconstruct(model, geoms, u, α; ξ = ξs[:, :, 1], noise..., cg...)
            E._plot_hs_reconstruction(Array(u), Array(Û), ch; label = "$label, $tag lens",
                savefile = joinpath(out, "reconstruction_$(tag)_$(set).png"))
        end
        d = E.hyperspectral_digits_figure(model, geoms, α; noise..., seed = spec.seed + 2000, cg...,
            label = "$tag lens", savefile = joinpath(out, "digits_$(tag).png"))
        println("numbers 1-$nC, $tag lens: error ", round(100d.error, digits = 1), "%   per channel ",
                round.(100 .* d.channel_errors, digits = 1))
    end
    println("wrote ", out, ": ", readdir(out))
end
println("\n=== Done ===")
