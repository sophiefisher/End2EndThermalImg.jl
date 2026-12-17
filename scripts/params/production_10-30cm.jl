# Production hyperparameter set: 10-30 cm depth range (current default).
#
# Defines php, imghp, opthp, rechp, jhp, plus tunehp and evalhp (GPU path). Selected with the
# E2E_PARAMS env var by the GPU job scripts (scripts/gpu/endtoend_opt_gpu.jl, tune_baseline_gpu.jl,
# evaluate_run_gpu.jl, ...) and the CPU ones (loaded on every process there via @everywhere include),
# so they can't drift apart. Other parameter sets live alongside this file (e.g. production_1-2m.jl);
# to change production settings, edit the set in use or add a new file rather than copying this
# block into a script.
#
# α_init/β_init: α_init_default/β_init_default below, unless the caller defines a global
# `αβ_init_override = (α, β)` before including this file (either entry `nothing` = use the default;
# a number or :tuned overrides) -- that's how endtoend_opt_gpu.jl's E2E_ALPHA_INIT/E2E_BETA_INIT work.
# :tuned = the starting lens's α/β tuned in the baseline library (src/gpu_baselines.jl) with tunehp
# below -- GPU path only (the CPU path needs numbers, or its own :auto).
#
# Baseline library (GPU path): with these settings, everything below lives in one setup folder,
# baselines/10-30cm_fo40_z65_<hash>/, with PSF_scale from the uniform lens. Rough costs on one V100
# (reconstructions ~20-40 s each here):
#   - tuning one lens (tunehp: 42-point sweep + up to 40 Nelder-Mead steps, 6 draws each): ~2-4 h
#   - designing the monochromatic lens (2000 iterations): ~15 min; the achromatic lens (max-min
#     over all frequencies, up to 2000 iterations): not yet timed on the GPU
#   - end-of-run evaluation (evalhp): ~1.5 h of test-set scoring, plus tuning any baseline not yet in
#     the library and re-tuning the final lens (~2-4 h each). Tuning the baselines beforehand
#     (cluster_scripts/run_tune_baseline_gpu.sh) keeps this off the end-to-end job.
#
# Choices specific to this set:
#   - PSF and object z-range 10-30 cm, z_middle at the midpoint (20 cm). Both lie within
#     z_paraxial_limit (4.53 cm) and z_farfield_limit (11.2 m); see system_param_notes in
#     src/prepare.jl for the depth-bin breakdown (~75-112 distinguishable bins in this range).
#   - freq_order = 40, PSF_zlen = 65 (were 20 / 17): GPU convergence studies at this range, in the
#     GPU clone's convergence_studies/, with uniform, random and two lens geometries -- the
#     0.9-2.1 m monochromatic lens (focused at 1.5 m, so defocused here) and one focused at 20 cm
#     (inversedesign/monochromatic_lens_2026-12-07T15:54:00.558). The focused lens is by far the
#     hardest case, and the one an optimized design is likely to move towards:
#       freq_order vs 80 (PSF_zlen 17; freq_order_2026-12-07T16:14:00.104 + ..T16:13:56.858):
#         at 20 / 40: focused lens 3.9% / 0.92%, uniform 0.74% / 0.046%, random 0.74% / 0.41%
#       PSF_zlen vs 129 (freq_order 20; psf_zlen_2026-12-07T16:15:12.735 + ..T16:14:34.699):
#         at 17 / 33 / 65: focused lens 5.2% / 3.8% / 1.4%, uniform 0.12% / 0.080% / 0.031%,
#         random 1.1% / 0.94% / 0.54%  (129 itself may not be fully converged for the focused lens)
#     So ~1% + ~1.4% model error for a focusing design, near the 1% noise level. Finer settings
#     (freq_order 80 or PSF_zlen 129) don't fit in a V100's 32 GB as the GPU code stands.
#     Cost (3-iteration test, job 6409917, V100): ~105-125 s/iteration (PSFs 13.7 s, outer gradient
#     14.2 s, minres ~56 s, reconstruction 20-40 s) -> ~33-38 h per 1000 iterations; GPU memory
#     nearly full (the run completed without running out). The end-of-run / checkpoint PSF-grid
#     plots (41 x 65 panels) take ~6-7 min each.
#   - Starting lens: UniformLens(). (MonochromaticLens() would start from the monochromatic lens
#     focused at the centre depth, 20 cm -- designed into the library on first use.)
#   - α_init/β_init = :tuned_monochromatic: the monochromatic lens's tuned α/β from the baseline
#     library, with the uniform starting lens. At 1-2 m this did clearly best of the three 3000-
#     iteration production runs (optdata/opt_2026-12-11T17:58:36.994 and ..T17:50:19.800, mean L over
#     the last 100 iterations 0.037-0.040), while starting from the uniform lens's own tuned α/β
#     (..T17:58:38.551) got stuck reconstructing poorly (0.052). Here the two tunings differ by ~2
#     decades (tune_K6_seed1_9ed369ca: monochromatic α 5.0e-4, β 1.4e-5; uniform α 0.051, β 2.9e-4).
#     Before the baseline library these were 1e-7/1e-12 placeholders carried over from the 1-2 m set.
#   - No separate α/β learning rate (learning_rate_αβ unset = learning_rate): at 1-2 m a 10x rate
#     for log α / log β ended slightly lower but noticeably noisier.

α_init_default = :tuned_monochromatic
β_init_default = :tuned_monochromatic
_αβ_override = @isdefined(αβ_init_override) ? αβ_init_override : (nothing, nothing)

php = PhysicsHyperParams(
    λlb_μm = 8.0,
    λub_μm = 12.0,
    freq_order = 40,
    focal_length_μm = 2.0e4,
    num_unit_cells = 2048,
    unit_cell_length_μm = 4.0,
    pillar_width_lb_μm = 1.8,
    pillar_width_ub_μm = 2.7,
    pillar_width_order = 160,
    pillar_height_μm = 10.0,
    pillar_material = "Si_no_absorption",
    substrate_height_μm = 300.0,
    substrate_material = "Si_no_absorption",
    nG = 1000
)

# no PSF_scale field (src/prepare.jl) -- chosen by the calling script via choose_PSF_scale and
# threaded through explicitly, not stored here.
imghp = ImagingHyperParams(
    objN = 32,
    imgN = 128,
    binN = 3,
    sampleN = 1,
    PSF_zlb_μm = -3.0e5,
    PSF_zub_μm = -1.0e5,
    PSF_zlen = 65,
    smoothness_order = Inf,
    object_type = UniformlyRandomObject(Tlb = 136.15, Tub = 450.15, zlb_μm = -3.0e5, zub_μm = -1.0e5, zlen = 100_000, php = php),
    noise_type = RelativeNoise(0.01),
    php = php
)

opthp = OptimizeHyperParams(
    geoms_init = UniformLens(),   # starting lens (a lens spec, see src/prepare.jl)
    maxeval = 3000,        # outer (geoms, α, β) iterations, run as two GPU jobs of 1500: at
                            # ~105-125 s/iteration (job 6409917, header) 3000 would take ~90-105 h,
                            # at the 100 h limit. Job 1: E2E_MAXEVAL=1500; job 2: E2E_RESUME_FROM=
                            # <job 1's run folder> (Adam state restored) up to this maxeval. At 1-2 m
                            # 2000 iterations weren't enough and 3000 still improved slowly
                            # (best run's mean L 0.0380 at iterations 1900-2000, 0.0368 at the end).
                            # (Earlier CPU history: job 6238983 TIMEOUT'd at iteration 150/1000 at
                            # ~1800 s/iteration, with :auto α/β and xtol_rel = 0, both since fixed.)
    learning_rate = 1e-3,
    save_every = 25        # checkpoint interval (iterations), each also writing reconstruction_checkpoint.png
)

rechp = ReconstructionHyperParams(
    object_init_type = "uniform_offset",
    T_background = 293.15,
    z_middle_μm = -2.0e5,
    algorithm = :LD_LBFGS,
    α_init = something(_αβ_override[1], α_init_default),
    β_init = something(_αβ_override[2], β_init_default),
    maxeval = 2000,        # safety ceiling, not the thing driving convergence -- see xtol_rel
    xtol_rel = 1e-5,        # convergence_studies/xtol_rel_2026-11-18T17:30:44.528: L plateaus
                            # from 1e-4 on (both initial- and checkpoint-geoms states), so 1e-5
                            # matches the fully-converged L to 3-4 sig figs while needing only
                            # ~620-715 iterations instead of up to 2000 (~3x fewer)
    ftol_rel = 0.0,
    ftol_abs = 0.0,
    php = php
)

# α/β tuning of a lens in the baseline library (every field is part of the tuning cache key)
tunehp = TuneHyperParams(
    K = 6,                          # tuning-set draws; score = mean L over them
    seed = 1,
    # Broad sweep, log-spaced; also the refinement's bounds. One range has to serve both the
    # baselines and the end-of-run re-tuning of the end-to-end lens (evalhp.retune_final), and the
    # pre-tuned baselines are only reused if this whole block matches. History at 10-30 cm:
    #   - α 1e-10..1e-2, β 1e-15..1e-7, every 2 decades (tune_K6_seed1_6a3233a6): monochromatic
    #     optimum near α ≈ 1e-3 with β at the 1e-7 upper edge
    #   - α 1e-5..1e-1, β 1e-9..1e-5, every decade (tune_K6_seed1_e932d703): monochromatic
    #     α = 6.0e-4, uniform α = 0.051, both with β at the 1e-5 upper edge and L still falling in β
    # And at 1-2 m the re-tuned end-to-end lenses landed 2-5 decades below the monochromatic lens's
    # α/β (α ≈ 3e-8..7e-7, β ≈ 2e-12..1e-11). So: the old lower bounds, extended upward past where
    # the baselines' L levels off.
    α_range = (1e-10, 1e0),
    β_range = (1e-15, 1e-3),
    points_per_decade = 0.5,        # one point every 2 decades -> 6 (α) × 7 (β) grid
    refine = :nelder_mead,          # derivative-free, in log10 α / log10 β, from the best grid point
    refine_maxeval = 40,
    refine_xtol_log = 0.05          # stop when steps change α, β by < ~5%
)

# end-of-run evaluation against the baselines (not part of any cache key)
evalhp = EvaluateHyperParams(
    K = 24,                         # test-set draws, the same for every category
    seed = 2,                       # separate from the tuning set
    baselines = [UniformLens(), MonochromaticLens(), AchromaticLens()],
    retune_final = true,            # also score the final lens with re-tuned α/β
    include_initial = true,         # and the starting point, if it differs from every baseline
    n_examples = 3,                 # test draws shown as reconstruction comparisons (+ MIT, Gaussian)
    example_objects = true
)

jhp = JobHyperParams(
    php = php,
    imghp = imghp,
    opthp = opthp,
    rechp = rechp
)
