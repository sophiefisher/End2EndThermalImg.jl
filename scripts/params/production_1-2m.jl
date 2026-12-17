# Production hyperparameter set: 1-2 m depth range (previous).
#
# Same conventions as production_10-30cm.jl (see its header): defines php, imghp, opthp, rechp,
# tunehp, evalhp, jhp, selected with E2E_PARAMS, e.g.
#     sbatch --export=ALL,E2E_PARAMS=scripts/params/production_1-2m.jl cluster_scripts/run_endtoend_opt_gpu.sh
# Baseline library setup folder: baselines/1-2m_fo40_z17_<hash>/. Reconstructions here take ~10-15 s
# on a V100, so tuning one lens is roughly 1-1.5 h, and the end-of-run evaluation ~0.5 h of scoring
# plus any tuning not already in the library.
#
# Based on the last state of scripts/endtoend_opt.jl before production moved to 10-30 cm (commit
# 70375f8): freq_order = 20, geoms_init_type = "uniform", smoothness_order = Inf,
# RelativeNoise(0.01), object zlen = 100_000 -- except that the PSF range was then 0.9-2.1 m
# (a ~10 cm margin outside the 1-2 m object range at each end) and is now equal to the object
# range. NOT identical to the last production run at this range either
# (optdata/opt_2026-11-25T11:04:51.016: PSF 0.9-2.1 m, freq_order = 40, monochromatic geoms,
# smoothness_order = 3.0, RelativeNoise(0.02), object zlen = 7 -- see that folder's params.txt).
#
# Choices specific to this set:
#   - PSF and object z-range both 1-2 m, z_middle at the midpoint (1.5 m). No margin: the
#     reconstruction's zmap bounds are the PSF range, so true depths can now sit right at a bound
#     (more pixels likely pinned/active; handled correctly by the active-variable treatment).
#   - freq_order = 40 (was 20 while production ran on CPUs): convergence_studies/freq_order_2026-11-06T15:26:58.972
#     -- relative L2 image error vs. freq_order = 80 is 4.5% at 20 but 0.50% at 40 for the
#     monochromatic lens (0.45% / 0.16% for random geoms).
#   - PSF_zlen = 17 (PSF spacing 6.25 cm; was 9): GPU study at exactly these settings (1-2 m,
#     freq_order = 40, smoothness_order = Inf), convergence_studies/psf_zlen_2026-12-07T13:01:53.507
#     (PSF_zlen 3-33) + ..._2026-12-07T13:01:14.983 (reference PSF_zlen = 65), in the GPU clone.
#     Relative L2 image error vs. 65 at PSF_zlen = 9 / 17 / 33: uniform 0.45% / 0.07% / 0.05%,
#     random 0.49% / 0.09% / 0.06%, lens 0.61% / 0.15% / 0.08% -- ~4x per halving up to 17, then a
#     ~0.05-0.08% floor, so 33 would double the cost for little gain. (The older 0.9-2.1 m studies,
#     psf_zlen_2026-11-*, used smoothness_order = 3.0 and don't carry over.)
#   - Starting lens: UniformLens().
#   - α_init/β_init = :tuned (the uniform lens's tuned values from the baseline library). Before
#     that they were 1e-7/1e-12, from convergence_studies/alpha_beta_sweep_2026-11-24T19:31:35.328
#     (monochromatic-lens initial geoms, PSF range 0.9-2.1 m), re-checked for this exact set
#     (uniform initial geoms, PSF range 1-2 m) in convergence_studies/alpha_beta_sweep_2026-12-03T20:05:20.411
#     and its GPU repeat: the lowest L values lie along a β/α ≈ 1e-5 diagonal (best L = 0.1305 at
#     1e-4/1e-9), and 1e-7/1e-12 sits on it at L = 0.1317. With the uniform lens, L barely varies
#     (~0.131-0.136 for any reasonable α/β), since the image carries little information -- so the
#     library's tuning of the uniform lens may report "L nearly flat". The production run started
#     from 1e-7/1e-12 (optdata/opt_2026-12-07T14:39:14.095) drifted to α ≈ 1.48e-7, β ≈ 1.56e-12 by
#     iteration 850, still rising.

α_init_default = :tuned
β_init_default = :tuned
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

imghp = ImagingHyperParams(
    objN = 32,
    imgN = 128,
    binN = 3,
    sampleN = 1,
    PSF_zlb_μm = -2.0e6,
    PSF_zub_μm = -1.0e6,
    PSF_zlen = 17,
    smoothness_order = Inf,
    object_type = UniformlyRandomObject(Tlb = 136.15, Tub = 450.15, zlb_μm = -2.0e6, zub_μm = -1.0e6, zlen = 100_000, php = php),
    noise_type = RelativeNoise(0.01),
    php = php
)

opthp = OptimizeHyperParams(
    geoms_init = UniformLens(),   # starting lens (a lens spec, see src/prepare.jl)
    maxeval = 1000,        # see production_10-30cm.jl for the timing history behind this value
    learning_rate = 1e-3,
    save_every = 25
)

rechp = ReconstructionHyperParams(
    object_init_type = "uniform_offset",
    T_background = 293.15,
    z_middle_μm = -1.5e6,
    algorithm = :LD_LBFGS,
    α_init = something(_αβ_override[1], α_init_default),
    β_init = something(_αβ_override[2], β_init_default),
    maxeval = 2000,
    xtol_rel = 1e-5,        # convergence_studies/xtol_rel_2026-11-18T17:30:44.528
    ftol_rel = 0.0,
    ftol_abs = 0.0,
    php = php
)

# α/β tuning of a lens in the baseline library -- same as production_10-30cm.jl (see there)
tunehp = TuneHyperParams(
    K = 6,
    seed = 1,
    α_range = (1e-10, 1e-2),
    β_range = (1e-15, 1e-7),
    points_per_decade = 0.5,
    refine = :nelder_mead,
    refine_maxeval = 40,
    refine_xtol_log = 0.05
)

# end-of-run evaluation against the baselines -- same as production_10-30cm.jl (see there)
evalhp = EvaluateHyperParams(
    K = 24,
    seed = 2,
    baselines = [UniformLens(), MonochromaticLens(), AchromaticLens()],
    retune_final = true,
    include_initial = true,
    n_examples = 3,
    example_objects = true
)

jhp = JobHyperParams(
    php = php,
    imghp = imghp,
    opthp = opthp,
    rechp = rechp
)
