# Production hyperparameter set: 10-30 cm depth range (current default).
#
# Defines php, imghp, opthp, rechp, jhp. Meant to be loaded on EVERY process, e.g.
#     @everywhere include($(abspath("scripts/params/production_10-30cm.jl")))
# by scripts/endtoend_opt.jl and scripts/test_reconstruction_alpha_beta.jl (selected there via the
# E2E_PARAMS env var), so those scripts can't drift apart. Other parameter sets live alongside this
# file (e.g. production_1-2m.jl); to change production settings, edit the set in use or add a
# new file rather than copying this block into a script.
#
# α_init/β_init: α_init_default/β_init_default below, unless the caller defines a global
# `αβ_init_override = (α, β)` before including this file (either entry `nothing` = use the default;
# a Float64 or :auto overrides) -- that's how endtoend_opt.jl's E2E_ALPHA_INIT/E2E_BETA_INIT work.
#
# Choices specific to this set:
#   - PSF and object z-range 10-30 cm, z_middle at the midpoint (20 cm). Both lie within
#     z_paraxial_limit (4.53 cm) and z_farfield_limit (11.2 m); see system_param_notes in
#     src/prepare.jl for the depth-bin breakdown (~75-112 distinguishable bins in this range).
#   - PSF_zlen = 17: convergence_studies/psf_zlen_2026-12-02T18:55:10.809 -- uniform geoms converged
#     to ~0.1% by 17; random geoms plateau near ~0.8% (not yet understood).
#   - freq_order = 20; geoms_init_type = "uniform".
#   - α_init/β_init defaults are carried over from the 1-2 m set (1e-7/1e-12, tuned at 0.9-2.1 m) as placeholders
#     only -- not yet tuned for this range (scripts/test_reconstruction_alpha_beta.jl sweep pending).

α_init_default = 1e-7
β_init_default = 1e-12
_αβ_override = @isdefined(αβ_init_override) ? αβ_init_override : (nothing, nothing)

php = PhysicsHyperParams(
    λlb_μm = 8.0,
    λub_μm = 12.0,
    freq_order = 20,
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
    PSF_zlen = 17,
    smoothness_order = Inf,
    object_type = UniformlyRandomObject(Tlb = 136.15, Tub = 450.15, zlb_μm = -3.0e5, zub_μm = -1.0e5, zlen = 100_000, php = php),
    noise_type = RelativeNoise(0.01),
    php = php
)

opthp = OptimizeHyperParams(
    geoms_init_type = "uniform",
    maxeval = 1000,        # outer (geoms, α, β) iterations. An earlier calibration (job
                            # 6237610) estimated ~290s/iteration, but the actual production run
                            # at that estimate (job 6238983, :auto-resolved α/β stuck near
                            # 1e-7/1e-7, xtol_rel=0) measured ~1800s/iteration and TIMEOUT'd at
                            # iteration 150/1000 on xeon-p8's 100h limit. Both root causes are
                            # fixed now (xtol_rel=1e-5 below; α/β fixed directly instead of
                            # :auto), but per-outer-iteration cost under the current settings
                            # hasn't been directly recalibrated, so there's no verified guarantee
                            # 1000 iterations fits in 100h. Left at 1000 anyway, since a TIMEOUT is
                            # not a failure here -- scripts/checkpoint_report.jl regenerates the
                            # usual final-state report from whichever checkpoint was last saved
                            # (save_every below).
    learning_rate = 1e-3,
    save_every = 25        # checkpoint interval -- 40 checkpoints over the run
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

jhp = JobHyperParams(
    php = php,
    imghp = imghp,
    opthp = opthp,
    rechp = rechp
)
