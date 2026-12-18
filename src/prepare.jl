# TODO: should wavcen be a parameter of PhysicsHyperParams?
struct PhysicsHyperParams{FloatType <: AbstractFloat, IntType <: Integer}
    # bandwidth hyper params
    λlb_μm::FloatType # wavelength lower bound (in units of µm)
    λub_μm::FloatType # wavelength upper bound (in units of µm)
    freq_order::IntType # order of Chebyshev polynomial in the frequency; number of points is freq_order + 1
    # geometry and material hyper params
    focal_length_μm::FloatType # focal length (in units of µm)
    num_unit_cells::IntType # number of unit cells on one side of the square metasurface (total number of unit cells is num_unit_cells^2)
    unit_cell_length_μm::FloatType # side length of each square unit cell (in units of µm)
    pillar_width_lb_μm::FloatType # square pillar width lower bound (in units of µm)
    pillar_width_ub_μm::FloatType # square pillar width upper bound (in units of µm)
    pillar_width_order::IntType # order of Chebyshev polynomial in the pillar width; number of points is pillar_width_order + 1
    pillar_height_μm::FloatType # square pillar height in z (in units of µm)
    pillar_material::String # material of the pillars
    substrate_height_μm::FloatType # substrate height in z (in units of µm) # TODO: do I still need this anywhere if I assume infinite substrate?
    substrate_material::String # material of the substrate
    nG::IntType # number of fourier components in RCWA (truncation order)

    # Computed parameters
    wavcen::FloatType # wavelength corresponding to center frequency
    # Computed unitless parameters, normalized by λ correponding to center freq
    λlb::FloatType # wavelength lower bound 
    λub::FloatType # wavelength upper bound 
    freqlb::FloatType # frequency lower bound 
    frequb::FloatType # frequency upper bound
    focal_length::FloatType # focal length 
    unit_cell_length::FloatType # side length of each square unit cell 
    pillar_width_lb::FloatType # square pillar width lower bound 
    pillar_width_ub::FloatType # square pillar width upper bound 
    pillar_height::FloatType # square pillar height in z 
    substrate_height::FloatType # substrate height in z
end

function PhysicsHyperParams(; 
    λlb_μm::FloatType,
    λub_μm::FloatType,
    freq_order::IntType,
    focal_length_μm::FloatType,
    num_unit_cells::IntType,
    unit_cell_length_μm::FloatType,
    pillar_width_lb_μm::FloatType,
    pillar_width_ub_μm::FloatType,
    pillar_width_order::IntType,
    pillar_height_μm::FloatType,
    pillar_material::String,
    substrate_height_μm::FloatType,
    substrate_material::String,
    nG::IntType
) where {FloatType <: AbstractFloat, IntType <: Integer}
    wavcen = get_wavcen(λlb_μm, λub_μm)
    λlb = λlb_μm / wavcen
    λub = λub_μm / wavcen
    freqlb = 1 / λub
    frequb = 1 / λlb
    focal_length = focal_length_μm / wavcen
    unit_cell_length = unit_cell_length_μm / wavcen
    pillar_width_lb = pillar_width_lb_μm / wavcen
    pillar_width_ub = pillar_width_ub_μm / wavcen
    pillar_height = pillar_height_μm / wavcen
    substrate_height = substrate_height_μm / wavcen
    return PhysicsHyperParams{FloatType, IntType}(
        λlb_μm,
        λub_μm,
        freq_order,
        focal_length_μm,
        num_unit_cells,
        unit_cell_length_μm,
        pillar_width_lb_μm,
        pillar_width_ub_μm,
        pillar_width_order,
        pillar_height_μm,
        pillar_material,
        substrate_height_μm,
        substrate_material,
        nG,
        wavcen,
        λlb,
        λub,
        freqlb,
        frequb,
        focal_length,
        unit_cell_length,
        pillar_width_lb,
        pillar_width_ub,
        pillar_height,
        substrate_height
    )
end

abstract type AbstractObjectType end

# Noise model applied in image formation (make_noisy_image_from_3D[_distributed]): FixedNoise
# adds noise at a fixed absolute level (image .+ noise_scale .* noise, the original behavior);
# RelativeNoise scales it by the mean image value instead (image .+ mean(image) .* noise_scale
# .* noise), so noise_scale parameterizes a percentage of the mean rather than an absolute level.
abstract type AbstractNoiseType end

struct FixedNoise{FloatType <: AbstractFloat} <: AbstractNoiseType
    noise_scale::FloatType
end

struct RelativeNoise{FloatType <: AbstractFloat} <: AbstractNoiseType
    noise_scale::FloatType
end

apply_noise(nt::FixedNoise, image, noise) = image .+ nt.noise_scale .* noise
apply_noise(nt::RelativeNoise, image, noise) = image .+ mean(image) .* nt.noise_scale .* noise

struct ImagingHyperParams{FloatType <: AbstractFloat, IntType <: Integer}
    objN::IntType # number of object pixels in the x and y directions
    imgN::IntType # number of image pixels in the x and y directions
    binN::IntType # how much to bin each sensor pixel (binN x binN subpixels)
    sampleN::IntType # how many points to sample per subpixel (which has length unit_cell_length, i.e. the metasurface unit cell length)
    PSF_zlb_μm::FloatType
    PSF_zub_μm::FloatType
    PSF_zlen::IntType
    smoothness_order::FloatType # smoothness order of the discretized δ function
    object_type::AbstractObjectType # type of object to generate
    noise_type::AbstractNoiseType # noise model (and scale) applied in image formation

    # Computed parameters
    PSF_zlb::FloatType
    PSF_zub::FloatType
    PSF_Δz_μm::FloatType
    PSF_Δz::FloatType
end

function ImagingHyperParams(;
    objN::IntType,
    imgN::IntType,
    binN::IntType,
    sampleN::IntType,
    PSF_zlb_μm::FloatType,
    PSF_zub_μm::FloatType,
    PSF_zlen::IntType,
    smoothness_order::FloatType,
    object_type::AbstractObjectType,
    noise_type::AbstractNoiseType,
    php::PhysicsHyperParams
) where {FloatType <: AbstractFloat, IntType <: Integer}
    wavcen = php.wavcen
    PSF_zlb = PSF_zlb_μm / wavcen
    PSF_zub = PSF_zub_μm / wavcen
    PSF_Δz_μm = (PSF_zub_μm - PSF_zlb_μm) / (PSF_zlen - 1)
    PSF_Δz = PSF_Δz_μm / wavcen

    return ImagingHyperParams{FloatType, IntType}(
        objN,
        imgN,
        binN,
        sampleN,
        PSF_zlb_μm,
        PSF_zub_μm,
        PSF_zlen,
        smoothness_order,
        object_type,
        noise_type,
        PSF_zlb,
        PSF_zub,
        PSF_Δz_μm,
        PSF_Δz
    )
end

struct GaussianObject{FloatType <: AbstractFloat} <: AbstractObjectType
    Tlb::FloatType # offset of the gaussian in temperature (in units of Kelvin)
    Tub::FloatType # peak of the gaussian in temperature (in units of Kelvin)
    std_dev_T::FloatType # standard deviation of the gaussian in temperature (in units of Kelvin)
    zlb_μm::FloatType # offset of the gaussian in z (in units of μm)
    zub_μm::FloatType # peak of the gaussian in z (in units of μm)
    std_dev_z::FloatType # standard deviation of the gaussian in z (in units of μm)

    # Computed parameters
    zlb::FloatType # offset of the gaussian in z (unitless)
    zub::FloatType # peak of the gaussian in z (unitless)
end

function GaussianObject(; 
    Tlb::FloatType, 
    Tub::FloatType,
    std_dev_T::FloatType,
    zlb_μm::FloatType,
    zub_μm::FloatType,
    std_dev_z::FloatType,
    php::PhysicsHyperParams
) where {FloatType <: AbstractFloat}
    wavcen = php.wavcen
    zlb = zlb_μm / wavcen
    zub = zub_μm / wavcen

    return GaussianObject{FloatType}(
        Tlb,
        Tub,
        std_dev_T,
        zlb_μm,
        zub_μm,
        std_dev_z,
        zlb,
        zub
    )
end

# uniformly random Tmap and uniformly random depth map (within bounds)
struct UniformlyRandomObject{FloatType <: AbstractFloat, IntType <: Integer} <: AbstractObjectType
    Tlb::FloatType # lower bound of the temperature (in units of Kelvin)
    Tub::FloatType # upper bound of the temperature (in units of Kelvin)
    zlb_μm::FloatType # lower bound z coordinate of the object (assumes the metasurface is at z = 0, so this should be negative) (in units of μm)
    zub_μm::FloatType # upper bound z coordinate of the object (assumes the metasurface is at z = 0, so this should be negative) (in units of μm)
    zlen::IntType # discretization width of the z range (unlike for temperature, this is not eps() since the range is too large)

    # Computed parameters
    zlb::FloatType
    zub::FloatType
    Δz_μm::FloatType # TODO: is this actually used anywhere? # Δz of the z range (in units of µm)
    Δz::FloatType # TODO: is this actually used anywhere? # Δz of the z range (unitless)
end

function UniformlyRandomObject(; 
    Tlb::FloatType, 
    Tub::FloatType,
    zlb_μm::FloatType,
    zub_μm::FloatType,
    zlen::IntType, 
    php::PhysicsHyperParams
) where {FloatType <: AbstractFloat, IntType <: Integer}
    wavcen = php.wavcen
    zlb = zlb_μm / wavcen
    zub = zub_μm / wavcen
    Δz_μm = (zub_μm - zlb_μm) / (zlen - 1)
    Δz = Δz_μm / wavcen
    
    return UniformlyRandomObject{FloatType, IntType}(
        Tlb,
        Tub,
        zlb_μm,
        zub_μm,
        zlen,
        zlb,
        zub,
        zub_μm,
        Δz
    )
end

# uniformly random Tmap (within bounds) and at a fixed depth
struct UniformlyRandomTFixedDepthObject{FloatType <: AbstractFloat} <: AbstractObjectType
    Tlb::FloatType # lower bound of the temperature (in units of Kelvin)
    Tub::FloatType # upper bound of the temperature (in units of Kelvin)
    z_μm::FloatType # z coordinate of the object (assumes the metasurface is at z = 0, so this should be negative) (in units of μm)

    # Computed parameters
    z::FloatType
end

function UniformlyRandomTFixedDepthObject(; 
    Tlb::FloatType, 
    Tub::FloatType,
    z_μm::FloatType,
    php::PhysicsHyperParams
) where {FloatType <: AbstractFloat}
    wavcen = php.wavcen
    z = z_μm / wavcen
    
    return UniformlyRandomTFixedDepthObject{FloatType}(
        Tlb,
        Tub,
        z_μm,
        z
    )
end

# Tmap/zmap loaded from CSV files (objdata/) rather than generated by any formula -- intended for
# human-readable test objects (e.g. a logo) used alongside the training distribution's own
# object_type, not as object_type itself (though nothing stops that). Tmap_path/zmap_path must each
# hold a plain, headerless numeric matrix with every value in [0, 1] (background 0, foreground 1,
# with anti-aliased values in between allowed); get_object scales them into physical units using
# Tlb/Tub/zlb/zub, the same linear-rescaling convention every other AbstractObjectType uses. Kept
# at raw [0,1] scale in objdata/ (rather than baking in physical units there) specifically so the
# same file can be reused across different Tlb/Tub/zlb_μm/zub_μm choices.
struct LoadedObject{FloatType <: AbstractFloat} <: AbstractObjectType
    Tmap_raw::Matrix{FloatType} # in [0, 1], loaded from Tmap_path
    zmap_raw::Matrix{FloatType} # in [0, 1], loaded from zmap_path
    Tlb::FloatType # lower bound of the temperature (in units of Kelvin)
    Tub::FloatType # upper bound of the temperature (in units of Kelvin)
    zlb_μm::FloatType # z coordinate corresponding to zmap_raw == 0 (in units of μm)
    zub_μm::FloatType # z coordinate corresponding to zmap_raw == 1 (in units of μm)

    # Computed parameters
    zlb::FloatType
    zub::FloatType
end

function LoadedObject(;
    Tmap_path::String,
    zmap_path::String,
    Tlb::FloatType,
    Tub::FloatType,
    zlb_μm::FloatType,
    zub_μm::FloatType,
    php::PhysicsHyperParams
) where {FloatType <: AbstractFloat}
    Tmap_raw = Matrix{FloatType}(readdlm(Tmap_path, ',', FloatType))
    zmap_raw = Matrix{FloatType}(readdlm(zmap_path, ',', FloatType))
    size(Tmap_raw) == size(zmap_raw) ||
        error("LoadedObject: Tmap_path $Tmap_path (size $(size(Tmap_raw))) and zmap_path $zmap_path " *
              "(size $(size(zmap_raw))) must have the same size")
    all(x -> 0 <= x <= 1, Tmap_raw) || error("LoadedObject: every value in Tmap_path $Tmap_path must be in [0, 1]")
    all(x -> 0 <= x <= 1, zmap_raw) || error("LoadedObject: every value in zmap_path $zmap_path must be in [0, 1]")

    wavcen = php.wavcen
    zlb = zlb_μm / wavcen
    zub = zub_μm / wavcen

    return LoadedObject{FloatType}(
        Tmap_raw,
        zmap_raw,
        Tlb,
        Tub,
        zlb_μm,
        zub_μm,
        zlb,
        zub
    )
end

# Lens specs: recipes for a lens, used as the end-to-end starting lens (OptimizeHyperParams.geoms_init)
# and as baselines. How a spec turns into geoms, and the library that caches lenses with their
# tuned α/β, are in src/gpu_baselines.jl.
abstract type AbstractLensSpec end

"Uniform lens: every pillar at the midpoint of the pillar-width range."
struct UniformLens <: AbstractLensSpec end

"""
Monochromatic lens: maximizes the centre PSF pixel at the centre frequency and centre PSF depth
(design_monochromatic_lens_gpu, LD_MMA from a uniform lens). maxeval / xtol_rel are the design's
stopping criteria; a different value is a different lens (its own library entry).
"""
@with_kw struct MonochromaticLens <: AbstractLensSpec
    maxeval::Int = 2000
    xtol_rel::Float64 = 1e-8
end

"""
Achromatic lens: maximizes the minimum, over all Chebyshev frequencies, of the raw centre PSF pixel
at the centre PSF depth (design_achromatic_lens_gpu: epigraph form, max t s.t. t <= PSF_f(centre)
for every frequency f, LD_MMA from a uniform lens). maxeval / xtol_rel are the design's stopping
criteria, ineq_tol the constraints' tolerance and dual_ftol_rel MMA's dual-subproblem tolerance; a
different value is a different lens (its own library entry).
"""
@with_kw struct AchromaticLens <: AbstractLensSpec
    maxeval::Int = 2000
    xtol_rel::Float64 = 1e-8
    ineq_tol::Float64 = 1e-8
    # MMA dual-subproblem tolerance (NLopt default 1e-14 spent hours in the dual solves). Production
    # runs, 2000 evaluations: 1e-8 vs 1e-10 gave worst-case centre values 10947 vs 10431 (10-30 cm,
    # 2.7 vs 5.6 h) and 6787.9 vs 6789.3 (1-2 m, 5.6 vs 5.4 h)
    dual_ftol_rel::Float64 = 1e-8
end

"""
Hyperspectral lens (baseline): designed end to end, from a uniform lens, to reconstruct
n_freqs x n_depths independent (frequency, depth) channels with E2E_Julia's Tikhonov/CG
reconstruction (design_hyperspectral_lens_gpu, src/gpu_hyperspectral.jl). Channel frequencies: the
surrogate nodes nearest to an even spacing in wavelength (ends included); depths: evenly spaced
across the PSF depth range (ends included). Training objects: ntrain cubes of uniform [0, 1]
intensities drawn with `seed`, each imaged with one fixed draw of RelativeNoise(noise_scale) noise
(drawn after the objects from the same seeded stream), as in our end-to-end training. With
optimize_α the Tikhonov weight is optimized with the pillar widths (in log α, within
α · 10^±α_decades); without it, α is fixed. Every field is part of the lens's identity (library entry).
"""
@with_kw struct HyperspectralLens <: AbstractLensSpec
    n_freqs::Int = 4
    n_depths::Int = 4
    α::Float64                    # starting Tikhonov weight (fixed one if !optimize_α); no default: per setup, e.g. hyperspectral_noise_α
    optimize_α::Bool = true
    α_decades::Float64 = 4.0      # with optimize_α: α stays within α · 10^±α_decades
    noise_scale::Float64 = 0.01   # RelativeNoise scale of the training images (0: noise-free, as in E2E_Julia)
    ntrain::Int = 4
    seed::Int = 1
    blur_px::Float64 = 0.0        # > 0: training/test objects Gaussian-blurred (σ in object pixels), then rank-mapped back to uniform [0, 1]
    maxeval::Int = 1000
    xtol_rel::Float64 = 1e-8
    cg_reltol::Float64 = 1e-8     # CG stops at ‖r‖ ≤ cg_reltol ‖b‖ (1e-6 gave up to 2% gradient error in a finite-difference check, 1e-8 ≤ 0.04%) ...
    cg_maxiter::Int = 1000        # ... or after cg_maxiter iterations
end

@with_kw struct OptimizeHyperParams
    # Starting lens for the end-to-end optimization: either a lens spec in geoms_init (GPU path,
    # e.g. UniformLens(), MonochromaticLens(), AchromaticLens()), or the older geoms_init_type string
    # ("uniform", "monochromatic", "achromatic", "loaded" + geoms_init_path), which the GPU path maps to a spec -- see
    # start_lens_spec, src/gpu_baselines.jl. Give one or the other.
    geoms_init::Union{Nothing, AbstractLensSpec} = nothing
    geoms_init_type::String = "" # how to initialize the metasurface for the end-to-end
    geoms_init_path::String = "" # only used when geoms_init_type == "loaded" (see load_geoms, src/inversedesign.jl)
    maxeval::Int = 1000 # number of outer (geoms, α, β) optimization iterations; the only stopping criterion for now
    learning_rate::Float64 = 1e-3 # Adam learning rate used by train_outer_optimization_distributed (src/optimize.jl)
    # Adam learning rate for log α / log β, if different from learning_rate (GPU path only,
    # train_outer_optimization_gpu). Adam moves each parameter by at most ~its learning rate per
    # step, so with one shared rate tuned for geoms (a step of 1e-3 is already ~1% of the
    # pillar-width range) α/β move slowly in log space; nothing = use learning_rate.
    learning_rate_αβ::Union{Nothing, Float64} = nothing
    save_every::Int = 10 # checkpoint interval (in outer iterations) for run_and_save_outer_optimization_distributed;
                         # the last iteration is always saved too, regardless of this value
end

struct ReconstructionHyperParams{FloatType <: AbstractFloat}
    object_init_type::String # how to initialize the object for reconstruction
    T_background::FloatType
    z_middle_μm::FloatType
    algorithm::Symbol # NLopt algorithm used by reconstruct_Tmap_and_zmap[_distributed], e.g. :LD_LBFGS, :LD_MMA
    α_init::Union{FloatType, Symbol} # initial regularization weights for the outer optimization
    β_init::Union{FloatType, Symbol} # (eventually optimized jointly with geoms). Either a literal
                                      # value, or :tuned (GPU path: the starting lens's tuned value
                                      # from the baseline library, src/gpu_baselines.jl), or
                                      # :tuned_monochromatic (GPU path: the monochromatic lens's tuned
                                      # value, whatever the starting lens; see resolve_start_gpu), or :auto
                                      # (CPU path only: resolve_initial_α_β, src/tune_regularization.jl).
    maxeval::Int # NLopt stopping criteria used by reconstruct_Tmap_and_zmap[_distributed]
    xtol_rel::FloatType
    ftol_rel::FloatType
    ftol_abs::FloatType

    # Computed parameters
    z_middle::FloatType
end

function ReconstructionHyperParams(;
    object_init_type::String,
    T_background::FloatType,
    z_middle_μm::FloatType,
    algorithm::Symbol = :LD_LBFGS,
    α_init::Union{FloatType, Symbol},
    β_init::Union{FloatType, Symbol},
    maxeval::Int = 5000,
    xtol_rel::FloatType = 1e-8,
    ftol_rel::FloatType = 0.0,
    ftol_abs::FloatType = 0.0,
    php::PhysicsHyperParams
) where {FloatType <: AbstractFloat}
    wavcen = php.wavcen
    z_middle = z_middle_μm / wavcen

    return ReconstructionHyperParams{FloatType}(
        object_init_type,
        T_background,
        z_middle_μm,
        algorithm,
        α_init,
        β_init,
        maxeval,
        xtol_rel,
        ftol_rel,
        ftol_abs,
        z_middle
    )
end


# α/β tuning of a lens for the baseline library (src/gpu_baselines.jl): a broad log-spaced sweep
# over (α, β), then a derivative-free refinement around the best sweep point, both scoring the mean
# reconstruction error L over a fixed, seeded tuning set of K (object, noise) draws. Every field is
# part of the tuning cache key -- changing any of them re-tunes (into a new tuning folder).
@with_kw struct TuneHyperParams
    K::Int = 6                                       # tuning-set size; score = mean L over these draws
    seed::Int = 1                                    # which draws make up the tuning set
    α_range::Tuple{Float64, Float64} = (1e-10, 1e-2) # sweep bounds (also the refinement's bounds)
    β_range::Tuple{Float64, Float64} = (1e-15, 1e-7)
    points_per_decade::Float64 = 0.5                 # sweep density: 0.5 = one point every 2 decades
    refine::Symbol = :nelder_mead                    # :nelder_mead (in log10 α, log10 β) or :none
    refine_maxeval::Int = 40                         # refinement evaluations (each = K reconstructions)
    refine_xtol_log::Float64 = 0.05                  # stop when steps change α, β by < ~5%
end

# End-of-run evaluation (evaluate_run_gpu, src/gpu_baselines.jl): every category scored on the same
# fixed, seeded test set (separate from the tuning set). Not part of any cache key.
@with_kw struct EvaluateHyperParams
    K::Int = 24                                      # test-set size
    seed::Int = 2                                    # which draws make up the test set
    baselines::Vector{AbstractLensSpec} = AbstractLensSpec[UniformLens(), MonochromaticLens()]  # each with its tuned α/β
    retune_final::Bool = true                        # also score the final lens with re-tuned α/β
    include_initial::Bool = true                     # also score the starting lens + starting α/β, if not identical to a baseline
    n_examples::Int = 3                              # test-set draws shown as reconstruction comparisons
    example_objects::Bool = true                     # also show the MIT and Gaussian objects
end

@with_kw struct JobHyperParams
    php::PhysicsHyperParams
    imghp::ImagingHyperParams
    opthp::OptimizeHyperParams
    rechp::ReconstructionHyperParams
end

# Recursively writes "label = value" for each field of x, one per line, indenting into nested
# struct fields (e.g. imghp.object_type/imghp.noise_type) rather than falling back to their
# unreadable single-line default show. Generic over any struct via fieldnames/getfield, so it
# stays correct automatically as fields are added/removed from the hyperparameter types, rather
# than needing a hand-written formatter per type.
function write_param_lines(io, label, x; indent = "")
    if isstructtype(typeof(x)) && !(x isa Union{AbstractString, Symbol, Number, Bool})
        println(io, indent, label, " (", typeof(x), "):")
        for field in fieldnames(typeof(x))
            write_param_lines(io, field, getfield(x, field); indent = indent * "  ")
        end
    else
        println(io, indent, label, " = ", x)
    end
end

# Writes a human-readable summary of this run's hyperparameters to filepath, for visual
# inspection in a run folder without loading results.jld2 in Julia -- the same role history.csv
# plays for the optimization history (src/optimize.jl). Not a replacement for results.jld2 (the
# programmatic source of truth, needed for reloading/analysis), just a convenience view.
function write_params_summary(filepath, php, imghp, opthp, rechp, system_params, PSF_scale)
    open(filepath, "w") do io
        write_param_lines(io, :php, php)
        println(io)
        write_param_lines(io, :imghp, imghp)
        println(io)
        write_param_lines(io, :opthp, opthp)
        println(io)
        write_param_lines(io, :rechp, rechp)
        println(io)
        write_param_lines(io, :system_params, system_params)
        for n in system_param_notes(system_params, php, imghp)
            println(io, "NOTE: ", n)
        end
        for w in system_param_warnings(system_params)
            println(io, "WARNING: ", w)
        end
        println(io)
        write_param_lines(io, :PSF_scale, PSF_scale)
    end
end

function get_wavcen(λlb_μm, λub_μm)
    freq_center = ((1/λlb_μm) + (1/λub_μm)) / 2
    wavcen = round(1 / freq_center, sigdigits = 3)
    wavcen
end

# imghp: only required when opthp.geoms_init_type == "monochromatic" -- kept as an optional
# keyword (not a required positional argument) so every existing call site (which never uses that
# mode) keeps working unchanged.
function initialize_geoms(php::PhysicsHyperParams, opthp::OptimizeHyperParams; imghp = nothing)
    if opthp.geoms_init !== nothing
        # a lens spec: its geoms, straight from lens_geoms (inversedesign/ or a new design) -- not
        # via the baseline library, which the end-to-end job uses instead (resolve_start_gpu)
        opthp.geoms_init isa UniformLens && return initialize_geoms(php, "uniform")
        imghp === nothing && error("initialize_geoms: geoms_init = $(opthp.geoms_init) requires imghp (pass it as a keyword argument)")
        return lens_geoms(opthp.geoms_init, php, imghp).geoms
    end
    opthp.geoms_init_type == "loaded" && return load_geoms(php, opthp.geoms_init_path)
    if opthp.geoms_init_type == "monochromatic"
        imghp === nothing && error("initialize_geoms: geoms_init_type == \"monochromatic\" requires imghp (pass it as a keyword argument)")
        return find_or_design_monochromatic_lens(php, imghp)
    end
    initialize_geoms(php, opthp.geoms_init_type)
end

function initialize_geoms(php::PhysicsHyperParams, geoms_init_type)
    @unpack num_unit_cells, pillar_width_lb, pillar_width_ub = php

    if geoms_init_type == "uniform"
        return fill((pillar_width_lb + pillar_width_ub)/2, num_unit_cells, num_unit_cells)
    else
        error("Unrecognized geoms_init_type: $geoms_init_type")
    end
end

function initialize_object(imghp::ImagingHyperParams, rechp::ReconstructionHyperParams)
    @unpack objN = imghp
    @unpack object_init_type, T_background = rechp
    PSF_zcoords = get_PSF_zcoords(imghp)

    # TODO: might want to base center_zcoord off of the object z limits instead of the PSF limits
    # but then might have to modify code based on object_type
    if object_init_type == "uniform"
        Tmap = fill(T_background, objN, objN)
        center_zcoord_idx = cld(length(PSF_zcoords), 2)
        center_zcoord = PSF_zcoords[center_zcoord_idx]
        zmap = fill(center_zcoord, objN, objN)
        return (; Tmap, zmap)
    elseif object_init_type == "uniform_offset"
        # same as "uniform", except zmap starts halfway between the center PSF_zcoords node and
        # its upper neighbor rather than exactly on the node -- get_C_interp_3D's depth-interpolation
        # weights have zero derivative wrt z exactly at a node (the discretized delta function is
        # flat at both ends of its support), so a reconstruction started there gets an identically
        # zero z-gradient and z never moves; the midpoint between nodes is where that derivative is
        # largest, giving z the strongest starting gradient
        Tmap = fill(T_background, objN, objN)
        center_zcoord_idx = cld(length(PSF_zcoords), 2)
        zmap = fill(PSF_zcoords[center_zcoord_idx] + imghp.PSF_Δz / 2, objN, objN)
        return (; Tmap, zmap)
    else
        error("unknown object_init_type: $object_init_type")
    end
end

gaussian_2D(x, y, offset, amplitude, std_dev) = offset + amplitude*exp(-(x^2 + y^2) / (2*std_dev^2))

function get_object(object_type::GaussianObject, imghp::ImagingHyperParams)
    N = imghp.objN
    coords = collect(-div(N,2):div(N-1,2))
    X = repeat(coords, 1, N)
    Y = repeat(coords', N, 1)
    Tmap = gaussian_2D.(X, Y, object_type.Tlb, (object_type.Tub - object_type.Tlb), object_type.std_dev_T)
    zmap = gaussian_2D.(X, Y, object_type.zlb, (object_type.zub - object_type.zlb),  object_type.std_dev_z)
    (; Tmap, zmap)
end

get_object_zrange(object_type::UniformlyRandomObject) = LinRange(object_type.zlb, object_type.zub, object_type.zlen)

function get_object(object_type::UniformlyRandomObject, imghp::ImagingHyperParams)
    Tmap = rand(object_type.Tlb:eps():object_type.Tub, imghp.objN, imghp.objN)
    object_zrange = get_object_zrange(object_type)
    zmap = rand(object_zrange, imghp.objN, imghp.objN)
    (; Tmap, zmap)
end

function get_object(object_type::UniformlyRandomTFixedDepthObject, imghp::ImagingHyperParams)
    Tmap = rand(object_type.Tlb:eps():object_type.Tub, imghp.objN, imghp.objN)
    zmap = fill(object_type.z, imghp.objN, imghp.objN)
    (; Tmap, zmap)
end

function get_object(object_type::LoadedObject, imghp::ImagingHyperParams)
    size(object_type.Tmap_raw) == (imghp.objN, imghp.objN) ||
        error("LoadedObject: loaded Tmap/zmap size $(size(object_type.Tmap_raw)) doesn't match " *
              "imghp.objN = $(imghp.objN) -- point Tmap_path/zmap_path at a CSV of the right size")
    Tmap = object_type.Tlb .+ (object_type.Tub - object_type.Tlb) .* object_type.Tmap_raw
    zmap = object_type.zlb .+ (object_type.zub - object_type.zlb) .* object_type.zmap_raw
    (; Tmap, zmap)
end

function get_object(imghp::ImagingHyperParams)
    get_object(imghp.object_type, imghp)
end

# (zlb_μm, zub_μm) spanning where this object_type actually places z values, used by
# compute_system_parameters to check that this lies within imghp.PSF_zlb_μm/PSF_zub_μm. For
# GaussianObject, despite the field names (an offset and a peak, not literal bounds), the sampled
# zmap = zlb + (zub-zlb)*exp(-...) is a convex combination of the two (exp(...) ∈ (0,1]), so it
# never leaves [zlb_μm, zub_μm] either -- same bound as the uniform case, for a different reason.
get_object_zextent(object_type::GaussianObject) = (object_type.zlb_μm, object_type.zub_μm)
get_object_zextent(object_type::UniformlyRandomObject) = (object_type.zlb_μm, object_type.zub_μm)
get_object_zextent(object_type::UniformlyRandomTFixedDepthObject) = (object_type.z_μm, object_type.z_μm)
get_object_zextent(object_type::LoadedObject) = (object_type.zlb_μm, object_type.zub_μm)

# (Tlb, Tub) spanning where this object_type actually places T values -- one generic method (not
# dispatched per subtype like get_object_zextent) since every AbstractObjectType subtype stores
# this the same way, as a literal (Tlb, Tub) pair with the same convex-combination argument as
# get_object_zextent's GaussianObject case applying here too.
get_object_Textent(object_type::AbstractObjectType) = (object_type.Tlb, object_type.Tub)

# Deterministic seed derived from the VALUES of (php, imghp) (plus an optional tag), stable across
# Julia processes, job submissions, and -- importantly -- package rebuilds. It is a 64-bit FNV-1a
# hash of the same "label = value" text write_param_lines writes to params.txt. (It used to be
# hash((php, imghp)), but Julia's default struct hash mixes in a hash of the struct's *type*, which
# changes every time the package is precompiled -- confirmed: identical source gave a new seed
# after each rebuild -- so the "reproducible" draws below silently changed between jobs, e.g.
# PSF_scale 2.235e10 / 2.049e10 / 2.170e10 for three runs with identical parameters and geoms.)
# The seed changes if any php/imghp field's value changes, or a field is added/removed/renamed.
function _fnv1a64(s::AbstractString)
    h = 0xcbf29ce484222325
    for b in codeunits(s)
        h = (h ⊻ b) * 0x00000100000001b3
    end
    h
end

function _param_text(php::PhysicsHyperParams, imghp::ImagingHyperParams)
    io = IOBuffer()
    write_param_lines(io, :php, php)
    write_param_lines(io, :imghp, imghp)
    String(take!(io))
end

tuning_seed(php::PhysicsHyperParams, imghp::ImagingHyperParams) = _fnv1a64(_param_text(php, imghp))

# Runs f() with the global RNG temporarily seeded to tuning_seed(php, imghp), then restores the RNG
# to whatever state it was in before this call -- so f()'s draws become a reproducible function of
# (php, imghp), while everything that runs AFTER this call (in particular
# train_outer_optimization_distributed's own per-iteration object/noise draws, src/optimize.jl) is
# left exactly as if this call had never happened, not merely "seeded here and left seeded from
# then on" (which would otherwise make the outer loop's randomness depend on incidental details
# like whether find_or_resolve_initial_α_β's cache was a hit or a miss). Confirmed empirically: a
# draw taken right after this call is bit-for-bit identical to the same draw taken with no call to
# this function in between at all.
#
# Untagged draws (all with the SAME seed, so each one's first get_object call returns the same
# object): PSF_scale's reference object (scripts/endtoend_opt.jl) and the random test object/noise
# for the initial/final/checkpoint reconstruction plots (src/optimize.jl). Reproducing PSF_scale is
# also what makes a find_or_resolve_initial_α_β cache hit (src/tune_regularization.jl) valid across
# job submissions; the cache additionally checks PSF_scale itself.
function with_tuning_rng(f, php::PhysicsHyperParams, imghp::ImagingHyperParams)
    saved_rng = copy(Random.default_rng())
    Random.seed!(tuning_seed(php, imghp))
    try
        f()
    finally
        copy!(Random.default_rng(), saved_rng)
    end
end

# Tagged variants of tuning_seed/with_tuning_rng, for draws that need the same reproducibility
# property (a deterministic function of (php, imghp), restored afterward) but must NOT coincide
# with the untagged draw above or with each other: resolve_initial_α_β's tuning object/noise (tag
# "tune", src/tune_regularization.jl -- kept independent of the untagged test object/noise so α/β
# aren't tuned on the very draw the initial/final reconstruction plots show), and the noise for
# each named extra_test_object (tagged by its name, src/optimize.jl -- those objects are
# deterministic, so without distinct tags every one would get bit-for-bit the same noise).
tuning_seed(php::PhysicsHyperParams, imghp::ImagingHyperParams, tag) =
    _fnv1a64(_param_text(php, imghp) * "tag = " * string(tag) * "\n")

function with_tuning_rng(f, php::PhysicsHyperParams, imghp::ImagingHyperParams, tag)
    saved_rng = copy(Random.default_rng())
    Random.seed!(tuning_seed(php, imghp, tag))
    try
        f()
    finally
        copy!(Random.default_rng(), saved_rng)
    end
end

function get_PSF_zcoords(imghp::ImagingHyperParams)
    LinRange(imghp.PSF_zlb, imghp.PSF_zub, imghp.PSF_zlen)
end

# weights are symmetric, so don't need to reverse them
function get_clenshaw_curtis_quadrature_weights(php::PhysicsHyperParams)
    weights = ClenshawCurtisQuadrature(php.freq_order + 1).weights .* (php.frequb .- php.freqlb)
    weights
end

unflatten_square_matrix(matrix_flat) = reshape(matrix_flat, round(Int, sqrt(length(matrix_flat))), round(Int, sqrt(length(matrix_flat))))

flatten_object(object) = [object.Tmap[:]; object.zmap[:]]

function unflatten_object(object_flat)
    N = length(object_flat) ÷ 2  
    Tmap_flat = object_flat[1:N]
    Tmap = unflatten_square_matrix(Tmap_flat)
    zmap_flat = object_flat[N+1:end]
    zmap = unflatten_square_matrix(zmap_flat)
    (; Tmap, zmap)
end

prepare_noise_buf(imghp) = Array{Float64}(undef, imghp.imgN, imghp.imgN)

prepare_image_buf(imghp) = Array{Float64}(undef, imghp.imgN, imghp.imgN)

# TODO: add object pixel sizes for different depths
# Returns a NamedTuple of system quantities derived from php/imghp (not stored on either struct
# itself), and prints it via write_param_lines in the same "label (Type):\n  field = value" style
# as the job hyperparameters themselves, for a consistent log format. The returned NamedTuple is
# also threaded through to write_params_summary by callers that want it recorded in params.txt
# (e.g. run_and_save_outer_optimization_distributed, src/optimize.jl).
const PARAXIAL_RATIO_THRESHOLD = 0.1  # tan θ cutoff shared by is_paraxial_onaxis/is_paraxial_offaxis/z_paraxial_limit_μm
const FARFIELD_PHASE_THRESHOLD = π / 8  # aperture-edge quadratic phase cutoff shared by is_farfield/is_not_farfield/z_farfield_limit_μm, and the depth-bin spacing δ

# Depth-bin helpers (see the "Distinguishable-depth-bin counts" comment in compute_system_parameters).
# depth_bin_scale_μm is the depth at which the aperture-edge curvature phase π·D²/(4λz) equals one
# bin (FARFIELD_PHASE_THRESHOLD) -- i.e. the far-field distance at wavelength λ (2D²/λ for δ = π/8).
# Bin edges counted outward from it sit at depth_bin_scale_μm/m, m = 1, 2, 3, ...
depth_bin_scale_μm(D_μm, λ_μm) = π * D_μm^2 / (4 * λ_μm * FARFIELD_PHASE_THRESHOLD)
n_depth_bins(z_near_μm, z_far_μm, D_μm, λ_μm) = depth_bin_scale_μm(D_μm, λ_μm) * (1 / z_near_μm - 1 / z_far_μm)
depth_bin_width_μm(z_μm, D_μm, λ_μm) = z_μm^2 / depth_bin_scale_μm(D_μm, λ_μm)

function compute_system_parameters(php::PhysicsHyperParams, imghp::ImagingHyperParams, rechp::ReconstructionHyperParams)
    image_pixel_size_μm = imghp.binN * php.unit_cell_length_μm
    image_size_μm = image_pixel_size_μm * imghp.imgN
    metasurface_size_μm = php.unit_cell_length_μm * php.num_unit_cells
    metasurface_size_cm = metasurface_size_μm / 1e4
    NA = sin(atan( php.unit_cell_length_μm * php.num_unit_cells / (2 * php.focal_length_μm) ))
    f_number = php.focal_length_μm / metasurface_size_μm
    FOV_degrees = 2 * atan(image_size_μm / (2 * php.focal_length_μm)) * 180 / π

    # Diffraction limit (λ / (2·NA)) at the band edges and center -- object-side quantities like
    # object_pixel_size/object_size/object_angle (computed in an older version of this package)
    # are deliberately NOT included here: they depend on a single scalar depth, which this package
    # no longer has (imghp has a z-range for PSF sampling instead, generally distinct from
    # imghp.object_type's own z-extent), so porting them isn't a direct translation.
    λmid_μm = (php.λlb_μm + php.λub_μm) / 2
    difflim_λlb_μm = php.λlb_μm / (2 * NA)
    difflim_λmid_μm = λmid_μm / (2 * NA)
    difflim_λub_μm = php.λub_μm / (2 * NA)

    # Overdetermination check: object unknowns are Tmap + zmap, each objN×objN; measurements are
    # the single imgN×imgN sensor image (sampleN/PSF_zlen are internal integration/sampling
    # parameters, not separate acquisitions, so they don't factor in here).
    n_object_pixels = 2 * imghp.objN^2
    n_image_pixels = imghp.imgN^2
    overdetermination_ratio = n_image_pixels / n_object_pixels
    is_overdetermined = overdetermination_ratio > 1

    # Plane-wave / far-field check: each object point illuminates the metasurface as an exact
    # spherical wave (see efield_point_source in forward.jl); the worst case (largest deviation
    # from a plane wave) is the closest point in z and the shortest wavelength. max_phase_error_rad
    # is the paraxial/Fresnel quadratic phase term, valid only when paraxial_ratio_onaxis (= tan of
    # the half-angle the aperture subtends from an ON-AXIS object point at z_min) is itself small --
    # is_paraxial_onaxis gates whether max_phase_error_rad/is_farfield (and
    # min_phase_error_rad/is_not_farfield, below -- evaluated at z_max, where the ratio is smaller,
    # so checking at z_min is conservative for it) can be trusted at all. Both phase-error formulas
    # are on-axis derivations, so the on-axis ratio is the right gate for them.
    #
    # paraxial_ratio_offaxis is the locally-periodic-approximation (LPA) / normal-incidence
    # criterion instead: get_near_field's surrogate assumes each unit cell is normally illuminated,
    # and the worst-case incidence angle is from a point at the object's EDGE to the OPPOSITE edge
    # of the metasurface. In the shift-invariant model an object point at sensor offset x_img images
    # from lateral position x_obj = x_img·z/f, so the object's half-width at depth z is
    # (objN·binN·unit_cell_length/2)·z/f -- its angular half-width is depth-independent. Both
    # lateral distances share the same z, so the tangents add exactly:
    #   tan θ_max = (D/2 + x_obj)/z = paraxial_ratio_onaxis + objN·binN·unit_cell_length/(2f).
    # z_min is still the worst case (the aperture term is largest there; the object term is
    # z-independent). Always ≥ paraxial_ratio_onaxis. The PARAXIAL_RATIO_THRESHOLD (0.1) cutoff is
    # provisional for this use -- ideally it would come from the surrogate's own incidence-angle
    # sensitivity.
    #
    # z_paraxial_limit_μm inverts the off-axis condition: the smallest |z| at which
    # paraxial_ratio_offaxis equals the threshold, i.e. (D/2) / (threshold - object_half_angle_ratio).
    # If the object's angular half-width alone already reaches the threshold, no depth satisfies it
    # (Inf).
    z_min_μm = min(abs(imghp.PSF_zlb_μm), abs(imghp.PSF_zub_μm))
    z_max_μm = max(abs(imghp.PSF_zlb_μm), abs(imghp.PSF_zub_μm))
    paraxial_ratio_onaxis = (metasurface_size_μm / 2) / z_min_μm
    is_paraxial_onaxis = paraxial_ratio_onaxis < PARAXIAL_RATIO_THRESHOLD
    object_half_angle_ratio = imghp.objN * imghp.binN * php.unit_cell_length_μm / (2 * php.focal_length_μm)
    paraxial_ratio_offaxis = paraxial_ratio_onaxis + object_half_angle_ratio
    is_paraxial_offaxis = paraxial_ratio_offaxis < PARAXIAL_RATIO_THRESHOLD
    z_paraxial_limit_μm = object_half_angle_ratio < PARAXIAL_RATIO_THRESHOLD ?
        (metasurface_size_μm / 2) / (PARAXIAL_RATIO_THRESHOLD - object_half_angle_ratio) : Inf
    max_phase_error_rad = π * metasurface_size_μm^2 / (4 * php.λlb_μm * z_min_μm)
    is_farfield = max_phase_error_rad < FARFIELD_PHASE_THRESHOLD

    # Depth-distinguishability check: we need the OPPOSITE of the far-field check above to hold at
    # every sampled depth -- if any depth is far enough to look like a plane wave, it becomes
    # indistinguishable from every other far depth, which defeats the whole point of 3D imaging.
    # The farthest sampled depth (z_max_μm) is the one closest to the far-field limit (least
    # curvature), so it's the only one that needs checking: if it isn't far-field, nothing nearer is
    # either. Same reasoning for wavelength, but inverted: max_phase_error_rad/is_farfield use
    # λlb_μm because that's the worst case for a "< π/8" bound (shortest wavelength -> largest phase
    # error); min_phase_error_rad needs the worst case for a "> π/8" bound instead, which is the
    # longest wavelength (λub_μm, smallest phase error).
    #
    # z_farfield_limit_μm inverts this check: the largest |z| at which min_phase_error_rad still
    # exceeds FARFIELD_PHASE_THRESHOLD, i.e. π·D²/(4·λub·threshold) -- which for threshold = π/8 is
    # the Fraunhofer distance 2D²/λub. λub (not λlb) so that every wavelength in the band still sees a
    # curved wavefront at every allowed depth, matching min_phase_error_rad above (so the NOTE and the
    # is_not_farfield warning always agree).
    min_phase_error_rad = π * metasurface_size_μm^2 / (4 * php.λub_μm * z_max_μm)
    is_not_farfield = min_phase_error_rad > FARFIELD_PHASE_THRESHOLD
    z_farfield_limit_μm = depth_bin_scale_μm(metasurface_size_μm, php.λub_μm)

    # Distinguishable-depth-bin counts: the aperture-edge curvature phase φ(z) = π·D²/(4λz) maps
    # depth onto a number, and two depths count as distinguishable when their φ differs by at least
    # FARFIELD_PHASE_THRESHOLD (δ). Bins are therefore evenly spaced in 1/z, not z (width
    # Δz ≈ z²/depth_bin_scale_μm, see depth_bin_width_μm). Reported at both band edges: λub is the
    # worst case (fewest, widest bins -- guaranteed at every wavelength), λlb the best case
    # (λub/λlb times more bins). "allowed" is z_paraxial_limit_μm..z_farfield_limit_μm (NaN if that
    # range is empty); "PSF_range" is z_min_μm..z_max_μm.
    has_allowed_range = isfinite(z_paraxial_limit_μm) && z_paraxial_limit_μm < z_farfield_limit_μm
    n_depth_bins_allowed_λub = has_allowed_range ? n_depth_bins(z_paraxial_limit_μm, z_farfield_limit_μm, metasurface_size_μm, php.λub_μm) : NaN
    n_depth_bins_allowed_λlb = has_allowed_range ? n_depth_bins(z_paraxial_limit_μm, z_farfield_limit_μm, metasurface_size_μm, php.λlb_μm) : NaN
    n_depth_bins_PSF_range_λub = n_depth_bins(z_min_μm, z_max_μm, metasurface_size_μm, php.λub_μm)
    n_depth_bins_PSF_range_λlb = n_depth_bins(z_min_μm, z_max_μm, metasurface_size_μm, php.λlb_μm)

    # Locally-periodic-approximation (LPA) check: get_near_field (forward.jl) computes the
    # transmitted field as incident_field .* surrogate.(geoms) -- i.e. each unit cell's transmission
    # is looked up as if it sat in an infinite periodic array under uniform (planar) illumination,
    # then applied pointwise to the real (curved) incident field. This is a DIFFERENT, much smaller
    # quantity than max_phase_error_rad above: that one asks whether the wavefront is flat across
    # the WHOLE aperture (it isn't, and doesn't need to be -- any focusing lens curves its wavefront
    # by design); this one asks whether it's flat across a SINGLE unit cell, which is what LPA
    # actually requires. Same derivation as max_phase_error_rad, with unit_cell_length_μm in place
    # of metasurface_size_μm. This only tests wavefront curvature within one cell, a much weaker
    # condition than the incidence-angle (normal-incidence) requirement that
    # paraxial_ratio_offaxis/is_paraxial_offaxis above checks.
    max_phase_error_per_cell_rad = π * php.unit_cell_length_μm^2 / (4 * php.λlb_μm * z_min_μm)
    is_LPA_valid = max_phase_error_per_cell_rad < π / 8

    # Object-extent check: imghp.object_type's own z-extent (get_object_zextent, dispatched per
    # object_type) should lie entirely within imghp.PSF_zlb_μm/PSF_zub_μm -- otherwise part of the
    # object is placed outside the z-range the PSFs are actually sampled over.
    object_zlb_μm, object_zub_μm = get_object_zextent(imghp.object_type)
    is_object_within_PSF_bounds = object_zlb_μm >= imghp.PSF_zlb_μm && object_zub_μm <= imghp.PSF_zub_μm

    # Reconstruction-initialization checks: rechp.T_background/z_middle_μm should lie within (and,
    # ideally but not strictly necessarily, at the midpoint of) the object's own T/z extent -- the
    # midpoint is the natural unbiased starting guess, so being off-center is worth flagging even
    # though it isn't necessarily wrong.
    object_Tlb, object_Tub = get_object_Textent(imghp.object_type)
    is_T_background_within_object_Textent = object_Tlb <= rechp.T_background <= object_Tub
    is_T_background_at_midpoint = isapprox(rechp.T_background, (object_Tlb + object_Tub) / 2)
    is_z_middle_within_object_zextent = object_zlb_μm <= rechp.z_middle_μm <= object_zub_μm
    is_z_middle_at_midpoint = isapprox(rechp.z_middle_μm, (object_zlb_μm + object_zub_μm) / 2)

    system_params = (; image_pixel_size_μm, image_size_μm, metasurface_size_μm, metasurface_size_cm,
                        NA, f_number, FOV_degrees, λmid_μm, difflim_λlb_μm, difflim_λmid_μm, difflim_λub_μm,
                        n_object_pixels, n_image_pixels, overdetermination_ratio, is_overdetermined,
                        z_min_μm, z_max_μm, paraxial_ratio_onaxis, is_paraxial_onaxis,
                        object_half_angle_ratio, paraxial_ratio_offaxis, is_paraxial_offaxis,
                        z_paraxial_limit_μm, max_phase_error_rad, is_farfield,
                        min_phase_error_rad, is_not_farfield, z_farfield_limit_μm,
                        n_depth_bins_allowed_λub, n_depth_bins_allowed_λlb,
                        n_depth_bins_PSF_range_λub, n_depth_bins_PSF_range_λlb,
                        max_phase_error_per_cell_rad, is_LPA_valid,
                        object_zlb_μm, object_zub_μm, is_object_within_PSF_bounds,
                        object_Tlb, object_Tub, is_T_background_within_object_Textent, is_T_background_at_midpoint,
                        is_z_middle_within_object_zextent, is_z_middle_at_midpoint)
    write_param_lines(stdout, :system_params, system_params)
    for n in system_param_notes(system_params, php, imghp)
        println("NOTE: ", n)
    end
    for w in system_param_warnings(system_params)
        @warn w
    end
    system_params
end

# Informational (always-printed, not conditional) human-readable lines about system_params --
# shared between the log (compute_system_parameters) and params.txt (write_params_summary), same
# reasoning as system_param_warnings below. Depths are reported as |z| since PSF/object depths are
# stored as negative numbers.
#
# Fixed-point, one decimal place (e.g. 11184810.7 rather than Julia's default 1.11848107e7) for a
# non-negative depth, without pulling in Printf as a dependency just for this.
_fixed1(x) = (r = round(Int, 10x); string(div(r, 10), ".", rem(r, 10)))

# A length in μm, shown in whichever of m/cm/mm/μm keeps it readable, to 3 significant figures.
function _fmt_length(x_μm)
    x_μm >= 1e6 && return "$(round(x_μm / 1e6, sigdigits = 3)) m"
    x_μm >= 1e4 && return "$(round(x_μm / 1e4, sigdigits = 3)) cm"
    x_μm >= 1e2 && return "$(round(x_μm / 1e3, sigdigits = 3)) mm"
    "$(round(x_μm, sigdigits = 3)) μm"
end

# One depth-bin table (system_param_notes): nearest/farthest depth with the bin width there at
# λub/λlb, then the bin counts. `extra_lines` are appended verbatim (e.g. PSF sampling).
function _depth_bin_table(title, near_label, z_near_μm, far_label, z_far_μm, n_λub, n_λlb, php, D_μm; extra_lines = String[])
    row(a, b, c, d) = "  " * rpad(a, 30) * rpad(b, 12) * rpad(c, 22) * d
    lines = [
        "distinguishable depth bins across $title,",
        "      δ = π/8 curvature-phase spacing, Δz ≈ z²·λ/(2D²):",
        row("", "z", "Δz (λub = $(php.λub_μm) μm)", "Δz (λlb = $(php.λlb_μm) μm)"),
        row(near_label, _fmt_length(z_near_μm),
            _fmt_length(depth_bin_width_μm(z_near_μm, D_μm, php.λub_μm)),
            _fmt_length(depth_bin_width_μm(z_near_μm, D_μm, php.λlb_μm))),
        row(far_label, _fmt_length(z_far_μm),
            _fmt_length(depth_bin_width_μm(z_far_μm, D_μm, php.λub_μm)),
            _fmt_length(depth_bin_width_μm(z_far_μm, D_μm, php.λlb_μm))),
        row("number of bins", "", string(round(n_λub, digits = 1)), string(round(n_λlb, digits = 1))),
    ]
    append!(lines, ["  " * l for l in extra_lines])
    join(lines, "\n")
end

function system_param_notes(system_params, php::PhysicsHyperParams, imghp::ImagingHyperParams)
    notes = String[]
    z_lim = system_params.z_paraxial_limit_μm
    z_min = system_params.z_min_μm
    if isfinite(z_lim)
        push!(notes, "object/PSF depths should satisfy |z| > $(_fixed1(z_lim)) μm " *
            "($(round(z_lim / 1e4, sigdigits = 3)) cm) to satisfy the off-axis paraxial approximation " *
            "(paraxial_ratio_offaxis < $PARAXIAL_RATIO_THRESHOLD); current closest PSF depth " *
            "|z_min| = $(_fixed1(z_min)) μm ($(round(z_min / z_lim, sigdigits = 3))× the limit)")
    else
        push!(notes, "no depth satisfies the off-axis paraxial approximation: the object's angular " *
            "half-width alone (object_half_angle_ratio = $(system_params.object_half_angle_ratio)) is " *
            "≥ $PARAXIAL_RATIO_THRESHOLD")
    end
    z_ff = system_params.z_farfield_limit_μm
    z_max = system_params.z_max_μm
    push!(notes, "object/PSF depths should satisfy |z| < $(_fixed1(z_ff)) μm " *
        "($(round(z_ff / 1e6, sigdigits = 3)) m) so the farthest depth is distinguishable from a plane wave " *
        "(min_phase_error_rad > π/8); current farthest PSF depth " *
        "|z_max| = $(_fixed1(z_max)) μm ($(round(z_max / z_ff, sigdigits = 3))× the limit)")

    D_μm = system_params.metasurface_size_μm
    if isfinite(system_params.n_depth_bins_allowed_λub)
        push!(notes, _depth_bin_table("the allowed range (z_paraxial_limit to z_farfield_limit)",
            "z_paraxial_limit (nearest)", z_lim, "z_farfield_limit (farthest)", z_ff,
            system_params.n_depth_bins_allowed_λub, system_params.n_depth_bins_allowed_λlb, php, D_μm))
    else
        push!(notes, "no allowed depth range: z_paraxial_limit ($(_fmt_length(z_lim))) is not below " *
            "z_farfield_limit ($(_fmt_length(z_ff))), so no depth bins to report")
    end
    push!(notes, _depth_bin_table("the PSF range (PSF_zub_μm to PSF_zlb_μm)",
        "PSF z_min (nearest)", z_min, "PSF z_max (farthest)", z_max,
        system_params.n_depth_bins_PSF_range_λub, system_params.n_depth_bins_PSF_range_λlb, php, D_μm;
        extra_lines = ["PSF sampling: PSF_zlen = $(imghp.PSF_zlen) depths, evenly spaced every " *
                       "PSF_Δz = $(_fmt_length(imghp.PSF_Δz_μm))"]))
    notes
end

# Human-readable messages for any system_params condition (computed by compute_system_parameters)
# that doesn't hold -- shared between the log (compute_system_parameters, via @warn) and params.txt
# (write_params_summary, via plain println) so the conditions/wording can't drift between the two.
function system_param_warnings(system_params)
    warnings = String[]
    t = PARAXIAL_RATIO_THRESHOLD
    system_params.is_overdetermined || push!(warnings,
        "system is not overdetermined (overdetermination_ratio = $(system_params.overdetermination_ratio) ≤ 1): more object unknowns than sensor measurements")
    system_params.is_paraxial_onaxis || push!(warnings,
        "on-axis paraxial approximation does not hold (paraxial_ratio_onaxis = $(system_params.paraxial_ratio_onaxis) ≥ $t): max_phase_error_rad/is_farfield and min_phase_error_rad/is_not_farfield may not be reliable")
    system_params.is_paraxial_offaxis || push!(warnings,
        "off-axis paraxial approximation does not hold (paraxial_ratio_offaxis = $(system_params.paraxial_ratio_offaxis) ≥ $t): the worst-case incidence angle on the metasurface (from the object's edge to the opposite edge of the metasurface, at the closest PSF depth) may be too large for the normal-incidence surrogate (locally-periodic approximation) to be accurate")
    system_params.is_not_farfield || push!(warnings,
        "object illumination is too far-field/plane-wave-like at the farthest sampled depth (min_phase_error_rad = $(system_params.min_phase_error_rad) ≤ π/8): different depths may be indistinguishable to the metasurface")
    system_params.is_LPA_valid || push!(warnings,
        "locally-periodic approximation does not hold (max_phase_error_per_cell_rad = $(system_params.max_phase_error_per_cell_rad) ≥ π/8): get_near_field's per-cell surrogate lookup may not be accurate")
    system_params.is_object_within_PSF_bounds || push!(warnings,
        "object z-extent ($(system_params.object_zlb_μm), $(system_params.object_zub_μm)) μm is not entirely within imghp.PSF_zlb_μm/PSF_zub_μm")
    system_params.is_T_background_within_object_Textent || push!(warnings,
        "rechp.T_background is not within the object's T-extent ($(system_params.object_Tlb), $(system_params.object_Tub))")
    system_params.is_T_background_at_midpoint || push!(warnings,
        "rechp.T_background is not at the midpoint of the object's T-extent ($(system_params.object_Tlb), $(system_params.object_Tub)) -- not strictly required, but is the natural unbiased starting guess")
    system_params.is_z_middle_within_object_zextent || push!(warnings,
        "rechp.z_middle_μm is not within the object's z-extent ($(system_params.object_zlb_μm), $(system_params.object_zub_μm)) μm")
    system_params.is_z_middle_at_midpoint || push!(warnings,
        "rechp.z_middle_μm is not at the midpoint of the object's z-extent ($(system_params.object_zlb_μm), $(system_params.object_zub_μm)) μm -- not strictly required, but is the natural unbiased starting guess")
    warnings
end