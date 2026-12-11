const DEFAULT_FIGSIZE_X = 3
const DEFAULT_FIGSIZE_Y = 2
const DEFAULT_FONTSIZE = 12

function plot_geoms(geoms_flat, php; figsize_x = DEFAULT_FIGSIZE_X, figsize_y = DEFAULT_FIGSIZE_Y, fontsize = DEFAULT_FONTSIZE, cmap = ColorMap(colorschemes[:grays].colors), savefile = "")
    geoms = unflatten_square_matrix(geoms_flat)
    matplotlib.rcParams["font.size"] = fontsize
    fig, ax = subplots(figsize=(figsize_x, figsize_y))
    im = ax.imshow(geoms, cmap=cmap, vmin=php.pillar_width_lb, vmax=php.pillar_width_ub)
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Pillar widths (unitless)")
    ax.axis("off")
    fig.tight_layout()
    
    if !isempty(savefile)
        fig.savefig(savefile)
    end
    plotclose()
    return fig, ax
end

function plot_geoms_comparison(geoms_init_flat, geoms_final_flat, php; figsize_x = DEFAULT_FIGSIZE_X, figsize_y = DEFAULT_FIGSIZE_Y, fontsize = DEFAULT_FONTSIZE, cmap = ColorMap(colorschemes[:grays].colors), savefile = "", final_label = "final")
    geoms_init = unflatten_square_matrix(geoms_init_flat)
    geoms_final = unflatten_square_matrix(geoms_final_flat)
    matplotlib.rcParams["font.size"] = fontsize
    fig, axes = subplots(1, 2, figsize=(2*figsize_x, figsize_y), constrained_layout=true)

    # php.pillar_width_lb/ub, not a data-driven vmin/vmax: both panels already share this fixed,
    # physically-meaningful scale for free (plot_geoms uses the same bounds), so there's no
    # separate "shared across initial/final" computation needed here.
    im = nothing
    for (ax, geoms, title) in ((axes[0], geoms_init, "initial"), (axes[1], geoms_final, final_label))
        im = ax.imshow(geoms, cmap=cmap, vmin=php.pillar_width_lb, vmax=php.pillar_width_ub)
        ax.set_title(title, fontsize=fontsize)
        ax.axis("off")
    end
    cbar = fig.colorbar(im, ax=axes, location="right", shrink=0.9)
    cbar.set_label("Pillar widths (unitless)")

    if !isempty(savefile)
        fig.savefig(savefile, bbox_inches="tight")
    end
    plotclose()
    return fig, axes
end

function plot_objective_function_history(objective_history; figsize_x = DEFAULT_FIGSIZE_X, figsize_y = DEFAULT_FIGSIZE_Y, fontsize = DEFAULT_FONTSIZE, savefile = "")
    matplotlib.rcParams["font.size"] = fontsize
    fig, ax = subplots(figsize=(figsize_x, figsize_y))
    ax.plot(1:length(objective_history), objective_history)
    ax.set_xlabel("Iteration")
    ax.set_ylabel("Objective function")
    fig.tight_layout()
    if !isempty(savefile)
        fig.savefig(savefile)
    end
    plotclose()
    return fig, ax
end

function plot_alpha_beta_history(αs, βs; figsize_x = DEFAULT_FIGSIZE_X, figsize_y = DEFAULT_FIGSIZE_Y, fontsize = DEFAULT_FONTSIZE, log_scale = false, savefile = "")
    matplotlib.rcParams["font.size"] = fontsize
    fig, axes = subplots(1, 2; figsize=(2 * figsize_x, figsize_y))

    # log_scale: α/β can span many orders of magnitude within a single history (e.g. a
    # resolve_initial_α_β search sweeping 1e-7 to 1e-5 and beyond) -- linear axes would be close
    # to unreadable there. Defaults to false so train_outer_optimization_distributed's own, more
    # gradually-changing Adam-driven history keeps its existing linear appearance.
    if log_scale
        axes[0].semilogy(1:length(αs), αs, marker="o", color="tab:blue")
        axes[1].semilogy(1:length(βs), βs, marker="o", color="tab:orange")
    else
        axes[0].plot(1:length(αs), αs, marker="o", color="tab:blue")
        axes[1].plot(1:length(βs), βs, marker="o", color="tab:orange")
    end
    axes[0].set_xlabel("Iteration")
    axes[0].set_ylabel("α")
    axes[0].grid(true, which = log_scale ? "both" : "major", alpha=0.3)

    axes[1].set_xlabel("Iteration")
    axes[1].set_ylabel("β")
    axes[1].grid(true, which = log_scale ? "both" : "major", alpha=0.3)

    fig.tight_layout()
    if !isempty(savefile)
        fig.savefig(savefile)
    end
    plotclose()
    return fig, axes
end

function compute_PSF_grid_dimensions(num_PSFs)
    factors = []
    for i in 1:num_PSFs
        if num_PSFs % i == 0
            push!(factors, i)
        end
    end
    # Find the factor pair closest to square
    best_diff = Inf
    numy, numx = 1, num_PSFs
    for factor in factors
        other_factor = num_PSFs ÷ factor
        diff = abs(factor - other_factor)
        if diff < best_diff
            best_diff = diff
            numy, numx = min(factor, other_factor), max(factor, other_factor)
        end
    end
    numy, numx
end

unitless_z_to_meters(z, php) = z * php.wavcen / 10^6

# TODO: convert z coordinates to meters (?) actually: think i'm going to leave unitless
function plot_PSFs_at_z(PSFs_at_z, zcoord, freqs; figsize_x = DEFAULT_FIGSIZE_X, figsize_y = DEFAULT_FIGSIZE_Y, fontsize = DEFAULT_FONTSIZE, cmap = "viridis", savefile = "", vmin = nothing, vmax = nothing, extra_title = "", log_scale = true)
    matplotlib.rcParams["font.size"] = fontsize
    num_PSFs = length(PSFs_at_z)
    numy, numx = compute_PSF_grid_dimensions(num_PSFs)
    if isnothing(vmin) && isnothing(vmax)
        vmin = minimum([minimum(PSF) for PSF in PSFs_at_z])
        vmax = maximum([maximum(PSF) for PSF in PSFs_at_z])
    end

    fig, axes = subplots(numy, numx, figsize=(numx*figsize_x, numy*figsize_y), constrained_layout=true)
    
    im = nothing
    for (i, PSF) in enumerate(PSFs_at_z)
        if num_PSFs == 1
            ax = axes
        elseif numy == 1 || numx == 1
            ax = axes[i-1]
        else
            row = (i-1) ÷ numx
            col = (i-1) % numx
            ax = axes[row, col]
        end
        norm = log_scale ? matplotlib.colors.LogNorm(vmin=vmin, vmax=vmax) : nothing
        im = ax.imshow(PSF, norm=norm, cmap=cmap)
        ax.axis("off")
        ax.set_title(L"\nu = %$(round(freqs[i],digits=2))", fontsize = fontsize)
    end
    
    cbar = fig.colorbar(im, ax=axes, location="right", shrink=0.9)
    fig.text(0.5, 1.05, "z = $zcoord $(extra_title)", ha="center", va="top", transform=fig.transFigure, fontsize = fontsize)
    if !isempty(savefile)
        fig.savefig(savefile, bbox_inches="tight")
    end
    plotclose()
    return fig, axes
end

# All PSFs (every z-coordinate x every frequency) in one grid -- z as rows, frequency as columns --
# rather than plot_PSFs_at_z's one-file-per-z. Labels only the outer edge (frequency along the top
# row, z along the left column) so label clutter grows with rows+columns, not rows*columns, as the
# grid gets larger. PSFs: a Matrix{Matrix} indexed [iF, iZ] (gather_PSFs_distributed's shape,
# src/forward_distributed.jl). vmin/vmax: pass explicitly (not left to auto-compute per call) when
# comparing two such grids against each other, e.g. initial vs. final state, so they share one
# color scale.
function plot_PSFs_grid(PSFs, PSF_zcoords, freqs; figsize_x = DEFAULT_FIGSIZE_X, figsize_y = DEFAULT_FIGSIZE_Y, fontsize = DEFAULT_FONTSIZE, cmap = "viridis", savefile = "", vmin = nothing, vmax = nothing, extra_title = "", log_scale = true)
    matplotlib.rcParams["font.size"] = fontsize
    nF = length(freqs)
    nZ = length(PSF_zcoords)
    if isnothing(vmin) && isnothing(vmax)
        vmin = minimum(minimum(PSF) for PSF in PSFs)
        vmax = maximum(maximum(PSF) for PSF in PSFs)
    end

    fig, axes = subplots(nZ, nF, figsize=(nF*figsize_x, nZ*figsize_y), constrained_layout=true)
    norm = log_scale ? matplotlib.colors.LogNorm(vmin=vmin, vmax=vmax) : nothing

    im = nothing
    for iZ in 1:nZ, iF in 1:nF
        ax = if nZ == 1 && nF == 1
            axes
        elseif nZ == 1
            axes[iF-1]
        elseif nF == 1
            axes[iZ-1]
        else
            axes[iZ-1, iF-1]
        end
        im = ax.imshow(PSFs[iF, iZ], norm=norm, cmap=cmap)
        ax.axis("off")
        iZ == 1 && ax.set_title(L"\nu = %$(round(freqs[iF],digits=4))", fontsize = fontsize)
        iF == 1 && ax.text(-0.1, 0.5, "z = $(PSF_zcoords[iZ])", transform=ax.transAxes,
            ha="right", va="center", fontsize = fontsize, rotation = 90)
    end

    cbar = fig.colorbar(im, ax=axes, location="right", shrink=0.9)
    fig.text(0.5, 1.02, extra_title, ha="center", va="top", transform=fig.transFigure, fontsize = fontsize + 2)
    if !isempty(savefile)
        fig.savefig(savefile, bbox_inches="tight")
    end
    plotclose()
    return fig, axes
end

function plot_object(object; figsize_x = DEFAULT_FIGSIZE_X,
                                     figsize_y = DEFAULT_FIGSIZE_Y,
                                     fontsize = 10)
    matplotlib.rcParams["font.size"] = fontsize
    fig, ax = subplots(2, 1, figsize=(figsize_x, 2*figsize_y))
    im0 = ax[0].imshow(object.Tmap, cmap = "magma")
    cbar = fig.colorbar(im0, ax=ax[0], label="T (Kelvin)")
    ax[0].set_title(L"$T(x,y)$")
    ax[0].axis("off")

    im1 = ax[1].imshow(object.zmap, cmap = ColorMap(colorschemes[:devon].colors))
    cbar = fig.colorbar(im1, ax=ax[1], label="z (unitless)")
    ax[1].set_title(L"$z(x,y)$")
    ax[1].axis("off")

    fig.tight_layout()
    plotclose()
    return fig, ax
end

function image_axis!(ax)
    ax.set_xticks(Float64[])
    ax.set_yticks(Float64[])
end

# noisy_image/image_opt: the actual (noisy) measurement the reconstruction was fit against, and the
# noiseless image make_image_from_3D_distributed forms from object_opt -- i.e. exactly the two
# quantities reconstruction_objective_distributed's data-misfit term compares (src/forward_distributed.jl):
# error_image = sum((image .- noisy_image) .^ 2), evaluated there at a general trial object and here
# at the optimum object_opt. The third row's error panel is that same squared difference, so its
# displayed sum is exactly the data-misfit component of L at object_opt (not the regularization
# terms, which depend on α/β and T_background/z_middle rather than only on the images).
function plot_reconstruction_results(object, object_opt, noisy_image, image_opt;
                                     figsize_x = DEFAULT_FIGSIZE_X,
                                     figsize_y = DEFAULT_FIGSIZE_Y,
                                     fontsize = 10,
                                     extra_title = "",
                                     savefile = "")

    matplotlib.rcParams["font.size"] = fontsize
    fig, ax = subplots(3, 3, figsize=(3*figsize_x, 3*figsize_y))

    Tmin = minimum(object.Tmap)
    Tmax = maximum(object.Tmap)
    zmin = minimum(object.zmap)
    zmax = maximum(object.zmap)

    im00 = ax[0,0].imshow(object.Tmap, cmap = "magma", vmin = Tmin, vmax = Tmax)
    ax[0,0].set_title(L"$T(x,y)$ [ground truth]")
    fig.colorbar(im00, ax=ax[0,0], label="T (Kelvin)")
    image_axis!(ax[0,0])

    im10 = ax[1,0].imshow(object.zmap, cmap = ColorMap(colorschemes[:devon].colors), vmin = zmin, vmax = zmax)
    ax[1,0].set_title(L"$z(x,y)$ [ground truth]")
    fig.colorbar(im10, ax=ax[1,0], label="z (unitless)")
    image_axis!(ax[1,0])

    im01 = ax[0,1].imshow(object_opt.Tmap, cmap = "magma", vmin = Tmin, vmax = Tmax)
    ax[0,1].set_title(L"$T_{est}(x,y)$ [reconstrcted]")
    fig.colorbar(im01, ax=ax[0,1], label="T (Kelvin)")
    image_axis!(ax[0,1])

    im11 = ax[1,1].imshow(object_opt.zmap, cmap = ColorMap(colorschemes[:devon].colors), vmin = zmin, vmax = zmax)
    ax[1,1].set_title(L"$z_{est}(x,y)$ [reconstructed]")
    fig.colorbar(im11, ax=ax[1,1], label="z (unitless)")
    image_axis!(ax[1,1])

    # per-pixel signed relative error, as a percentage of the true value at that pixel -- safe
    # here since neither Tmap nor zmap ever approaches zero (both are generated with lb/ub bounds
    # bracketed away from 0; see e.g. UniformlyRandomObject/GaussianObject, src/prepare.jl).
    error_T = 100 .* (object_opt.Tmap .- object.Tmap) ./ object.Tmap
    error_z = 100 .* (object_opt.zmap .- object.zmap) ./ object.zmap

    # relative L2 error -- ||opt - true|| / ||true||, one shared scalar per map (not a pointwise
    # ratio at each pixel like error_T/error_z above). relerr_T^2 + relerr_z^2 is exactly
    # L_reconstruction_error (src/optimize.jl) -- the actual scalar the reconstruction and the
    # outer bilevel objective are built around.
    relerr_T = norm(object_opt.Tmap .- object.Tmap) / norm(object.Tmap)
    relerr_z = norm(object_opt.zmap .- object.zmap) / norm(object.zmap)

    elim_T = maximum(abs, error_T)
    im02 = ax[0,2].imshow(error_T, cmap = "RdBu", vmin = -elim_T, vmax = elim_T)
    ax[0,2].set_title("per-pixel relative error (%)\nrelative L2 error: $(round(100*relerr_T, digits=2))%")
    fig.colorbar(im02, ax=ax[0,2], label="%")
    image_axis!(ax[0,2])

    elim_z = maximum(abs, error_z)
    im12 = ax[1,2].imshow(error_z, cmap = "RdBu", vmin = -elim_z, vmax = elim_z)
    ax[1,2].set_title("per-pixel relative error (%)\nrelative L2 error: $(round(100*relerr_z, digits=2))%")
    fig.colorbar(im12, ax=ax[1,2], label="%")
    image_axis!(ax[1,2])

    # formed-image comparison: noisy_image is the actual data the reconstruction was fit against;
    # image_opt is the noiseless image make_image_from_3D_distributed forms from object_opt. Shared
    # color scale between the two (like Tmin/Tmax, zmin/zmax above) so they're visually comparable.
    image_min = min(minimum(noisy_image), minimum(image_opt))
    image_max = max(maximum(noisy_image), maximum(image_opt))

    im20 = ax[2,0].imshow(noisy_image, cmap = "viridis", vmin = image_min, vmax = image_max)
    ax[2,0].set_title(L"$I_{meas}(x,y)$ [measured, noisy]")
    fig.colorbar(im20, ax=ax[2,0], label="intensity")
    image_axis!(ax[2,0])

    im21 = ax[2,1].imshow(image_opt, cmap = "viridis", vmin = image_min, vmax = image_max)
    ax[2,1].set_title(L"$I_{pred}(x,y)$ [from reconstructed object]")
    fig.colorbar(im21, ax=ax[2,1], label="intensity")
    image_axis!(ax[2,1])

    # (I_pred - I_meas)^2 is exactly the per-pixel summand of reconstruction_objective_distributed's
    # data-misfit term (src/forward_distributed.jl) -- its sum here is that term's actual value at
    # object_opt, not merely "an" error metric.
    squared_error_image = (image_opt .- noisy_image) .^ 2
    data_misfit = sum(squared_error_image)
    im22 = ax[2,2].imshow(squared_error_image, cmap = "viridis")
    ax[2,2].set_title(L"$(I_{pred} - I_{meas})^2$" * "\ndata-misfit term: $(round(data_misfit, sigdigits=4))")
    fig.colorbar(im22, ax=ax[2,2], label="intensity²")
    image_axis!(ax[2,2])

    fig.text(0.5, 1.05, "$(extra_title)", ha="center", va="top", transform=fig.transFigure, fontsize = fontsize + 2)
    fig.tight_layout()
    if !isempty(savefile)
        fig.savefig(savefile, bbox_inches="tight")
    end
    plotclose()
    return fig, ax
end

function plot_image(image, imghp; figsize_x = DEFAULT_FIGSIZE_X, figsize_y = DEFAULT_FIGSIZE_Y, fontsize = DEFAULT_FONTSIZE, scale_image_to_object = false, extra_title = "")
    matplotlib.rcParams["font.size"] = fontsize
    image_scale_factor = scale_image_to_object ? imghp.imgN / imghp.objN : 1
    fig, ax = subplots(1, 1, figsize=(image_scale_factor*figsize_x, image_scale_factor*figsize_y))

    im = ax.imshow(image)
    ax.set_title("Image $(extra_title)")
    ax.axis("off")
    cbar = fig.colorbar(im, ax=ax, cmap = "viridis")

    fig.tight_layout()
    plotclose()
    return fig, ax
end

# The mosaic image M (NaN in the gaps) and its layout, shared by plot_PSFs_mosaic and
# PSFs_mosaic_vrange.
function _mosaic_layout(PSFs, PSF_zcoords, freqs, php; crop, bin, normalize, center)
    nF, nZ = size(PSFs)
    N = size(PSFs[1], 1)
    dist_m = [-z * php.wavcen / 1e6 for z in PSF_zcoords]
    λ_μm = [php.wavcen / f for f in freqs]
    pz, pf = sortperm(dist_m), sortperm(λ_μm)
    cw = min(crop, N)                                # crop window, in PSF pixels
    i0, j0 = center === nothing ? Tuple(argmax(sum(PSFs))) : center
    r0 = clamp(i0 - cw ÷ 2, 1, N - cw + 1)
    s0 = clamp(j0 - cw ÷ 2, 1, N - cw + 1)
    c = cw ÷ bin                                     # panel size, in plotted pixels
    gap = c >= 30 ? 4 : 2
    blockavg(A) = bin == 1 ? A : [sum(@view A[(i-1)*bin+1:i*bin, (j-1)*bin+1:j*bin]) / bin^2 for i in 1:c, j in 1:c]
    M = fill(NaN, nF * (c + gap) - gap, nZ * (c + gap) - gap)
    for (a, iF) in enumerate(pf), (b, iZ) in enumerate(pz)
        A = PSFs[iF, iZ]
        normalize && (A = A ./ sum(A))
        M[(a-1)*(c+gap)+1:(a-1)*(c+gap)+c, (b-1)*(c+gap)+1:(b-1)*(c+gap)+c] = blockavg(A[r0:r0+cw-1, s0:s0+cw-1])
    end
    (; M, c, gap, cw, N, nF, nZ, λ_μm, dist_m, pf, pz)
end

function _mosaic_auto_range(vals, log_scale, max_decades)
    vmax = maximum(vals)
    log_scale || return (0.0, vmax)
    vmin = max(quantile(filter(>(0), vals), 0.01), vmax / 10.0^max_decades)
    vmin < vmax || (vmin = vmax / 10)
    (vmin, vmax)
end

# One color range for several mosaics drawn with the same view settings (e.g. a run's initial and
# final PSFs), chosen the way plot_PSFs_mosaic chooses its own but over all of their shown values.
# Pass it to each plot_PSFs_mosaic call as vrange, with the same center.
function PSFs_mosaic_vrange(PSF_sets, PSF_zcoords, freqs, php; crop = 48, bin = 1, normalize = false, log_scale = false,
                            max_decades = 6, center = nothing)
    vals = reduce(vcat, [filter(!isnan, _mosaic_layout(P, PSF_zcoords, freqs, php; crop, bin, normalize, center).M) for P in PSF_sets])
    _mosaic_auto_range(vals, log_scale, max_decades)
end

# Every PSF of a lens (all wavelengths × all depths) in one figure, wavelength down the rows and
# object distance across the columns (both sorted ascending), on one shared color scale. Drawn as
# a single mosaic image rather than hundreds of axes, so it stays readable and fast even for
# 41 × 65 PSFs. PSFs: the nF × nZ Matrix{Matrix} of gpu_PSFs_grid.
#   crop       each panel is a crop×crop window around the focal spot (the brightest pixel of the
#              summed PSFs, the same window for every panel); crop >= the PSF size shows the full frame
#   bin        average bin×bin pixel blocks after cropping (e.g. 4 for a full-frame overview, so the
#              figure stays a few MB); 1 = every pixel
#   normalize  true: divide each PSF by its own (full-frame) total first -- shape only; false: raw
#              values -- shape and brightness
#   log_scale  log10 color scale, from the 1st percentile of the shown values (but at most
#              max_decades below the maximum) up to the maximum; false: linear from 0
#   center     (row, col) the crop window is centred on (default: the brightest pixel of the summed
#              PSFs) -- pass the same one to plots that should show the same region
#   vrange     (vmin, vmax) color range in PSF units (default: chosen from these PSFs as above) --
#              e.g. from PSFs_mosaic_vrange, to put several mosaics on one shared scale
# The view (crop / full frame, binning, scale) is always added as a second title line.
function plot_PSFs_mosaic(PSFs, PSF_zcoords, freqs, php; crop = 48, bin = 1, normalize = false, log_scale = false,
                          max_decades = 6, center = nothing, vrange = nothing, title = "", savefile = "")
    (; M, c, gap, cw, N, nF, nZ, λ_μm, dist_m, pf, pz) = _mosaic_layout(PSFs, PSF_zcoords, freqs, php; crop, bin, normalize, center)
    vmin, vmax = vrange === nothing ? _mosaic_auto_range(filter(!isnan, M), log_scale, max_decades) : vrange
    if log_scale
        M = map(x -> isnan(x) ? NaN : log10(max(x, vmin)), M)
        vmin, vmax = log10(vmin), log10(vmax)
    end
    panel = 0.28 * c / 16                       # inches per panel
    fig, ax = subplots(figsize = (max(4.0, nZ * panel) + 2.5, max(3.0, nF * panel) + 1.5))
    cmap = get_cmap("inferno").copy(); cmap.set_bad("white")
    im = ax.imshow(M, cmap = cmap, vmin = vmin, vmax = vmax, interpolation = "nearest")
    centers(n) = [(k - 1) * (c + gap) + (c - 1) / 2 for k in 1:n]
    zstep = max(1, cld(nZ, 25)); fstep = max(1, cld(nF, 45))  # thin the tick labels for big grids
    ax.set_yticks(centers(nF)[1:fstep:end]); ax.set_yticklabels([string(round(l, digits = 3)) for l in λ_μm[pf][1:fstep:end]])
    ax.set_xticks(centers(nZ)[1:zstep:end]); ax.set_xticklabels([string(round(z, sigdigits = 3)) for z in dist_m[pz][1:zstep:end]], rotation = 90)
    ax.xaxis.tick_top(); ax.xaxis.set_label_position("top")
    ax.set_xlabel("object distance (m)"); ax.set_ylabel("λ (μm)")
    ax.tick_params(length = 0)
    for sp in ("top", "right", "bottom", "left"); ax.spines[sp].set_visible(false); end
    quantity = normalize ? "fraction of PSF energy per pixel" : "raw PSF value"
    bin > 1 && (quantity *= " ($(bin)×$(bin)-pixel average)")
    fig.colorbar(im, ax = ax, shrink = 0.5, pad = 0.02, label = log_scale ? "log10($quantity)" : quantity)
    view = (cw >= N ? "full frame, $(N)×$(N) px" : "$(cw)×$(cw) px around the focal spot") *
           (bin > 1 ? ", shown $(bin)×$(bin)-averaged" : "") * (log_scale ? ", log color scale" : ", linear color scale")
    ax.set_title(isempty(title) ? view : "$title\n$view", pad = 40)
    isempty(savefile) || fig.savefig(savefile, dpi = 150, bbox_inches = "tight")
    plotclose()
    nothing
end
