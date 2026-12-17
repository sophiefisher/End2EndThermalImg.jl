# Julia port of NLopt 2.10's LD_MMA (nlopt/src/algs/mma/mma.c, the CCSA variant of Svanberg's
# MMA from his 2002 paper, with the defaults set in nlopt/src/api/optimize.c), written over
# generic arrays so the per-variable work runs wherever x lives: on the GPU for a CuArray x.
#
# Why: NLopt's MMA solves each convex approximation through its m-dimensional dual (one
# multiplier per constraint), and NLopt solves that dual with a nested MMA run whose every
# function evaluation (dual_func below) loops over all n design variables and all m constraints
# -- O(n*m) on the CPU, single-threaded. At n = 2048^2, m = 41 that is ~2.8 s per dual evaluation
# and 70-400 of them per design evaluation. Here dual_func is four matrix-vector products with the
# n x m constraint-gradient matrix plus a few element-wise passes, all on x's device; the nested
# dual MMA itself (m variables) runs on the CPU, as do every m-length quantity.
#
# The algorithm, its constants and its stopping tests follow mma.c and optimize.c line for line
# (variable names kept). Differences: sums are taken in a different order (matrix-vector
# products and reductions instead of C's sequential loops), so results agree with NLopt to
# rounding, not bit for bit; constraints returning NaN (NLopt's "inactive constraint" hidden
# feature) are rejected with an error rather than supported; there is no maxtime and no forced
# stop.
#
# Conventions: minimizes f(x) subject to fc_i(x) <= tol_i, lb <= x <= ub.
#   f(x, grad)         -> value; writes ∂f/∂x into grad (same array type as x)
#   fc(vals, jac, x)   -> nothing; writes the m constraint values into vals (a host Vector) and
#                         their gradients into the columns of jac (n x m, x's array type):
#                         jac[:, i] = ∂fc_i/∂x (NLopt.jl's layout)

const MMA_RHOMIN = 1e-5

# State of mma.c's dual_data, plus device work buffers.
mutable struct _MMADual{V<:AbstractVector{Float64}, M<:AbstractMatrix{Float64}}
    count::Int
    x::V; lb::V; ub::V; sigma::V; dfdx::V; absdfdx::V
    dfcdx::M; absdfcdx::M                  # n x m, and its element-wise absolute value
    fval::Float64; rho::Float64
    fcval::Vector{Float64}; rhoc::Vector{Float64}
    xcur::V
    gval::Float64; wval::Float64; gcval::Vector{Float64}
    # work buffers
    yd::V                                  # y on x's device (length m)
    u::V; v::V                             # dfcdx * y, |dfcdx| * y
    A::V; B::V; Q::V                       # σ² dx / (σ² - dx²), σ dx² / (σ² - dx²), dx² / (σ² - dx²)
    gA::V; gB::V                           # dfcdx' A, |dfcdx|' B (length m)
end

# xcur[j] for multipliers y: the closed-form minimizer of the separable approximation (mma.c's
# quadratic-equation solution), clamped to the bounds and to 0.9 σ of x; σ == 0 keeps x.
@inline function _mma_xcur(x, lb, ub, σ, dfdx, u, v, rho, ry)
    σ == 0 && return x
    U = (dfdx + u) * σ^2
    V = abs(dfdx) * σ + 0.5 * rho + σ * v + ry
    dx = (U / V) / (-1 - sqrt(abs(1 - (U / (V * σ))^2)))
    xc = x + dx
    if xc > ub
        xc = ub
    elseif xc < lb
        xc = lb
    end
    if xc > x + 0.9σ
        xc = x + 0.9σ
    elseif xc < x - 0.9σ
        xc = x - 0.9σ
    end
    xc
end

# mma.c's dual_func: the negated dual function at multipliers y (host vector, length m) and, if
# grad !== nothing, its gradient -gcval. Also sets d.xcur, d.gval, d.wval, d.gcval.
function _mma_dual_func!(d::_MMADual, y::AbstractVector{Float64}, grad)
    d.count += 1
    m = length(y)
    if m > 0
        copyto!(d.yd, y)
        mul!(d.u, d.dfcdx, d.yd)
        mul!(d.v, d.absdfcdx, d.yd)
    end
    ry = m > 0 ? 0.5 * dot(d.rhoc, y) : 0.0
    rho = d.rho
    if m > 0
        d.xcur .= _mma_xcur.(d.x, d.lb, d.ub, d.sigma, d.dfdx, d.u, d.v, rho, ry)
    else
        d.xcur .= _mma_xcur.(d.x, d.lb, d.ub, d.sigma, d.dfdx, 0.0, 0.0, rho, ry)
    end
    # per-variable terms of the approximations at dx = xcur - x (zero where σ == 0)
    d.Q .= ifelse.(d.sigma .== 0, 0.0, (d.xcur .- d.x) .^ 2 ./ (d.sigma .^ 2 .- (d.xcur .- d.x) .^ 2))
    d.A .= ifelse.(d.sigma .== 0, 0.0, d.sigma .^ 2 .* (d.xcur .- d.x) ./ (d.sigma .^ 2 .- (d.xcur .- d.x) .^ 2))
    d.B .= d.sigma .* d.Q
    sumQ = sum(d.Q)
    d.wval = 0.5 * sumQ
    d.gval = d.fval + dot(d.dfdx, d.A) + dot(d.absdfdx, d.B) + 0.5 * rho * sumQ
    for i in 1:m
        d.gcval[i] = isnan(d.fcval[i]) ? 0.0 : d.fcval[i]
    end
    if m > 0
        mul!(d.gA, transpose(d.dfcdx), d.A)
        mul!(d.gB, transpose(d.absdfcdx), d.B)
        gA, gB = Array(d.gA), Array(d.gB)
        for i in 1:m
            d.gcval[i] += gA[i] + gB[i] + 0.5 * d.rhoc[i] * sumQ
        end
    end
    # the dual function is the Lagrangian at xcur: gval + Σ y_i gcval_i (mma.c's val)
    val = d.gval + (m > 0 ? dot(y, d.gcval) : 0.0)
    if grad !== nothing
        grad .= .-d.gcval
    end
    -val
end

# optimize.c's stopping tests (nlopt/src/util/stop.c)
_mma_relstop(vold, vnew, reltol, abstol) =
    !isinf(vold) && (abs(vnew - vold) < abstol || abs(vnew - vold) < reltol * (abs(vnew) + abs(vold)) * 0.5 ||
                     (reltol > 0 && vnew == vold))

function _mma_stop_x(x, oldx, xtol_rel, xtol_abs)
    sum(abs, x .- oldx) < xtol_rel * sum(abs, x) && return true
    xtol_abs === nothing && return false
    all(abs.(x .- oldx) .< xtol_abs)
end

"""
    mma_minimize!(f, fc, m, x, lb, ub; kwargs...) -> (minf, x, ret, stats)

NLopt 2.10's `LD_MMA`, ported to Julia over generic arrays (see the comment at the top of
src/mma.jl). Minimizes `f` subject to the `m` constraints `fc` and `lb <= x <= ub`, starting from
and overwriting `x`. `ret` is a Symbol mirroring NLopt's return codes (`:MAXEVAL_REACHED`,
`:XTOL_REACHED`, `:FTOL_REACHED`, `:STOPVAL_REACHED`, `:SUCCESS`).

Keyword arguments, with NLopt's defaults: `maxeval = 0` (no limit), `xtol_rel = 0`,
`xtol_abs = nothing`, `ftol_rel = 0`, `ftol_abs = 0`, `stopval = -Inf`, `tol = zeros(m)` (the
constraint tolerances), `inner_maxeval = 0`, `rho_init = 1.0`, `dual_ftol_rel = 1e-14`,
`dual_ftol_abs = 0`, `dual_xtol_rel = 0`, `dual_xtol_abs = 0`, `dual_maxeval = 100000`,
`verbosity = 0` (> 0 prints mma.c's messages), and `on_dual` (called after every dual solve with
(dual evaluations, seconds)).

`stats` has the number of dual-function evaluations and the seconds of every dual solve.
"""
function mma_minimize!(f, fc, m::Integer, x::AbstractVector{Float64}, lb::AbstractVector{Float64}, ub::AbstractVector{Float64};
                       maxeval = 0, xtol_rel = 0.0, xtol_abs = nothing, ftol_rel = 0.0, ftol_abs = 0.0, stopval = -Inf,
                       tol = zeros(m), inner_maxeval = 0, rho_init = 1.0,
                       dual_ftol_rel = 1e-14, dual_ftol_abs = 0.0, dual_xtol_rel = 0.0, dual_xtol_abs = 0.0, dual_maxeval = 100000,
                       verbosity = 0, on_dual = nothing)
    n = length(x)
    (rho_init > 0 && isfinite(rho_init)) || throw(ArgumentError("rho_init must be positive and finite"))
    stats = (; dual_evaluations = Int[], dual_seconds = Float64[])
    if n == 0      # optimize.c's trivial case: no degrees of freedom
        return (f(x, similar(x, 0)), x, :SUCCESS, stats)
    end
    all(lb .<= x .<= ub) || throw(ArgumentError("x is outside the bounds"))
    verbose = verbosity
    nevals = 0
    ret = :SUCCESS

    sigma = similar(x); dfdx = similar(x); dfdx_cur = similar(x)
    xcur = similar(x); xprev = similar(x); xprevprev = similar(x)
    fcval = zeros(m); fcval_cur = zeros(m); rhoc = zeros(m); gcval = zeros(m)
    dual_lb = zeros(m); dual_ub = zeros(m); y = zeros(m)
    dfcdx = similar(x, n, m); dfcdx_cur = similar(x, n, m); absdfcdx = similar(x, n, m)

    sigma .= ifelse.(isinf.(ub) .| isinf.(lb), 1.0, 0.5 .* (ub .- lb))
    rho = Float64(rho_init)
    rhoc .= rho_init
    dual_lb .= 0.0; y .= 0.0; dual_ub .= Inf

    fcur = minf = f(x, dfdx)
    nevals += 1
    copyto!(xcur, x)

    feasible = true; infeasibility = 0.0
    if m > 0
        fc(fcval, dfcdx, x)
    end
    any(isnan, fcval) && error("mma_minimize!: a constraint returned NaN (NLopt's inactive-constraint feature is not supported)")
    for i in 1:m
        feasible = feasible && fcval[i] <= 0
        fcval[i] > infeasibility && (infeasibility = fcval[i])
    end
    # infeasible start: large finite bound on the multipliers (see mma.c)
    feasible || (dual_ub .= 1e40)

    d = _MMADual(0, x, lb, ub, sigma, dfdx, abs.(dfdx), dfcdx, absdfcdx, minf, rho, fcval, rhoc, xcur, 0.0, 0.0, gcval,
                 similar(x, m), similar(x), similar(x), similar(x), similar(x), similar(x), similar(x, m), similar(x, m))
    d.absdfcdx .= abs.(d.dfcdx)

    # the dual is minimized by a nested MMA over y (m variables, no constraints) with the settings
    # optimize.c gives NLopt's dual optimizer
    dual_f = (yy, grad) -> _mma_dual_func!(d, yy, grad)
    solve_dual! = function ()
        t0 = time()
        d.rho = rho; d.count = 0
        if m == 0
            dual_f(y, nothing)                    # optimize.c's n == 0 case for the dual optimizer
        else
            _, _, reti, _ = mma_minimize!(dual_f, nothing, 0, y, dual_lb, dual_ub;
                                          maxeval = dual_maxeval, ftol_rel = dual_ftol_rel, ftol_abs = dual_ftol_abs,
                                          xtol_rel = dual_xtol_rel, xtol_abs = dual_xtol_abs, stopval = -Inf)
            reti
        end
        dual_f(y, nothing)                        # evaluate final xcur etc.
        push!(stats.dual_evaluations, d.count); push!(stats.dual_seconds, time() - t0)
        on_dual === nothing || on_dual(d.count, time() - t0)
        if verbose > 0
            println("MMA dual converged in ", d.count, " iterations to g=", d.gval, ":")
            for i in 1:min(verbose, m)
                println("    MMA y[", i - 1, "]=", y[i], ", gc[", i - 1, "]=", d.gcval[i])
            end
        end
    end

    k = 0
    while true   # outer iterations
        inner_nevals = 0
        fprev = fcur
        if maxeval > 0 && nevals >= maxeval
            ret = :MAXEVAL_REACHED
        elseif feasible && minf < stopval
            ret = :STOPVAL_REACHED
        end
        ret == :SUCCESS || break
        (k += 1) > 1 && copyto!(xprevprev, xprev)
        copyto!(xprev, xcur)

        while true   # inner iterations
            solve_dual!()

            fcur = f(xcur, dfdx_cur)
            nevals += 1
            inner_nevals += 1
            feasible_cur = true; infeasibility_cur = 0.0
            inner_done = d.gval >= fcur
            m > 0 && fc(fcval_cur, dfcdx_cur, xcur)
            any(isnan, fcval_cur) && error("mma_minimize!: a constraint returned NaN (NLopt's inactive-constraint feature is not supported)")
            for i in 1:m
                feasible_cur = feasible_cur && fcval_cur[i] <= tol[i]
                inner_done = inner_done && d.gcval[i] >= fcval_cur[i]
                fcval_cur[i] > infeasibility_cur && (infeasibility_cur = fcval_cur[i])
            end
            inner_done = inner_done || (inner_maxeval > 0 && inner_nevals == inner_maxeval)

            if (fcur < minf && (inner_done || feasible_cur || !feasible)) || (!feasible && infeasibility_cur < infeasibility)
                verbose > 0 && !feasible_cur && println("MMA - using infeasible point?")
                d.fval = minf = fcur
                infeasibility = infeasibility_cur
                copyto!(fcval, fcval_cur)
                copyto!(x, xcur)
                copyto!(dfdx, dfdx_cur); d.absdfdx .= abs.(dfdx)
                # swap rather than copy the n x m gradients (the old ones are scratch from now on)
                dfcdx, dfcdx_cur = dfcdx_cur, dfcdx
                d.dfcdx = dfcdx
                d.absdfcdx .= abs.(dfcdx)
                if infeasibility_cur == 0
                    feasible || (dual_ub .= Inf)
                    feasible = true
                end
            end
            if maxeval > 0 && nevals >= maxeval
                ret = :MAXEVAL_REACHED
            elseif feasible && minf < stopval
                ret = :STOPVAL_REACHED
            end
            ret == :SUCCESS || @goto done

            inner_done && break

            fcur > d.gval && (rho = min(10rho, 1.1 * (rho + (fcur - d.gval) / d.wval)))
            for i in 1:m
                if fcval_cur[i] > d.gcval[i]
                    rhoc[i] = min(10rhoc[i], 1.1 * (rhoc[i] + (fcval_cur[i] - d.gcval[i]) / d.wval))
                end
            end
            if verbose > 0
                println("MMA inner iteration: rho -> ", rho)
                for i in 1:min(verbose, m)
                    println("                 MMA rhoc[", i - 1, "] -> ", rhoc[i])
                end
            end
        end

        _mma_relstop(fprev, fcur, ftol_rel, ftol_abs) && (ret = :FTOL_REACHED)
        _mma_stop_x(xcur, xprev, xtol_rel, xtol_abs) && (ret = :XTOL_REACHED)
        ret == :SUCCESS || break

        # update rho and sigma for iteration k+1
        rho = max(0.1rho, MMA_RHOMIN)
        verbose > 0 && println("MMA outer iteration: rho -> ", rho)
        rhoc .= max.(0.1 .* rhoc, MMA_RHOMIN)
        for i in 1:min(verbose, m)
            println("                 MMA rhoc[", i - 1, "] -> ", rhoc[i])
        end
        if k > 1
            sigma .= _mma_sigma_update.(sigma, xcur, xprev, xprevprev, lb, ub)
        end
    end
    @label done
    (minf, x, ret, stats)
end

@inline function _mma_sigma_update(σ, xcur, xprev, xprevprev, lb, ub)
    dx2 = (xcur - xprev) * (xprev - xprevprev)
    gam = dx2 < 0 ? 0.7 : (dx2 > 0 ? 1.2 : 1.0)
    σ *= gam
    if !isinf(ub) && !isinf(lb)
        σ = min(σ, 10 * (ub - lb))
        σ = max(σ, 0.01 * (ub - lb))
    end
    σ
end
