"""
    RiemannBasins — Basins of attraction of rational functions on the Riemann sphere

Package for visualising the basins of attraction of the discrete semi-flows
induced by iterating univariate rational functions on the augmented Riemann sphere

    P¹⁺(ℂ) = P¹(ℂ) ∪ {[0:0]}

where [0:0] is the *super-zero* point that absorbs computational indeterminations.

The sphere model used is the augmented unit sphere

    S²⁺ = S² ∪ {(0,0,0)},

connected to P¹⁺(ℂ) via the standard bijection arising from stereographic projection.

# References
- Hernández-Hernández, L.J. (2026). RiemannBasins: Basins of attraction of rational
  functions on the Riemann sphere. University of La Rioja.
"""
module RiemannBasins

using Polynomials          # v3+  — Polynomial(...) API
using Colors               # RGB, HSV, Lab color types
using Plots                # plotting backend
using Base64              # base64 encoding for HTML export
using PrecompileTools      # reduce TTFX

# ── Public API ─────────────────────────────────────────────────────────────────
export sphere_bijection,
       chordal_metric,
       fixed_points,
       okabe_ito_colors,
       grayscale_palette,
       basin_portrait,
       two_chart_portrait,
       animate_basins,
       basin_relief_3d,
       basin_relief_3d_makie,
       basin_portrait_pcycle,
       mandelbrot_portrait,
       basin_sphere_data,
       SphereBasinData,
       basin_measure,
       basin_sphere_portrait_3d,
       basin_sphere_portrait_html,
       basin_sphere_data_pcycle,
       basin_measure_pcycle

# ──────────────────────────────────────────────────────────────────────────────
# §1  Homogeneous coordinates and sphere model
# ──────────────────────────────────────────────────────────────────────────────

"""
    _homogeneous_normalize(twotuple, aproxprecision=15)

Return the *normalised* representative of the homogeneous point `[z:t]`
in `P¹⁺(ℂ)`.

The normalisation rule is:
- If both `|z|` and `|t|` are below `10^{-aproxprecision}`, return `(0, 0)` (super-zero).
- If `|z| ≤ |t|`, return `(z/t, 1)` (affine chart at `t=1`).
- Otherwise, return `(1, t/z)` (affine chart at `z=1`).
"""
function _homogeneous_normalize(
        twotuple::Tuple{Complex{Float64},Complex{Float64}},
        aproxprecision::Int64 = 15)

    tt1 = twotuple[1]
    tt2 = twotuple[2]
    tol = 1.0 / 10^aproxprecision

    if abs(tt1) < tol && abs(tt2) < tol
        return (complex(0.0), complex(0.0))
    elseif abs(tt1) <= abs(tt2)
        return (tt1 / tt2, complex(1.0))
    else
        return (complex(1.0), tt2 / tt1)
    end
end

"""
    sphere_bijection(twotuple, aproxprecision=8)

Map a homogeneous point `(z, t) ∈ P¹⁺(ℂ)` to its image in `S²⁺ ⊂ ℝ³` via
inverse stereographic projection.

    φ([z:t]) = ( Re(z̄t + t̄z) / (|t|²+|z|²),
                 Im(z̄t − t̄z) / (|t|²+|z|²),
                 (|z|²−|t|²) / (|t|²+|z|²) )

The super-zero `[0:0]` maps to the origin `(0,0,0)`.

# Returns
`Vector{Float64}` of length 3.
"""
function sphere_bijection(
        twotuple::Tuple{Complex{Float64},Complex{Float64}},
        aproxprecision::Int64 = 8)

    z = twotuple[1]; t = twotuple[2]
    tol = 1.0 / 10^aproxprecision

    if abs(z) < tol && abs(t) < tol
        return (0.0, 0.0, 0.0)
    end

    denom = abs2(t) + abs2(z)
    return (
        real(conj(z)*t + conj(t)*z) / denom,
        real(1im*(conj(z)*t - conj(t)*z)) / denom,
        real(-abs2(t) + abs2(z)) / denom
    )
end

"""
    chordal_metric(P, Q, aproxprecision=8)

Chordal (spherical) distance between two homogeneous points in `P¹⁺(ℂ)`,
computed as the Euclidean distance between their images in `S²⁺`.

Returns a `Float64` in `[0, √2]`.
"""
function chordal_metric(twotuple, twotuple1, aproxprecision::Int64 = 8)
    s = sphere_bijection(twotuple,  aproxprecision)
    t = sphere_bijection(twotuple1, aproxprecision)
    return sqrt((s[1]-t[1])^2 + (s[2]-t[2])^2 + (s[3]-t[3])^2)
end

# ──────────────────────────────────────────────────────────────────────────────
# §2  Homogeneous polynomial evaluation
# ──────────────────────────────────────────────────────────────────────────────

function _bivariate_poly(
        coefficientlist::Vector{Complex{Float64}},
        u::Complex{Float64},
        t::Complex{Float64},
        d::Int64)

    ff = coefficientlist[1] * t^d
    for i in 2:length(coefficientlist)
        ff += coefficientlist[i] * u^(i-1) * t^(d-i+1)
    end
    return ff
end

function _bivariate_poly(
        coefficientlist::Vector{T},
        u::Complex{Float64},
        t::Complex{Float64},
        d::Int64) where {T<:Number}
    return _bivariate_poly(ComplexF64.(coefficientlist), u, t, d)
end

# ──────────────────────────────────────────────────────────────────────────────
# §3  Rational map in homogeneous form
# ──────────────────────────────────────────────────────────────────────────────

function _pair_of_functions(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T}) where {T<:Number}

    d = max(length(coefficientlistnum), length(coefficientlistden)) - 1

    cnum = ComplexF64.(coefficientlistnum)
    cden = ComplexF64.(coefficientlistden)

    fff(u::Complex{Float64}, t::Complex{Float64}) =
        _bivariate_poly(cnum, u, t, d)
    ggg(u::Complex{Float64}, t::Complex{Float64}) =
        _bivariate_poly(cden, u, t, d)

    return fff, ggg
end

function _rational_function(hpair, twotuple, aproxprecision::Int64 = 8)
    cnew = hpair[1](twotuple[1], twotuple[2])
    dnew = hpair[2](twotuple[1], twotuple[2])
    return _homogeneous_normalize((cnew, dnew), aproxprecision)
end

# ──────────────────────────────────────────────────────────────────────────────
# §4  Fixed points
# ──────────────────────────────────────────────────────────────────────────────

"""
    fixed_points(coefficientlistnum, coefficientlistden, aproxprecision=8)

Find the fixed points of the rational map `f = p/q` on `P¹⁺(ℂ)`.

The finite fixed points satisfy `p(z) - z·q(z) = 0`; solved via the
companion-matrix eigenvalue method.  The points `∞ = [1:0]` and
`⊙ = [0:0]` are checked separately.

Coefficients are listed *constant term first*:
`[a₀, a₁, …, aₙ]` represents `a₀ + a₁z + … + aₙzⁿ`.

# Returns
`(superfixed, infixed, finitelist)` where
- `superfixed::Bool` — `true` if `[0:0]` is a fixed point.
- `infixed::Bool` — `true` if `∞` is a fixed point.
- `finitelist` — finite fixed points as normalised homogeneous pairs.
"""
function fixed_points(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T},
        aproxprecision::Int64 = 8) where {T<:Number}

    cnum = ComplexF64.(coefficientlistnum)
    cden = ComplexF64.(coefficientlistden)

    hpair = _pair_of_functions(cnum, cden)
    imsuper = _rational_function(hpair, (complex(0.0), complex(0.0)), aproxprecision)
    superfixed = (abs(imsuper[1]) < 1/10^aproxprecision &&
                  abs(imsuper[2]) < 1/10^aproxprecision)

    iminf = _rational_function(hpair, (complex(1.0), complex(0.0)), aproxprecision)
    tol = 1/10^aproxprecision
    infixed = (abs(iminf[2]) < tol)

    Polynumerator   = Polynomial(cnum)
    Polydenominator = Polynomial(cden)
    Polyx           = Polynomial([0.0+0.0im, 1.0+0.0im])

    lookingzeros = Polynumerator - Polydenominator * Polyx
    rawroots = roots(lookingzeros)

    finitelist = Tuple{Complex{Float64},Complex{Float64}}[]
    for r in rawroots
        push!(finitelist, _homogeneous_normalize((Complex{Float64}(r), complex(1.0)), aproxprecision))
    end

    return (superfixed, infixed, finitelist)
end

# ──────────────────────────────────────────────────────────────────────────────
# §5  Orbit iteration
# ──────────────────────────────────────────────────────────────────────────────

function _newstep(hpair, iter::Int64, iterprecision::Int64,
                  hpoint::Tuple{Complex{Float64},Complex{Float64}})

    tol = 1.0 / 10^iterprecision
    imagepoint = hpoint
    n = 0
    step = Inf          # chordal size of the last step

    for _ in 1:iter
        nextpoint = _rational_function(hpair, imagepoint)
        n += 1
        step = chordal_metric(imagepoint, nextpoint)
        if step < tol
            imagepoint = nextpoint
            break
        end
        imagepoint = nextpoint
    end

    return (imagepoint, n, step)
end

# ──────────────────────────────────────────────────────────────────────────────
# §6  Sampling grids
# ──────────────────────────────────────────────────────────────────────────────

# Chart 1: neighbourhood of 0
function _rectangle(
        xinterval::Tuple{Real,Real} = (-1.5, 1.5),
        yinterval::Tuple{Real,Real} = (-1.5, 1.5),
        expprecision::Int64 = 10)

    a, b = Float64(xinterval[1]), Float64(xinterval[2])
    c, d = Float64(yinterval[1]), Float64(yinterval[2])
    tol  = 1.0 / 2^expprecision

    return [(complex(r, im_val), complex(1.0))
            for im_val in d:-tol:c, r in a:tol:b]
end

# Chart 2: neighbourhood of ∞
function _rectangle_chart2(
        xinterval::Tuple{Real,Real} = (-1.5, 1.5),
        yinterval::Tuple{Real,Real} = (-1.5, 1.5),
        expprecision::Int64 = 8)

    n  = 2^expprecision
    rs = range(Float64(xinterval[1]), Float64(xinterval[2]), length=n)
    is = range(Float64(yinterval[1]), Float64(yinterval[2]), length=n)

    grid = Matrix{Tuple{Complex{Float64},Complex{Float64}}}(undef, n, n)
    for (j, re) in enumerate(rs), (i, im_val) in enumerate(is)
        grid[i,j] = (complex(1.0), complex(re, im_val))
    end
    return grid
end

# ──────────────────────────────────────────────────────────────────────────────
# §7  Classification helpers
# ──────────────────────────────────────────────────────────────────────────────

function _position_up_to_tolerance(fixedPointList::Vector, aproxprecision::Int64, twotuple)
    tol = 1.0 / 10^aproxprecision
    for (it, fp) in enumerate(fixedPointList)
        if chordal_metric(twotuple, fp, aproxprecision) < tol
            return it
        end
    end
    return 0
end


# ──────────────────────────────────────────────────────────────────────────────
# §7b  Certified trapping discs (stopping = :certified)
# ──────────────────────────────────────────────────────────────────────────────
#
# For an attracting fixed point z₀ of a map g (g = f, or g = f^p for a cycle
# point) we look, in the affine chart of z₀, for a radius ρ such that
#       |g(z) − z₀| ≤ κ |z − z₀|   on the disc |z − z₀| ≤ ρ,  κ = (1+|λ|)/2 < 1.
# Since h(z) = (g(z) − z₀)/(z − z₀) is holomorphic on the disc when it
# contains no pole of g, the maximum modulus principle reduces the check to
# the circle |z − z₀| = ρ, which is sampled.  Then g(D_ρ) ⊂ D_{κρ}, so every
# orbit entering D_ρ converges to z₀: classification no longer depends on a
# step-size tolerance.  (Certified up to the sampling of the circle; interval
# arithmetic would make it fully rigorous.)

struct TrapDisc
    first_chart :: Bool          # chart [u:1] (true) or [1:w] (false)
    centre      :: ComplexF64    # z₀ in that chart
    radius      :: Float64       # ρ (0 = no certified disc)
end

# The map g read in a chart: first chart u ↦ F(u,1)/G(u,1),
# second chart w ↦ G(1,w)/F(1,w).
function _chart_map(cn::Vector{ComplexF64}, cd::Vector{ComplexF64}, d::Int,
                    first_chart::Bool)
    one_c = complex(1.0)
    return first_chart ?
        (u -> _bivariate_poly(cn, u, one_c, d) / _bivariate_poly(cd, u, one_c, d)) :
        (w -> _bivariate_poly(cd, one_c, w, d) / _bivariate_poly(cn, one_c, w, d))
end

"""
    _trapping_disc(cnum, cden, fp; nsamp=512, rho_max=0.5, levels=40)

Certified trapping disc of the map `g = cnum/cden` at its fixed point `fp`
(a [`TrapDisc`](@ref); radius 0 if `fp` is not an attracting fixed point of
`g` or no disc is found).
"""
function _trapping_disc(cnum::Vector, cden::Vector,
                        fp::Tuple{<:Complex,<:Complex};
                        nsamp::Int = 512, rho_max::Float64 = 0.5,
                        levels::Int = 40)
    cn, cd, d = _pad_pair(cnum, cden)
    a, b = ComplexF64(fp[1]), ComplexF64(fp[2])
    first_chart = abs(b) >= abs(a)
    (abs(a) < 1e-14 && abs(b) < 1e-14) && return TrapDisc(true, 0im, 0.0)
    c0 = first_chart ? a / b : b / a
    g  = _chart_map(cn, cd, d, first_chart)
    abs(g(c0) - c0) > 1e-7 * (1 + abs(c0)) && return TrapDisc(first_chart, c0, 0.0)
    lam = abs(_multiplier_hom(cn, cd, d, (a, b)))
    lam >= 1 - 1e-12 && return TrapDisc(first_chart, c0, 0.0)
    κ = (1 + lam) / 2
    # poles of g in the chart: zeros of its denominator
    den_poly = first_chart ? Polynomial(cd) : Polynomial(reverse(cn))
    poles = degree(den_poly) >= 1 ? roots(den_poly) : ComplexF64[]
    dpole = isempty(poles) ? Inf : minimum(abs(z - c0) for z in poles)
    ρ = min(rho_max, 0.9 * dpole)
    θs = range(0, 2π; length = nsamp + 1)[1:end-1]
    for _ in 1:levels
        ok = all(θ -> abs(g(c0 + ρ * cis(θ)) - c0) <= κ * ρ, θs)
        ok && return TrapDisc(first_chart, c0, ρ)
        ρ /= 2
    end
    return TrapDisc(first_chart, c0, 0.0)
end

# Trapping discs for every point of `fp_list`, computed for the map num/den
# (pass the coefficients of f^p when the points are p-cycle points).
_trapping_discs(num, den, fp_list) =
    [_trapping_disc(num, den, fp) for fp in fp_list]

# Index of the first trapping disc containing the homogeneous point, or 0.
function _in_trap(traps::Vector{TrapDisc}, pt)
    z, t = pt
    for (k, tr) in enumerate(traps)
        tr.radius > 0 || continue
        if tr.first_chart
            abs(t) > 1e-300 || continue
            abs(z / t - tr.centre) < tr.radius && return k
        else
            abs(z) > 1e-300 || continue
            abs(t / z - tr.centre) < tr.radius && return k
        end
    end
    return 0
end

# Returns (pos, n_iterations, residual).  `residual` is the chordal size of
# the last iteration step (the quantity tested by the stopping criterion),
# which is what the smooth colouring needs: it decays like |λ|ⁿ (Kœnigs) or
# doubly exponentially (Böttcher) and makes the smooth count continuous.
function _position_iteration(
        fixedPointList::Vector,
        aproxprecision::Int64,
        iterprecision::Int64,
        twotuple,
        hpair,
        iter::Int64;
        traps::Union{Vector{TrapDisc},Nothing} = nothing)

    traps === nothing || return _position_iteration_certified(
        traps, iterprecision, twotuple, hpair, iter)

    imagepoint, n, step = _newstep(hpair, iter, iterprecision, twotuple)

    tol = 1.0 / 10^aproxprecision
    if abs(imagepoint[1]) < tol && abs(imagepoint[2]) < tol
        return (-1, n, 0.0)
    end

    residual = tol
    pos = 0
    for (it, fp) in enumerate(fixedPointList)
        r = chordal_metric(imagepoint, fp, aproxprecision)
        if r < tol
            pos = it
            residual = max(step, 1e-15)
            break
        end
    end
    return (pos, n, residual)
end

function _traps_for(stopping::Symbol, num, den, fp_list)
    stopping === :residual  && return nothing
    stopping === :certified && return _trapping_discs(num, den, fp_list)
    throw(ArgumentError("stopping must be :residual or :certified"))
end

# stopping = :certified.  A point is assigned to attractor k as soon as its
# orbit enters the certified trapping disc k.  Iteration then continues until
# the step size drops below 10^-iterprecision (or the budget is exhausted), so
# that n and the residual feed the smooth colouring exactly as in the
# :residual mode.  Points whose orbit never enters a disc get position 0.
function _position_iteration_certified(traps::Vector{TrapDisc},
                                       iterprecision::Int64, twotuple, hpair,
                                       iter::Int64)
    tol  = 1.0 / 10^iterprecision
    pt   = twotuple
    pos  = _in_trap(traps, pt)
    n    = 0
    step = Inf
    for _ in 1:iter
        nxt  = _rational_function(hpair, pt)
        n   += 1
        step = chordal_metric(pt, nxt)
        pt   = nxt
        pos == 0 && (pos = _in_trap(traps, pt))
        (pos > 0 && step < tol) && break
        (abs(pt[1]) < 1e-300 && abs(pt[2]) < 1e-300) && return (-1, n, 0.0)
    end
    return (pos, n, max(step, 1e-15))
end

# ──────────────────────────────────────────────────────────────────────────────
# §8  Basin computation (matrix form)
# ──────────────────────────────────────────────────────────────────────────────

# Returns (fixedPointList, positionMatrix, iterationMatrix, residualMatrix)
function _basin_matrices(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T},
        xinterval::Tuple{Real,Real} = (-1.5, 1.5),
        yinterval::Tuple{Real,Real} = (-1.5, 1.5),
        aproxprecision::Int64 = 8,
        iterprecision::Int64  = 8,
        iter::Int64           = 200,
        expprecision::Int64   = 8;
        stopping::Symbol      = :residual) where {T<:Number}

    hpair = _pair_of_functions(coefficientlistnum, coefficientlistden)
    _, _, finitelist = fixed_points(
        coefficientlistnum, coefficientlistden, aproxprecision)

    fixedPointList = copy(finitelist)
    push!(fixedPointList, (complex(1.0), complex(0.0)))   # ∞
    traps = _traps_for(stopping, coefficientlistnum, coefficientlistden,
                       fixedPointList)

    grid = _rectangle(xinterval, yinterval, expprecision)
    nrows, ncols = size(grid)

    positionMatrix  = zeros(Int64, nrows, ncols)
    iterationMatrix = zeros(Int64, nrows, ncols)
    residualMatrix  = zeros(Float64, nrows, ncols)

    Threads.@threads for j in 1:ncols
        for i in 1:nrows
            pos, n, res = _position_iteration(
                fixedPointList, aproxprecision, iterprecision,
                grid[i,j], hpair, iter; traps = traps)
            positionMatrix[i,j]  = pos
            iterationMatrix[i,j] = n
            residualMatrix[i,j]  = res
        end
    end

    return fixedPointList, positionMatrix, iterationMatrix, residualMatrix
end

# Generic helper for any pre-built grid
function _basin_matrices_from_grid(
        grid::Matrix,
        fixedPointList::Vector,
        hpair,
        aproxprecision::Int64,
        iterprecision::Int64,
        iter::Int64;
        traps::Union{Vector{TrapDisc},Nothing} = nothing)

    nrows, ncols = size(grid)
    positionMatrix  = zeros(Int64, nrows, ncols)
    iterationMatrix = zeros(Int64, nrows, ncols)
    residualMatrix  = zeros(Float64, nrows, ncols)

    Threads.@threads for j in 1:ncols
        for i in 1:nrows
            pos, n, res = _position_iteration(
                fixedPointList, aproxprecision, iterprecision,
                grid[i,j], hpair, iter; traps = traps)
            positionMatrix[i,j]  = pos
            iterationMatrix[i,j] = n
            residualMatrix[i,j]  = res
        end
    end
    return positionMatrix, iterationMatrix, residualMatrix
end

# ──────────────────────────────────────────────────────────────────────────────
# §9  Colour mapping
# ──────────────────────────────────────────────────────────────────────────────

"""
    okabe_ito_colors()

Return the 8-colour Okabe-Ito palette as a `Vector{RGB{Float64}}`.

Designed by Masataka Okabe & Kei Ito (2008) to remain distinguishable under
deuteranopia, protanopia, and tritanopia.

Order: black, orange, sky-blue, bluish-green, yellow, blue, vermilion,
reddish-purple.
"""
function okabe_ito_colors()::Vector{RGB{Float64}}
    return [
        RGB{Float64}(0.000, 0.000, 0.000),   # 1 black
        RGB{Float64}(0.902, 0.624, 0.000),   # 2 orange
        RGB{Float64}(0.337, 0.706, 0.914),   # 3 sky blue
        RGB{Float64}(0.000, 0.620, 0.451),   # 4 bluish green
        RGB{Float64}(0.941, 0.894, 0.259),   # 5 yellow
        RGB{Float64}(0.000, 0.447, 0.698),   # 6 blue
        RGB{Float64}(0.835, 0.369, 0.000),   # 7 vermilion
        RGB{Float64}(0.800, 0.475, 0.655),   # 8 reddish purple
    ]
end


"""
    grayscale_palette(n; L_min=40.0, L_max=85.0)

Return `n` pure-gray `RGB{Float64}` colours with CIE L* values evenly spaced
in `[L_min, L_max]` (C*=0, H*=0; a single colour at the midpoint when `n = 1`).
The defaults leave a clear perceptual gap above the black Julia-set entry (L*=0).  Intended as the base palette for the
`:grayscale` rendering mode, where basins must be distinguished without hue.

The black entry used for the Julia set is **not** included; `_build_colormap`
prepends it at index 1.
"""
function grayscale_palette(n::Int;
                           L_min::Float64 = 40.0,
                           L_max::Float64 = 85.0)::Vector{RGB{Float64}}
    @assert n >= 1 "grayscale_palette requires n ≥ 1"
    levels = n == 1 ? [0.5*(L_min + L_max)] :
                      range(L_min, L_max; length = n)
    return [begin
                rgb = convert(RGB{Float64}, Lab{Float64}(l, 0.0, 0.0))
                RGB{Float64}(clamp(red(rgb),   0.0, 1.0),
                             clamp(green(rgb), 0.0, 1.0),
                             clamp(blue(rgb),  0.0, 1.0))
            end for l in levels]
end

function _build_colormap(nfixed::Int64, gseed::RGB{Float64};
                         colorblind::Bool  = false,
                         palette::Symbol   = :lchab)
    # Resolve effective palette (colorblind kwarg kept for backward compat)
    eff_palette = colorblind ? :okabe : palette

    colors = Vector{RGB{Float64}}(undef, nfixed + 2)
    colors[1] = RGB{Float64}(0.0, 0.0, 0.0)   # class 0 → black (Julia set)

    if eff_palette == :okabe
        oi = okabe_ito_colors()
        for k in 1:nfixed+1
            idx = mod1(k + 1, length(oi))
            colors[k+1] = oi[idx]
        end

    elseif eff_palette == :grayscale
        grays = grayscale_palette(nfixed + 1)
        for k in 1:nfixed+1
            colors[k+1] = grays[k]
        end

    else  # :lchab (default)
        # Perceptually-uniform arc in LCHab space:
        # keep Lightness and Chroma from the seed; rotate Hue uniformly.
        # LCHab is the cylindrical form of CIE L*a*b*, so equal hue steps
        # look equal to the eye — unlike HSV, which is perceptually uneven.
        lch0 = convert(LCHab{Float64}, gseed)
        C0   = max(lch0.c, 40.0)   # guarantee vivid colours even for desaturated seeds
        for k in 1:nfixed+1
            hk  = mod(lch0.h + (k-1) * 360.0 / (nfixed + 1), 360.0)
            rgb = convert(RGB{Float64}, LCHab{Float64}(lch0.l, C0, hk))
            colors[k+1] = RGB{Float64}(
                clamp(red(rgb),   0.0, 1.0),
                clamp(green(rgb), 0.0, 1.0),
                clamp(blue(rgb),  0.0, 1.0))
        end
    end
    return colors
end

# Cyclic L* banding in CIE Lab space (colour-blind safe)
function _modulate_lab(color::RGB{Float64}, t_smooth::Float64,
                       maxiter::Float64; bands::Float64 = 6.0)::RGB{Float64}
    lab      = convert(Lab{Float64}, color)
    phase    = 2π * bands * t_smooth / maxiter
    l_cyclic = 0.5 + 0.5 * cos(phase)
    L_new    = clamp(lab.l * (0.50 + 0.50 * l_cyclic), 5.0, 100.0)
    rgb      = convert(RGB{Float64}, Lab{Float64}(L_new, lab.a, lab.b))
    return RGB{Float64}(
        clamp(red(rgb),   0.0, 1.0),
        clamp(green(rgb), 0.0, 1.0),
        clamp(blue(rgb),  0.0, 1.0))
end


# Additive L* banding for grayscale mode.
# Each basin already has a different base L*; here we add a small sinusoidal
# ripple (±delta_l) to show convergence speed without altering which gray tone
# identifies the basin.
function _modulate_gray(color::RGB{Float64}, t_smooth::Float64,
                        maxiter::Float64;
                        bands::Float64   = 6.0,
                        delta_l::Float64 = 8.0)::RGB{Float64}
    lab      = convert(Lab{Float64}, color)
    phase    = 2π * bands * t_smooth / maxiter
    delta    = delta_l * cos(phase)
    L_new    = clamp(lab.l + delta, 5.0, 100.0)
    rgb      = convert(RGB{Float64}, Lab{Float64}(L_new, 0.0, 0.0))
    return RGB{Float64}(
        clamp(red(rgb),   0.0, 1.0),
        clamp(green(rgb), 0.0, 1.0),
        clamp(blue(rgb),  0.0, 1.0))
end

# ──────────────────────────────────────────────────────────────────────────────
# §10  Rendering
# ──────────────────────────────────────────────────────────────────────────────

# ──────────────────────────────────────────────────────────────────────────────
# Convergence rates of attractors (Kœnigs / Böttcher) for smooth colouring
# ──────────────────────────────────────────────────────────────────────────────

# Local degree m of f at a superattracting fixed point `fp`, i.e. the order of
# f(z) - z₀ ~ a·(z - z₀)^m in the affine chart where |coordinate| ≤ 1.
# Estimated from two chordal distances at radii h₁ > h₂ (the ratio is chart- and
# metric-independent to leading order); clamped to [2, d].
function _local_degree(hpair, fp::Tuple{Complex{Float64},Complex{Float64}}, d::Int;
                       h1::Float64 = 5e-2, h2::Float64 = 5e-3)
    d < 2 && return 1
    u  = cis(0.3)                       # generic direction
    first_chart = abs(fp[2]) >= abs(fp[1])
    pert(h) = first_chart ? (fp[1] / fp[2] + h * u, complex(1.0)) :
                            (complex(1.0), fp[2] / fp[1] + h * u)
    base = _homogeneous_normalize(fp)
    r1 = chordal_metric(_rational_function(hpair, pert(h1), 15), base)
    r2 = chordal_metric(_rational_function(hpair, pert(h2), 15), base)
    (r1 <= 0 || r2 <= 0) && return d
    m = round(Int, log(r1 / r2) / log(h1 / h2))
    return clamp(m, 2, d)
end

# For each point of `fixedPointList` (assumed to be fixed points of the map
# given by `cnum`, `cden`), return `(absλ, m)`:
#   absλ — modulus of the multiplier, computed as the spherical derivative
#          (chart-independent at a fixed point);
#   m    — local degree if the point is superattracting (absλ < `super_tol`),
#          otherwise 1.
# By Kœnigs (Milnor, Thm. 6.1) orbits converge geometrically with ratio absλ
# when 0 < absλ < 1; by Böttcher (Thm. 6.7) they converge doubly
# exponentially with base m when absλ = 0.
function _attractor_rates(cnum::Vector, cden::Vector, fixedPointList::Vector;
                          super_tol::Float64 = 1e-6)
    cn  = ComplexF64.(cnum); cdn = ComplexF64.(cden)
    d   = max(length(cn), length(cdn)) - 1
    L   = d + 1
    cn  = vcat(cn,  zeros(ComplexF64, L - length(cn)))
    cdn = vcat(cdn, zeros(ComplexF64, L - length(cdn)))
    hpair = _pair_of_functions(cn, cdn)
    rates = Vector{Tuple{Float64,Int}}(undef, length(fixedPointList))
    for (k, fp) in enumerate(fixedPointList)
        fpn = (ComplexF64(fp[1]), ComplexF64(fp[2]))
        if abs(fpn[1]) < 1e-12 && abs(fpn[2]) < 1e-12
            rates[k] = (1.0, 1)            # super-zero [0:0]: no smoothing
            continue
        end
        fpn = _homogeneous_normalize(fpn)
        lam = _sph_deriv_hom(cn, cdn, d, fpn[1], fpn[2])
        m   = lam < super_tol ? _local_degree(hpair, fpn, d) : 1
        rates[k] = (lam, m)
    end
    return rates
end

# Fractional correction to the iteration count n of a pixel that stopped at
# chordal distance r < tol from its attractor (negative, in (-1, 0] up to a
# constant shift).  Continuous across the jumps of n.
#   superattracting, local degree m : -log(log r / log tol) / log m
#   attracting, 0 < |λ| < 1         : -log(tol / r) / log(1/|λ|)
#   otherwise (parabolic, unknown)  : 0
function _smooth_correction(r::Float64, tol::Float64, rate::Tuple{Float64,Int};
                            super_tol::Float64 = 1e-6)
    lam, m = rate
    r   = clamp(r, 1e-15, tol)
    tol = max(tol, 1e-15)
    if lam < super_tol && m >= 2
        return -log(log(r) / log(tol)) / log(m)
    elseif lam < 1.0 - 1e-6
        return -log(tol / r) / log(1.0 / lam)
    else
        return 0.0
    end
end

# Rates for the smooth colouring, or flat rates (no correction, integer
# iteration counts) when `smooth == false`.
_rates_or_flat(smooth::Bool, cnum, cden, fpl) =
    smooth ? _attractor_rates(cnum, cden, fpl) :
             fill((1.0, 1), length(fpl))

# Internal: builds the raw pixel matrix (used by both _render_basin_image and
# the GLMakie extension so neither has to duplicate the coloring logic).
function _build_basin_image_matrix(
        fixedPointList::Vector,
        positionMatrix::Matrix{Int64},
        iterationMatrix::Matrix{Int64},
        cmap::Vector{RGB{Float64}},
        colorstrategy::String;
        colorblind::Bool  = false,
        palette::Symbol   = :lchab,
        residualMatrix::Union{Matrix{Float64},Nothing} = nothing,
        rates::Union{Vector{Tuple{Float64,Int}},Nothing} = nothing,
        smooth::Bool = true,
        aproxprecision::Int64 = 8,
        bands::Float64 = 6.0)::Matrix{RGB{Float64}}

    eff_palette = colorblind ? :okabe : palette

    nrows, ncols = size(positionMatrix)
    maxiter = max(1, maximum(iterationMatrix))
    tol     = 1.0 / 10^aproxprecision

    img = Matrix{RGB{Float64}}(undef, nrows, ncols)
    for j in 1:ncols, i in 1:nrows
        pos = positionMatrix[i, j]
        nit = iterationMatrix[i, j]

        if colorstrategy == "iteration"
            v = nit / maxiter
            img[i,j] = RGB{Float64}(v, v, v)

        elseif colorstrategy == "positionfixedpoints"
            idx = (pos <= 0) ? 1 : min(pos + 1, length(cmap))
            img[i,j] = cmap[idx]

        else  # "positionplusiteration"
            idx  = (pos <= 0) ? 1 : min(pos + 1, length(cmap))
            base = cmap[idx]

            # Smooth iteration count.  With `rates` the correction follows the
            # actual convergence law of each attractor (Kœnigs: geometric with
            # ratio |λ|; Böttcher: doubly exponential with base m).  Without
            # `rates` it falls back to the quadratic case m = 2.
            if smooth && !isnothing(residualMatrix) && pos > 0
                r = max(residualMatrix[i,j], 1e-15)
                tol_c = max(tol, 1e-15)
                rate = (!isnothing(rates) && pos <= length(rates)) ?
                       rates[pos] : (0.0, 2)
                log_ratio = _smooth_correction(r, tol_c, rate)
                t_smooth = clamp(Float64(nit) + log_ratio, 0.0, Float64(maxiter))
            else
                t_smooth = Float64(nit)
            end

            if eff_palette == :grayscale
                # Additive L* ripple: each basin keeps its own gray level;
                # the ripple encodes convergence speed without shifting identity.
                img[i,j] = _modulate_gray(base, t_smooth, Float64(maxiter);
                                          bands=bands)
            else
                # LCHab / Okabe: multiplicative L* modulation keeps hue & chroma.
                img[i,j] = _modulate_lab(base, t_smooth, Float64(maxiter);
                                         bands=bands)
            end
        end
    end
    return img
end

function _render_basin_image(
        fixedPointList::Vector,
        positionMatrix::Matrix{Int64},
        iterationMatrix::Matrix{Int64},
        xinterval::Tuple{Real,Real},
        yinterval::Tuple{Real,Real},
        cmap::Vector{RGB{Float64}},
        colorstrategy::String,
        title::String;
        colorblind::Bool = false,
        palette::Symbol  = :lchab,
        residualMatrix::Union{Matrix{Float64},Nothing} = nothing,
        rates::Union{Vector{Tuple{Float64,Int}},Nothing} = nothing,
        smooth::Bool = true,
        aproxprecision::Int64 = 8,
        bands::Float64 = 6.0,
        figsize::Tuple{Int,Int} = (1200, 1200))

    nrows, ncols = size(positionMatrix)

    img = _build_basin_image_matrix(
        fixedPointList, positionMatrix, iterationMatrix,
        cmap, colorstrategy;
        colorblind     = colorblind,
        palette        = palette,
        residualMatrix = residualMatrix,
        rates          = rates,
        smooth         = smooth,
        aproxprecision = aproxprecision,
        bands          = bands)

    a, b = Float64(xinterval[1]), Float64(xinterval[2])
    c, d = Float64(yinterval[1]), Float64(yinterval[2])

    plt = plot(
        img,
        aspect_ratio = :equal,
        xlims = (1, ncols),
        ylims = (1, nrows),
        xticks = (
            range(1, ncols, length=5),
            string.(round.(range(a, b, length=5), digits=2))
        ),
        yticks = (
            range(1, nrows, length=5),
            string.(round.(range(d, c, length=5), digits=2))
        ),
        xlabel = "Re(z)",
        ylabel = "Im(z)",
        title  = title,
        legend = false,
        size   = figsize
    )
    return plt
end

# ──────────────────────────────────────────────────────────────────────────────
# §11  Public API
# ──────────────────────────────────────────────────────────────────────────────

"""
    basin_portrait(coefficientlistnum, coefficientlistden;
                   xinterval=(-1.5,1.5), yinterval=(-1.5,1.5),
                   aproxprecision=8, iterprecision=8, iter=200, expprecision=8,
                   bands=6.0, gseed=RGB(0.2,0.6,0.9),
                   colorstrategy="positionplusiteration",
                   colorblind=false, show_plot=true, savepath="")

Compute and display the basin portrait of the rational function `f = p/q`
on the Riemann sphere `P¹⁺(ℂ)`.

Coefficients are listed *constant term first* (same convention as `Polynomial`
in Polynomials.jl): `[a₀, a₁, …, aₙ]` represents `a₀ + a₁z + … + aₙzⁿ`.

# Arguments
- `coefficientlistnum` — numerator polynomial coefficients.
- `coefficientlistden` — denominator polynomial coefficients.
- `xinterval`, `yinterval` — real and imaginary axis extents (default `(-1.5, 1.5)`).
- `aproxprecision::Int64` — decimal digits for convergence detection (default `8`).
- `iterprecision::Int64` — convergence precision for orbit iteration (default `8`).
- `iter::Int64` — maximum number of orbit steps per pixel (default `200`).
- `expprecision::Int64` — grid resolution: `2^expprecision` points per side (default `8`).
- `bands::Float64` — number of cyclic lightness bands per attractor basin (default `6.0`);
  higher values give finer fractal ridges along iso-convergence curves.
- `smooth::Bool` — if `true` (default) the iteration count is made continuous
  using the convergence law of each attractor (Kœnigs: geometric with ratio
  |λ|; Böttcher: doubly exponential with base the local degree m), giving
  smooth bands along the level curves of the linearising coordinate.  If
  `false`, the raw integer iteration count is used: the bands are the exact
  regions {n(z) = k}, mathematically more transparent.
- `stopping::Symbol` — classification criterion.  `:residual` (default): a
  point is assigned to an attractor when its iteration step falls below
  `10^-iterprecision` and it lies within `10^-aproxprecision` of it.
  `:certified`: a point is assigned as soon as its orbit enters a certified
  trapping disc of the attractor (a disc D with f(D) ⊂ κD, κ < 1, checked via
  the maximum modulus principle), so the assignment does not depend on a
  tolerance and slow attractors (|λ| close to 1) are classified too.
- `gseed::RGB{Float64}` — seed colour for the basin palette (ignored when `colorblind=true`).
- `colorstrategy::String` — one of:
  - `"positionplusiteration"` (default): colour encodes attractor identity
    and convergence speed via smooth colouring and cyclic banding.
  - `"positionfixedpoints"`: flat colour per attractor.
  - `"iteration"`: greyscale proportional to iteration count.
- `colorblind::Bool` — use the Okabe-Ito palette (default `false`; kept for backward compat).
- `palette::Symbol` — colour mode: `:lchab` (default, perceptually-uniform hue arc), `:okabe`
  (Okabe-Ito, colorblind-safe), `:grayscale` (spaced gray levels, B&W-printable).
- `show_plot::Bool` — call `display` on the result (default `true`).
- `savepath::String` — if non-empty, save the plot to this file.

# Returns
`(fixedPointList, positionMatrix, iterationMatrix, plt)`.

# Example
```julia
using RiemannBasins
# Newton's method for z³ − 1:  f(z) = (2z³+1)/(3z²)
num = complex([1.0, 0.0, 0.0, 2.0])   # 1 + 0z + 0z² + 2z³
den = complex([0.0, 0.0, 3.0, 0.0])   # 0 + 0z + 3z² + 0z³
fps, pos, itr, plt = basin_portrait(num, den)
```
"""
# ──────────────────────────────────────────────────────────────────────────────
# §  Mandelbrot set  –  parameter portrait for the family z² + c
# ──────────────────────────────────────────────────────────────────────────────

"""
    mandelbrot_portrait(; re_range, im_range, n_re, n_im, maxiter, dpi,
                          marked_cs, title, show_plot, savepath)

Compute and display the Mandelbrot set for the quadratic family  z ↦ z² + c.

For each pixel c the orbit of the critical point 0 is iterated up to `maxiter`
steps.  Points for which the orbit does not escape (|z| ≤ 2) are coloured
near-black (inside M).  Exterior points are coloured using a perceptually
uniform LCH ramp based on the smooth escape-time (normalized iteration count),
consistent with the LCHab style used in `basin_portrait_pcycle`.

# Arguments
- `re_range`   – real-axis extent, default `(-2.5, 1.0)`
- `im_range`   – imaginary-axis extent, default `(-1.25, 1.25)`
- `n_re`       – horizontal pixel count, default `800`
- `n_im`       – vertical pixel count, default `600`
- `maxiter`    – maximum iterations, default `256`
- `dpi`        – plot resolution, default `150`
- `marked_cs`  – vector of `(c::ComplexF64, label::String)` pairs to overlay
                  as labelled yellow dots (the four canonical examples by default)
- `title`      – plot title
- `show_plot`  – display the plot interactively (default `true`)
- `savepath`   – if non-empty, save the figure to this path

# Examples
```julia
# Full default view with the four canonical c values marked
mandelbrot_portrait()

# Zoom into the main cardioid region, no marked points
mandelbrot_portrait(re_range=(-0.8, 0.4), im_range=(-0.65, 0.65),
                    marked_cs=[], n_re=1200, n_im=1200)

# High-resolution for a poster
mandelbrot_portrait(n_re=3000, n_im=2250, dpi=300,
                    savepath="poster_mandelbrot.png")
```
"""
function mandelbrot_portrait(;
        re_range   ::Tuple{Real,Real} = (-2.5,  1.0),
        im_range   ::Tuple{Real,Real} = (-1.25, 1.25),
        n_re       ::Int    = 800,
        n_im       ::Int    = 600,
        maxiter    ::Int    = 256,
        dpi        ::Int    = 150,
        marked_cs          = [
            (-1.0 + 0.0im,            "Basílica"),
            (-1.7549 + 0.0im,         "Airplane"),
            (-0.1226 + 0.7449im,      "Rabbit"),
            (-0.50434 + 0.56277im,    "Period-5"),
        ],
        title      ::String = "Mandelbrot set  –  z² + c",
        show_plot  ::Bool   = true,
        savepath   ::String = "")

    re_vals = LinRange(Float64(re_range[1]), Float64(re_range[2]), n_re)
    im_vals = LinRange(Float64(im_range[1]), Float64(im_range[2]), n_im)

    # ── 1. Iteration ─────────────────────────────────────────────────────────
    # nit[i,j] = smooth escape count for pixel (i row from top, j col)
    #          = NaN if inside M
    nit = fill(NaN, n_im, n_re)

    Threads.@threads for j in 1:n_re
        c = complex(re_vals[j], 0.0)   # will add im part per row
        for i in 1:n_im
            c_pix = complex(re_vals[j], im_vals[n_im + 1 - i])
            z     = zero(ComplexF64)
            for n in 1:maxiter
                z = z * z + c_pix
                if abs2(z) > 4.0
                    # Smooth (normalized) iteration count
                    nit[i, j] = n - log2(max(1.0, log2(abs(z))))
                    break
                end
            end
        end
    end

    # ── 2. Colour mapping ────────────────────────────────────────────────────
    # Interior  → near-black
    # Exterior  → LCHab  H=220° (blue), C=55, L ∈ [20,85] by escape speed
    inside_col = RGB{Float64}(0.04, 0.04, 0.10)

    ext_vals = filter(!isnan, vec(nit))
    mu_min   = isempty(ext_vals) ? 0.0 : minimum(ext_vals)
    mu_max   = isempty(ext_vals) ? 1.0 : maximum(ext_vals)
    mu_span  = max(mu_max - mu_min, 1e-9)

    img = Matrix{RGB{Float64}}(undef, n_im, n_re)
    for i in 1:n_im, j in 1:n_re
        if isnan(nit[i, j])
            img[i, j] = inside_col
        else
            t = clamp((nit[i, j] - mu_min) / mu_span, 0.0, 1.0)
            L = 85.0 - 65.0 * t^0.4   # 85 (fast escape) → 20 (slow)
            img[i, j] = convert(RGB{Float64}, LCHab(L, 55.0, 220.0))
        end
    end

    # ── 3. Base plot ─────────────────────────────────────────────────────────
    plt = plot(
        img,
        aspect_ratio = :equal,
        xlims = (1, n_re),
        ylims = (1, n_im),
        title  = title,
        xlabel = "Re(c)",
        ylabel = "Im(c)",
        dpi    = dpi,
        size   = (n_re, n_im);
        # Custom tick labels: convert pixel indices to coordinate values
        xticks = (
            range(1, n_re; length = 5),
            [string(round(v, digits=2)) for v in LinRange(Float64(re_range[1]), Float64(re_range[2]), 5)]
        ),
        yticks = (
            range(1, n_im; length = 5),
            [string(round(v, digits=2)) for v in LinRange(Float64(im_range[1]), Float64(im_range[2]), 5)]
        ),
    )

    # ── 4. Marked parameter values ───────────────────────────────────────────
    if !isempty(marked_cs)
        dot_color = RGB{Float64}(1.0, 0.85, 0.0)   # golden yellow

        px(re) = 1 + (Float64(re) - Float64(re_range[1])) /
                     (Float64(re_range[2]) - Float64(re_range[1])) * (n_re - 1)
        py(im) = n_im - (Float64(im) - Float64(im_range[1])) /
                        (Float64(im_range[2]) - Float64(im_range[1])) * (n_im - 1)

        xs = [px(real(c)) for (c, _) in marked_cs]
        ys = [py(imag(c)) for (c, _) in marked_cs]

        scatter!(plt, xs, ys;
            markersize  = 7,
            markercolor = dot_color,
            markerstrokecolor = :black,
            markerstrokewidth = 1.5,
            label       = "",
        )

        for ((c, lbl), x, y) in zip(marked_cs, xs, ys)
            # Place label above the dot
            annotate!(plt, x, y - 18,
                text(lbl, :white, :center, 9))
        end
    end

    show_plot && display(plt)
    isempty(savepath) || savefig(plt, savepath)
    return plt
end


function basin_portrait(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T};
        xinterval::Tuple{Real,Real} = (-1.5, 1.5),
        yinterval::Tuple{Real,Real} = (-1.5, 1.5),
        aproxprecision::Int64       = 8,
        iterprecision::Int64        = 8,
        iter::Int64                 = 200,
        expprecision::Int64         = 8,
        bands::Float64              = 6.0,
        smooth::Bool                = true,
        stopping::Symbol            = :residual,
        gseed::RGB{Float64}         = RGB{Float64}(0.2, 0.6, 0.9),
        colorstrategy::String       = "positionplusiteration",
        hue_band::Float64           = 25.0,
        show_plot::Bool             = true,
        colorblind::Bool            = false,
        palette::Symbol            = :lchab,
        figsize::Tuple{Int,Int}     = (1200, 1200),
        savepath::String            = "") where {T<:Number}

    fixedPointList, positionMatrix, iterationMatrix, residualMatrix =
        _basin_matrices(
            coefficientlistnum, coefficientlistden,
            xinterval, yinterval,
            aproxprecision, iterprecision, iter, expprecision;
            stopping = stopping)

    nfixed = length(fixedPointList)
    cmap   = _build_colormap(nfixed, gseed; colorblind=colorblind, palette=palette)

    plt = _render_basin_image(
        fixedPointList, positionMatrix, iterationMatrix,
        xinterval, yinterval, cmap, colorstrategy,
        "Basins of attraction";
        colorblind=colorblind,
        palette=palette,
        bands=bands,
        residualMatrix=residualMatrix,
        rates=_attractor_rates(coefficientlistnum, coefficientlistden, fixedPointList),
        smooth=smooth,
        aproxprecision=aproxprecision,
        figsize=figsize)

    show_plot && display(plt)
    isempty(savepath) || savefig(plt, savepath)

    return plt
end

"""
    two_chart_portrait(coefficientlistnum, coefficientlistden;
                       xinterval=(-1.5,1.5), yinterval=(-1.5,1.5),
                       aproxprecision=8, iterprecision=8, iter=200, expprecision=8,
                       bands=6.0, gseed=RGB(0.2,0.6,0.9),
                       colorstrategy="positionplusiteration",
                       colorblind=false, show_plot=true, savepath="")

Compute and display the basin portrait in **both affine charts** of `P¹(ℂ)`
side by side.

- **Chart 1** `{[z:1]}` — standard complex plane; grid centred at `z = 0`.
- **Chart 2** `{[1:t]}` — chart centred at `z = ∞`; if `t ≠ 0` this represents
  `z = 1/t` in chart 1.

The same colour map is used for both panels, so colours are directly comparable.

# Returns
`(fixedPointList, p1, p2, plt)` where `p1`, `p2` are the individual panel
plots and `plt` is the combined `layout=(1,2)` figure.
"""
function two_chart_portrait(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T};
        xinterval::Tuple{Real,Real} = (-1.5, 1.5),
        yinterval::Tuple{Real,Real} = (-1.5, 1.5),
        aproxprecision::Int64       = 8,
        iterprecision::Int64        = 8,
        iter::Int64                 = 200,
        expprecision::Int64         = 8,
        bands::Float64              = 6.0,
        smooth::Bool                = true,
        stopping::Symbol            = :residual,
        gseed::RGB{Float64}         = RGB{Float64}(0.2, 0.6, 0.9),
        colorstrategy::String       = "positionplusiteration",
        colorblind::Bool            = false,
        palette::Symbol            = :lchab,
        show_plot::Bool             = true,
        figsize::Tuple{Int,Int}     = (1200, 1200),
        savepath::String            = "") where {T<:Number}

    hpair = _pair_of_functions(coefficientlistnum, coefficientlistden)
    _, _, finitelist = fixed_points(
        coefficientlistnum, coefficientlistden, aproxprecision)

    fixedPointList = copy(finitelist)
    push!(fixedPointList, (complex(1.0), complex(0.0)))   # ∞

    nfixed = length(fixedPointList)
    cmap   = _build_colormap(nfixed, gseed; colorblind=colorblind, palette=palette)
    rates  = _attractor_rates(coefficientlistnum, coefficientlistden, fixedPointList)
    traps  = _traps_for(stopping, coefficientlistnum, coefficientlistden, fixedPointList)

    # Chart 1
    grid1 = _rectangle(xinterval, yinterval, expprecision)
    pos1, itr1, res1 = _basin_matrices_from_grid(
        grid1, fixedPointList, hpair, aproxprecision, iterprecision, iter;
        traps = traps)

    p1 = _render_basin_image(
        fixedPointList, pos1, itr1,
        xinterval, yinterval, cmap, colorstrategy,
        "Chart 1  (nbhd of 0)";
        colorblind=colorblind, palette=palette, bands=bands, residualMatrix=res1, rates=rates, smooth=smooth, aproxprecision=aproxprecision,
        figsize=figsize)

    # Chart 2
    grid2 = _rectangle_chart2(xinterval, yinterval, expprecision)
    pos2, itr2, res2 = _basin_matrices_from_grid(
        grid2, fixedPointList, hpair, aproxprecision, iterprecision, iter;
        traps = traps)

    p2 = _render_basin_image(
        fixedPointList, pos2, itr2,
        xinterval, yinterval, cmap, colorstrategy,
        "Chart 2  (nbhd of ∞)";
        colorblind=colorblind, palette=palette, bands=bands, residualMatrix=res2, rates=rates, smooth=smooth, aproxprecision=aproxprecision,
        figsize=figsize)

    plt = plot(p1, p2; layout=(1,2), size=(2*figsize[1], figsize[2]))
    show_plot && display(plt)
    isempty(savepath) || savefig(plt, savepath)

    return plt
end

"""
    animate_basins(make_coefficients, parameter_values;
                   xinterval=(-1.5,1.5), yinterval=(-1.5,1.5),
                   aproxprecision=8, iterprecision=8, iter=200, expprecision=7,
                   gseed=RGB(0.2,0.6,0.9), colorstrategy="positionplusiteration",
                   colorblind=false, fps=8, filename="basins.gif")

Produce a GIF animation of basin portraits as a parameter varies.

`make_coefficients` must be a callable `p -> (num_coeffs, den_coeffs)` returning
the numerator and denominator coefficient vectors for each parameter value `p`.
`parameter_values` can be any iterable (e.g. a `range`).

# Returns
The `Plots.Animation` object; the GIF is also written to `filename`.

# Example
```julia
using RiemannBasins, Colors
# Newton's method for z³ − c, varying c
make_coeffs(c) = (complex([c, 0.0, 0.0, 2.0]),
                  complex([0.0, 0.0, 3.0, 0.0]))
anim = animate_basins(make_coeffs, range(0.5, 2.0, length=30);
                      filename="newton_c.gif", fps=6)
```
"""
function animate_basins(
        make_coefficients,
        parameter_values;
        xinterval::Tuple{Real,Real} = (-1.5, 1.5),
        yinterval::Tuple{Real,Real} = (-1.5, 1.5),
        aproxprecision::Int64       = 8,
        iterprecision::Int64        = 8,
        iter::Int64                 = 200,
        expprecision::Int64         = 7,
        gseed::RGB{Float64}         = RGB{Float64}(0.2, 0.6, 0.9),
        colorstrategy::String       = "positionplusiteration",
        smooth::Bool                = true,
        stopping::Symbol            = :residual,
        colorblind::Bool            = false,
        palette::Symbol            = :lchab,
        fps::Int64                  = 8,
        filename::String            = "basins.gif")

    anim = @animate for p in parameter_values
        num, den = make_coefficients(p)
        fps_list, posM, itrM, resM =
            _basin_matrices(num, den, xinterval, yinterval,
                            aproxprecision, iterprecision, iter, expprecision;
                            stopping = stopping)
        nfixed = length(fps_list)
        cmap   = _build_colormap(nfixed, gseed; colorblind=colorblind, palette=palette)
        _render_basin_image(
            fps_list, posM, itrM,
            xinterval, yinterval, cmap, colorstrategy,
            "p = $(round(real(p), digits=3))";
            colorblind=colorblind,
            palette=palette,
            residualMatrix=resM,
            rates=_attractor_rates(num, den, fps_list),
            smooth=smooth,
            aproxprecision=aproxprecision)
    end
    gif(anim, filename; fps=fps)
    return anim
end


# ──────────────────────────────────────────────────────────────────────────────
# §12  3-D relief portrait
# ──────────────────────────────────────────────────────────────────────────────

"""
    basin_relief_3d(coefficientlistnum, coefficientlistden; ...)

3D relief portrait of the basins of attraction of `f = p/q` on `P¹⁺(ℂ)`.

The **height** encodes the smooth iteration count with cyclic banding,
producing a fractal topography with ridges at basin boundaries.
The **colour** encodes the attractor identity: each basin is placed at a
distinct altitude plateau so the colormap assigns it a different hue.

# Arguments
- `coefficientlistnum`, `coefficientlistden` — numerator / denominator
  coefficients, constant term first (same as `basin_portrait`).
- `xinterval`, `yinterval` — axis extents (default `(-1.5, 1.5)`).
- `aproxprecision` — decimal digits for convergence (default `8`).
- `iterprecision` — iteration convergence precision (default `8`).
- `iter` — maximum orbit steps per pixel (default `200`).
- `expprecision` — grid resolution `2^expprecision` per side
  (default `7` → 128×128 grid, good balance of detail vs. speed).
- `bands` — number of cyclic relief bands (default `6.0`;
  more bands → finer fractal ridges).
- `relief_scale` — vertical amplitude (default `1.0`;
  use `0.3`–`0.6` for subtle low-relief embossing).
- `camera_angle` — `(azimuth, elevation)` in degrees (default `(40, 55)`).
- `gseed` — seed colour for the basin palette (ignored when `colorblind=true`).
- `colorblind` — use the Okabe-Ito palette (default `false`).
- `show_plot` — call `display` (default `true`).
- `inverted` — if `true`, the elevation is inverted: the Julia-set boundary
  becomes the highest ridge and each basin centre is a valley
  (default `false`).
- `savepath` — file path to save the figure (empty = no save).

# Returns
The `Plots` figure.

# Example
```julia
using RiemannBasins
# Newton for z³ − 1:  f(z) = (2z³+1)/(3z²)
num = complex([1.0, 0.0, 0.0, 2.0])
den = complex([0.0, 0.0, 3.0, 0.0])
basin_relief_3d(num, den; bands=8.0, relief_scale=0.5)
```
"""
function basin_relief_3d(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T};
        xinterval::Tuple{Real,Real}    = (-1.5, 1.5),
        yinterval::Tuple{Real,Real}    = (-1.5, 1.5),
        aproxprecision::Int64          = 8,
        iterprecision::Int64           = 8,
        iter::Int64                    = 200,
        expprecision::Int64            = 7,
        bands::Float64                 = 12.0,
        smooth::Bool                   = true,
        relief_scale::Float64          = 0.02,
        ridge_fraction::Float64        = 0.15,
        camera_angle::Tuple{Real,Real} = (30, 82),
        gseed::RGB{Float64}            = RGB{Float64}(0.2, 0.6, 0.9),
        colorblind::Bool               = false,
        inverted::Bool                 = false,
        show_plot::Bool                = true,
        savepath::String               = "") where {T<:Number}

    # ── 1. compute basin matrices ────────────────────────────────────────────
    fixedPointList, positionMatrix, iterationMatrix, residualMatrix =
        _basin_matrices(coefficientlistnum, coefficientlistden,
                        xinterval, yinterval,
                        aproxprecision, iterprecision, iter, expprecision)

    nrows, ncols = size(positionMatrix)
    maxiter      = Float64(max(1, maximum(iterationMatrix)))
    tol          = 1.0 / 10^aproxprecision
    nfixed       = length(fixedPointList)

    xs = collect(range(Float64(xinterval[1]), Float64(xinterval[2]), length = ncols))
    ys = collect(range(Float64(yinterval[1]), Float64(yinterval[2]), length = nrows))

    # ── 2. combined Z matrix ─────────────────────────────────────────────────
    # `relief_scale` controls the TOTAL z range — the whole surface fits within
    # [0, relief_scale], keeping the plot nearly flat (2-D look with embossing).
    #
    # Within that range:
    #   • basin_norm  ∈ [0, 1)        → colour zone per attractor (major part)
    #   • ridge_norm  ∈ [0, ridge_fraction)  → cyclic fractal banding (minor part)
    #
    #   z[i,j] = (basin_norm + ridge_norm) × relief_scale
    #
    # `ridge_fraction` (default 0.15) sets what fraction of each colour zone
    # is used by the iteration ridges; keeping it small avoids colour overlap
    # between adjacent basins while still showing the fractal texture.

    z = zeros(Float64, nrows, ncols)
    rates = _rates_or_flat(smooth, coefficientlistnum, coefficientlistden, fixedPointList)

    for j in 1:ncols, i in 1:nrows
        pos = positionMatrix[i, j]
        nit = Float64(iterationMatrix[i, j])

        # smooth iteration count (Kœnigs / Böttcher correction)
        if pos > 0 && residualMatrix[i, j] > 0
            r         = max(residualMatrix[i, j], 1e-15)
            tol_c     = max(tol, 1e-15)
            log_ratio = _smooth_correction(r, tol_c, rates[pos])
            t_smooth  = clamp(nit + log_ratio, 0.0, maxiter)
        else
            t_smooth = nit
        end

        # Normal mode:  basin centres are raised plateaus, Julia boundary is valley.
        #   ridge = ridge_fraction*(1−t)*(0.5+0.5cos) → strongest at t=0, zero at t=1
        # Inverted mode: Julia boundary is the mountain ridge, basins are craters.
        #   ridge = ridge_fraction*t*(0.5+0.5cos)      → zero at t=0, strongest at t=1
        t_norm = clamp(t_smooth / maxiter, 0.0, 1.0)
        phase  = 2π * bands * t_norm
        if inverted
            h          = pos <= 0 ? 1.0 : t_norm
            ridge_norm = ridge_fraction * h * (0.5 + 0.5 * cos(phase))
            z[i, j]   = (h * (1.0 - ridge_fraction) + ridge_norm) * relief_scale
        else
            ridge_norm = ridge_fraction * (1.0 - t_norm) * (0.5 + 0.5 * cos(phase))
            basin_norm = pos <= 0 ? 0.0 : Float64(pos - 1) / Float64(nfixed)
            z[i, j]   = (basin_norm + ridge_norm) * relief_scale
        end
    end

    # ── 3. surface plot ──────────────────────────────────────────────────────
    chosen_cmap = colorblind ? :tab10 : :hsv

    plt = surface(
        xs, ys, z;
        color     = chosen_cmap,
        linewidth = 0,
        camera    = camera_angle,
        xlabel    = "Re(z)",
        ylabel    = "Im(z)",
        zlabel    = "",
        title     = "3D basin relief  (bands = $(Int(round(bands))))" * (inverted ? "  [inverted]" : ""),
        legend    = false,
        size      = (750, 700))

    show_plot && display(plt)
    isempty(savepath) || savefig(plt, savepath)
    return plt
end


# ──────────────────────────────────────────────────────────────────────────────
# §13  GLMakie extension stub
# ──────────────────────────────────────────────────────────────────────────────

"""
    basin_relief_3d_makie(coefficientlistnum, coefficientlistden; kwargs...)

Three-dimensional basin-relief surface rendered with **GLMakie** (OpenGL).
Requires `using GLMakie` before calling this function — the extension is
loaded automatically when GLMakie is in scope.

Compared to `basin_relief_3d` (Plots.jl / GR backend), this version:
- decouples **colour** (LCHab-banded basin portrait) from **elevation** (fractal ridge),
- applies real OpenGL lighting (ambient + diffuse shading), and
- supports interactive camera rotation in the display window.

All keyword arguments of `basin_relief_3d` are accepted, plus:
- `inverted` — if `true`, the Julia-set boundary is the highest ridge and
  each basin centre is a valley (default `false`).
- `background` — figure background colour (default `:black`).
- `shading` — Makie shading model (default `true`).
"""
function basin_relief_3d_makie(args...; kwargs...)
    error("""
basin_relief_3d_makie requires GLMakie.
Add  `using GLMakie`  before calling this function.
""")
end


# ──────────────────────────────────────────────────────────────────────────────
# §13  p-cycle basins
# ──────────────────────────────────────────────────────────────────────────────

"""
    _rational_compose(num_f, den_f, num_g, den_g)

Return `(num_fog, den_fog)` — coefficient lists for the rational function
`(f∘g)(z) = f(g(z))`.

Uses the identity
  numerator(f∘g) = Σ_{k=0}^{d_f}  num_f[k+1] · pg^k · qg^(d_f−k)
where `pg = Polynomial(num_g)`, `qg = Polynomial(den_g)`,
and `d_f = max(length(num_f), length(den_f)) − 1`.
"""
function _rational_compose(
        num_f::Vector{Complex{Float64}},
        den_f::Vector{Complex{Float64}},
        num_g::Vector{Complex{Float64}},
        den_g::Vector{Complex{Float64}})

    d_f = max(length(num_f), length(den_f)) - 1

    # Zero-pad coefficient vectors to d_f + 1 terms
    nf = vcat(num_f, zeros(Complex{Float64}, d_f + 1 - length(num_f)))
    df = vcat(den_f, zeros(Complex{Float64}, d_f + 1 - length(den_f)))

    pg = Polynomial(num_g)
    qg = Polynomial(den_g)
    one_poly = Polynomial([one(Complex{Float64})])

    # Precompute pg^k and qg^k for k = 0…d_f
    pg_pow = Vector{typeof(one_poly)}(undef, d_f + 1)
    qg_pow = Vector{typeof(one_poly)}(undef, d_f + 1)
    pg_pow[1] = one_poly
    qg_pow[1] = one_poly
    for k in 1:d_f
        pg_pow[k+1] = pg_pow[k] * pg
        qg_pow[k+1] = qg_pow[k] * qg
    end

    zero_poly = Polynomial(zeros(Complex{Float64}, 1))
    num_comp  = zero_poly
    den_comp  = zero_poly
    for k in 0:d_f
        term      = pg_pow[k+1] * qg_pow[d_f - k + 1]   # pg^k · qg^(d_f-k)
        num_comp += nf[k+1] * term
        den_comp += df[k+1] * term
    end

    return coeffs(num_comp), coeffs(den_comp)
end

"""
    _rational_iterate(num, den, p)

Return `(num_p, den_p)` — coefficient lists for the `p`-fold iterate `f^p`.
"""
function _rational_iterate(
        num::Vector{Complex{Float64}},
        den::Vector{Complex{Float64}},
        p::Int)

    p >= 1 || throw(ArgumentError("p must be ≥ 1"))
    p == 1 && return copy(num), copy(den)

    num_p = copy(num)
    den_p = copy(den)
    for _ in 2:p
        num_p, den_p = _rational_compose(num, den, num_p, den_p)
    end
    return num_p, den_p
end

"""
    _group_fp_by_orbit(fp_list, hpair_f, aproxprecision)

Partition the points in `fp_list` into orbit groups under `f` (given by
`hpair_f`).  Returns `(group_of, n_groups)` where `group_of[i]` is the
group index (1-based) of `fp_list[i]`.

All points that belong to the same f-orbit are assigned the same group index.
This groups the `p` components of each p-cycle together (Option A colouring)
and keeps each fixed point of `f` in its own singleton group.
"""
function _group_fp_by_orbit(
        fp_list::Vector,
        hpair_f,
        aproxprecision::Int)

    n   = length(fp_list)
    tol = 1.0 / 10^aproxprecision

    # Build successor map: nxt[i] = j  means  f(fp_list[i]) ≈ fp_list[j]
    nxt = zeros(Int, n)
    for i in 1:n
        fi = _rational_function(hpair_f, fp_list[i], aproxprecision)
        for j in 1:n
            if chordal_metric(fi, fp_list[j], aproxprecision) < tol
                nxt[i] = j
                break
            end
        end
    end

    # Trace orbit chains and assign group labels
    group_of = zeros(Int, n)
    n_groups = 0
    for i in 1:n
        group_of[i] != 0 && continue   # already in a group
        n_groups += 1
        g = n_groups
        j = i
        while group_of[j] == 0
            group_of[j] = g
            nxt[j] == 0 && break       # unresolved successor (e.g. ∞ not in list)
            j = nxt[j]
        end
    end

    return group_of, n_groups
end

# ──────────────────────────────────────────────────────────────────────────────
# §13b  LCHab colour encoding for p-cycle sub-basins
# ──────────────────────────────────────────────────────────────────────────────

"""
    _group_fp_by_orbit_lch(fp_list, hpair_f, aproxprecision)

Like `_group_fp_by_orbit`, but additionally returns `subidx_of[i]` —
the 0-based position of `fp_list[i]` within its orbit group (sub-basin index).

Returns `(group_of, subidx_of, n_groups)`.
"""
function _group_fp_by_orbit_lch(
        fp_list::Vector,
        hpair_f,
        aproxprecision::Int)

    n   = length(fp_list)
    tol = 1.0 / 10^aproxprecision

    # Build successor map: nxt[i] = j  means  f(fp_list[i]) ≈ fp_list[j]
    nxt = zeros(Int, n)
    for i in 1:n
        fi = _rational_function(hpair_f, fp_list[i], aproxprecision)
        for j in 1:n
            if chordal_metric(fi, fp_list[j], aproxprecision) < tol
                nxt[i] = j
                break
            end
        end
    end

    # Trace orbit chains; assign group labels and sub-basin indices
    group_of  = zeros(Int, n)
    subidx_of = zeros(Int, n)
    n_groups  = 0

    for i in 1:n
        group_of[i] != 0 && continue   # already processed
        n_groups += 1
        g   = n_groups
        j   = i
        idx = 0
        while group_of[j] == 0
            group_of[j]  = g
            subidx_of[j] = idx
            idx += 1
            nxt[j] == 0 && break
            j = nxt[j]
        end
    end

    return group_of, subidx_of, n_groups
end

"""
    _okabe_lch_hues() -> Vector{Float64}

Return the LCHab hue angles (degrees) of the Okabe-Ito palette
(colours 2–8, skipping black).  Computed at first call and cached.
"""
function _okabe_lch_hues()::Vector{Float64}
    oi = okabe_ito_colors()          # returns 8 RGB colours
    return [convert(LCHab{Float64}, c).h for c in oi[2:end]]
end

"""
    _pcycle_lch_color(cycle_idx, sub_idx, p, nit, maxiter; hue_band=25.0)

Compute the LCHab colour for a pixel belonging to sub-basin `sub_idx`
(0-based) of the `cycle_idx`-th attracting cycle (1-based), where the
cycle has period `p`.  The pixel required `nit` iterations out of `maxiter`.

Encoding:
- **Hue**:    H = H_base(cycle_idx) + sub_idx · hue_band / p  (mod 360°)
- **Lightness**: L = 85 − 57·(nit/maxiter)^0.5  ∈ [28, 85]
- **Chroma**: C = 55 (fixed)
"""
function _pcycle_lch_color(
        cycle_idx::Int, sub_idx::Int, p::Int,
        nit::Int,       maxiter::Int;
        hue_band::Float64 = 25.0)::RGB{Float64}

    hues   = _okabe_lch_hues()
    H_base = hues[mod1(cycle_idx, length(hues))]
    H      = mod(H_base + (p > 1 ? sub_idx * hue_band / p : 0.0), 360.0)

    t = (nit / max(1, maxiter))^0.5
    L = 85.0 - 57.0 * t          # L ∈ [28, 85]
    C = 55.0

    rgb = convert(RGB{Float64}, LCHab{Float64}(L, C, H))
    return RGB{Float64}(clamp(red(rgb),   0.0, 1.0),
                        clamp(green(rgb), 0.0, 1.0),
                        clamp(blue(rgb),  0.0, 1.0))
end

"""
    _cyclic_palette_inset!(img, p, cycle_idx; hue_band, palette_size, margin)

Embed a circular colour-wheel legend into the top-right corner of `img` **in place**.

The wheel has `p` equal sectors, arranged counter-clockwise starting from the
right (+x axis): sector `k` (0-indexed) covers [k·2π/p, (k+1)·2π/p).
Going counter-clockwise the colours appear in the cyclic order
B₀ → B₁ → … → B_{p-1} → B₀, mirroring the orbit permutation f: Bₖ → Bₖ₊₁.

A dark border ring and a one-pixel white outer halo separate the wheel
from the basin image.
"""
function _cyclic_palette_inset!(
        img          ::Matrix{RGB{Float64}},
        p            ::Int,
        cycle_idx    ::Int  = 1;
        hue_band     ::Float64 = 25.0,
        palette_size ::Int  = 200,    # diameter in pixels
        margin       ::Int  = 6)      # gap from image border

    nrows, ncols = size(img)
    r  = palette_size ÷ 2            # radius (integer)
    r2 = Float64(r)                  # float radius

    # Top-right corner anchor
    ci = margin + r + 1              # row of centre  (small = near top)
    cj = ncols - margin - r          # col of centre  (near right edge)

    white  = RGB{Float64}(1.0, 1.0, 1.0)
    border = RGB{Float64}(0.15, 0.15, 0.15)  # dark grey rim

    for di in -(r+2):(r+2), dj in -(r+2):(r+2)
        ii = ci + di
        jj = cj + dj
        (1 <= ii <= nrows && 1 <= jj <= ncols) || continue

        d = sqrt(Float64(di)^2 + Float64(dj)^2)

        if d <= r2 - 1.5
            # Interior: determine sector from CCW angle
            # Image rows increase downward, so negate di for math y-axis
            angle_ccw = mod(atan(Float64(-di), Float64(dj)), 2π)
            sub_k = clamp(floor(Int, angle_ccw / (2π / p)), 0, p - 1)
            img[ii, jj] = _pcycle_lch_color(cycle_idx, sub_k, p, 0, 1;
                                            hue_band = hue_band)
        elseif d <= r2 + 0.5
            img[ii, jj] = border          # dark border ring
        elseif d <= r2 + 1.5
            img[ii, jj] = white           # white separation halo
        end
    end
    return img
end

"""
    _build_basin_image_lch(fp_list, pos_raw, itr, group_of, subidx_of, p; hue_band)

Build the pixel-colour matrix for the `"pcycle_lch"` strategy.
Each pixel is coloured by LCHab encoding of (cycle, sub-basin, convergence speed).
The basin of ∞ is rendered in greyscale (lightness encodes iteration count).
"""
function _build_basin_image_lch(
        fp_list   ::Vector,
        pos_raw   ::Matrix{Int64},
        itr       ::Matrix{Int64},
        group_of  ::Vector{Int},
        subidx_of ::Vector{Int},
        p         ::Int;
        hue_band  ::Float64 = 25.0)::Matrix{RGB{Float64}}

    nrows, ncols = size(pos_raw)
    maxiter  = max(1, maximum(itr))
    n_fp     = length(fp_list)
    inf_grp  = group_of[n_fp]        # group that contains ∞

    img = Matrix{RGB{Float64}}(undef, nrows, ncols)
    for j in 1:ncols, i in 1:nrows
        pos = pos_raw[i, j]
        nit = itr[i, j]

        if pos <= 0
            # Non-converged → black
            img[i,j] = RGB{Float64}(0.0, 0.0, 0.0)

        elseif group_of[pos] == inf_grp
            # Basin of ∞ → greyscale, lightness by iteration
            t = (nit / maxiter)^0.5
            v = clamp(0.85 - 0.50 * t, 0.30, 0.90)
            img[i,j] = RGB{Float64}(v, v, v)

        else
            img[i,j] = _pcycle_lch_color(
                group_of[pos], subidx_of[pos], p, nit, maxiter;
                hue_band = hue_band)
        end
    end
    return img
end

"""
    _render_basin_image_lch(fp_list, pos_raw, itr, group_of, subidx_of, p,
                             xinterval, yinterval, title; hue_band=25.0)

Build and return a `Plots.Plot` using the `"pcycle_lch"` colour strategy.
"""
function _render_basin_image_lch(
        fp_list            ::Vector,
        pos_raw            ::Matrix{Int64},
        itr                ::Matrix{Int64},
        group_of           ::Vector{Int},
        subidx_of          ::Vector{Int},
        p                  ::Int,
        xinterval          ::Tuple{Real,Real},
        yinterval          ::Tuple{Real,Real},
        title              ::String;
        hue_band           ::Float64 = 25.0,
        show_cyclic_palette::Bool    = false,
        palette_size       ::Int         = 200,
        figsize            ::Tuple{Int,Int} = (1200, 1200))

    img = _build_basin_image_lch(
        fp_list, pos_raw, itr, group_of, subidx_of, p; hue_band = hue_band)

    # Optionally embed circular palette legend.
    # We detect the attracting finite cycle by finding the non-∞ group with the
    # most pixels (the ∞ group is at group_of[end] since ∞ is always last in fp_list).
    if show_cyclic_palette
        inf_grp = group_of[end]
        grp_counts = Dict{Int,Int}()
        for pos in pos_raw
            pos > 0 || continue
            g = group_of[pos]
            g == inf_grp && continue
            grp_counts[g] = get(grp_counts, g, 0) + 1
        end
        attr_grp = isempty(grp_counts) ? 1 : argmax(grp_counts)
        _cyclic_palette_inset!(img, p, attr_grp; hue_band = hue_band, palette_size = palette_size)
    end

    nrows, ncols = size(img)
    a, b = Float64(xinterval[1]), Float64(xinterval[2])
    c, d = Float64(yinterval[1]), Float64(yinterval[2])

    return plot(
        img,
        aspect_ratio = :equal,
        xlims  = (1, ncols),
        ylims  = (1, nrows),
        xticks = (range(1, ncols, length=5),
                  string.(round.(range(a, b, length=5), digits=2))),
        yticks = (range(1, nrows, length=5),
                  string.(round.(range(d, c, length=5), digits=2))),
        xlabel = "Re(z)",
        ylabel = "Im(z)",
        title  = title,
        legend = false,
        size   = figsize)
end

"""
(coefficientlistnum, coefficientlistden, p;
                          xinterval=(-1.5,1.5), yinterval=(-1.5,1.5),
                          aproxprecision=8, iterprecision=8, iter=200, expprecision=8,
                          bands=6.0, gseed=RGB(0.2,0.6,0.9),
                          colorstrategy="positionplusiteration",
                          colorblind=false, show_plot=true, savepath="")

Compute and display the **p-cycle basin portrait** of the rational map `f`.

A *p-cycle* is an orbit `{ζ, f(ζ), …, f^{p-1}(ζ)}` of minimal period `p`.
The basin of a p-cycle consists of `p` connected components cyclically
permuted by `f`.  **Option A colouring**: all `p` basin components of the
same cycle share one colour, so each attractor (whether a fixed point or a
genuine p-cycle) is rendered in a distinct colour.

The algorithm:
1. Compute `f^p` by symbolic polynomial composition.
2. Find all fixed points of `f^p` (genuine p-cycles, plus fixed points of
   `f` and periodic orbits of shorter period dividing `p`).
3. Group points that share the same orbit under `f`.
4. Iterate `f^p` at each pixel and converge to a fixed point of `f^p`.
5. Remap pixel colours so that each orbit group has one colour.

Coefficients follow the *constant term first* convention:
`[a₀, a₁, …, aₙ]` represents `a₀ + a₁z + … + aₙzⁿ`.

# Arguments
- `coefficientlistnum`, `coefficientlistden` — numerator/denominator coefficients.
- `p::Int` — period of the cycles to visualise (≥ 1).
- All other keyword arguments are the same as `basin_portrait`.

# Returns
`plt` — the basin portrait plot.

# Example
```julia
using RiemannBasins
# Newton for z³−1 — p=1 reproduces basin_portrait
num = complex([1.0, 0.0, 0.0, 2.0])
den = complex([0.0, 0.0, 3.0, 0.0])
plt1 = basin_portrait_pcycle(num, den, 1)

# Degree-2 map: f(z) = z²+c near Basilica (c=−1)
# Fixed points are roots of z²-z+1=0; for p=2 we see 2-cycle basins
num2 = complex([-1.0, 0.0, 1.0])  # -1 + z²
den2 = complex([1.0])              # 1
plt2 = basin_portrait_pcycle(num2, den2, 2)
```
"""
function basin_portrait_pcycle(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T},
        p::Int;
        xinterval::Tuple{Real,Real} = (-1.5, 1.5),
        yinterval::Tuple{Real,Real} = (-1.5, 1.5),
        aproxprecision::Int64       = 8,
        iterprecision::Int64        = 8,
        iter::Int64                 = 200,
        expprecision::Int64         = 8,
        bands::Float64              = 6.0,
        smooth::Bool                = true,
        stopping::Symbol            = :residual,
        gseed::RGB{Float64}         = RGB{Float64}(0.2, 0.6, 0.9),
        colorstrategy::String       = "positionplusiteration",
        hue_band::Float64           = 25.0,
        show_cyclic_palette::Bool   = false,
        palette_size::Int           = 200,
        show_plot::Bool             = true,
        colorblind::Bool            = false,
        palette::Symbol            = :lchab,
        figsize::Tuple{Int,Int}     = (1200, 1200),
        savepath::String            = "") where {T<:Number}

    p >= 1 || throw(ArgumentError("p must be ≥ 1"))

    cnum = ComplexF64.(coefficientlistnum)
    cden = ComplexF64.(coefficientlistden)

    # 1. hpair for f  (needed for orbit grouping)
    hpair_f = _pair_of_functions(cnum, cden)

    # 2. Compute f^p symbolically
    num_p, den_p = _rational_iterate(cnum, cden, p)

    # 3. Fixed points of f^p (finite list + ∞)
    _, _, finitelist_p = fixed_points(num_p, den_p, aproxprecision)
    fp_list = Vector{Tuple{Complex{Float64},Complex{Float64}}}(finitelist_p)
    push!(fp_list, (complex(1.0), complex(0.0)))   # ∞ always included

    # 4. Group fixed points of f^p by their orbit under f
    #    For pcycle_lch we also need sub-basin indices within each group.
    if colorstrategy == "pcycle_lch"
        group_of, subidx_of, n_groups =
            _group_fp_by_orbit_lch(fp_list, hpair_f, aproxprecision)
    else
        group_of, n_groups = _group_fp_by_orbit(fp_list, hpair_f, aproxprecision)
        subidx_of = nothing
    end

    # 5. Basin iteration with f^p
    hpair_fp = _pair_of_functions(num_p, den_p)
    grid     = _rectangle(xinterval, yinterval, expprecision)
    pos_raw, itr, res = _basin_matrices_from_grid(
        grid, fp_list, hpair_fp,
        aproxprecision, iterprecision, iter;
        traps = _traps_for(stopping, num_p, den_p, fp_list))

    title = "$(p)-cycle basins, LCHab ($(n_groups) attractor$(n_groups == 1 ? "" : "s"))"

    if colorstrategy == "pcycle_lch"
        # ── Option B: LCHab encoding (Hue=cycle, ΔHue=sub-basin, L=speed) ──
        title = "$(p)-cycle basins, LCHab ($(n_groups) attractor$(n_groups == 1 ? "" : "s"))"
        plt = _render_basin_image_lch(
            fp_list, pos_raw, itr,
            group_of, subidx_of, p,
            xinterval, yinterval, title;
            hue_band            = hue_band,
            show_cyclic_palette = show_cyclic_palette,
            palette_size        = palette_size,
            figsize             = figsize)
    else
        # ── Option A: original strategy (one colour per orbit group) ──────
        # 6. Remap pixel labels: fixed-point index → orbit group index
        posG = map(pos_raw) do pos
            (pos <= 0) ? pos : group_of[pos]
        end

        # 7. Colormap with one colour per orbit group
        cmap = _build_colormap(n_groups, gseed; colorblind=colorblind, palette=palette)

        # Build one representative per group for the render call
        reps = Vector{Tuple{Complex{Float64},Complex{Float64}}}(undef, n_groups)
        for i in eachindex(fp_list)
            reps[group_of[i]] = fp_list[i]
        end
        # All points of a p-cycle share the multiplier of f^p.
        rates_p = _attractor_rates(num_p, den_p, reps)

        title = "$(p)-cycle basins ($(n_groups) attractor$(n_groups == 1 ? "" : "s"))"
        plt = _render_basin_image(
            reps, posG, itr,
            xinterval, yinterval,
            cmap, colorstrategy, title;
            colorblind     = colorblind,
            palette        = palette,
            bands          = bands,
            residualMatrix = res,
            rates          = rates_p,
            smooth         = smooth,
            aproxprecision = aproxprecision,
            figsize        = figsize)
    end

    show_plot && display(plt)
    isempty(savepath) || savefig(plt, savepath)

    return plt
end


# ──────────────────────────────────────────────────────────────────────────────
# §14  Critical orbit analysis — maximum attracting period
# ──────────────────────────────────────────────────────────────────────────────
#
# Theoretical basis: Fatou's theorem (1919) states that every attracting or
# superattracting cycle must attract at least one critical point of f.
# Corollary: tracing the orbits of the 2d−2 critical points of a degree-d
# rational map is *complete* — it finds every attracting cycle.
# The maximum period P returned by max_attracting_period therefore certifies
# that f has no attracting cycle of period > P.

export critical_points,
       critical_orbit_analysis,
       max_attracting_period,
       print_critical_orbit_summary

# ---- Data type -----------------------------------------------------------

"""
    CriticalOrbitResult

Encapsulates the result of tracing one critical orbit.

Fields
------
- `critical_point`    — normalised homogeneous pair for the critical point.
- `label`             — `:attracting`, `:superattracting`, `:parabolic`,
  `:siegel`, `:herman`, `:repelling` (the critical orbit lands on a
  repelling cycle, so the critical point lies in the Julia set), or
  `:indeterminate`.
  `:indeterminate` covers Julia-set orbits and orbits that did not converge
  within the allotted iterations.
- `period`            — minimal period of the attracting or neutral cycle (0
  when not applicable).
- `cycle_points`      — the `period` representative points of the cycle (empty
  when not applicable).
- `lyapunov_constant` — c = (∏ f^#(zₖ))^{1/q} around the cycle; 0 for
  superattracting, 1.0 otherwise.
- `rotation_number`   — estimated Brjuno rotation number ρ ∈ (0,1) for
  `:siegel` and `:herman` labels; `NaN` otherwise.
"""
struct CriticalOrbitResult
    critical_point    :: Tuple{Complex{Float64},Complex{Float64}}
    label             :: Symbol
    period            :: Int
    cycle_points      :: Vector{Tuple{Complex{Float64},Complex{Float64}}}
    lyapunov_constant :: Float64
    rotation_number   :: Float64

    # 5-argument backward-compatible constructor (rotation_number = NaN)
    CriticalOrbitResult(cp, lbl, per, cyc, lyap) =
        new(cp, lbl, per, cyc, lyap, NaN)
    # 6-argument constructor (explicit rotation number)
    CriticalOrbitResult(cp, lbl, per, cyc, lyap, rho) =
        new(cp, lbl, per, cyc, lyap, rho)
end

# ---- Internal helpers ----------------------------------------------------

# Coefficients of ∂F/∂z for a homogeneous polynomial
# F(z,t) = Σ aₖ zᵏ t^(d-k)  →  ∂F/∂z = Σ k·aₖ z^(k-1) t^(d-k)
# Input:  [a₀, a₁, …, aₐ]  (d+1 entries, constant-first convention)
# Output: [1·a₁, 2·a₂, …, d·aₐ]  (d entries, degree d-1)
function _hpoly_dz(cv::Vector{Complex{Float64}})
    d = length(cv) - 1
    d == 0 && return [complex(0.0)]
    return [Complex{Float64}(k) * cv[k + 1] for k in 1:d]
end

# Partial-∂/∂t coefficients of a homogeneous polynomial.
# F(z,t) = Σ aₖ zᵏ t^{d-k}  →  ∂F/∂t = Σ_{k=0}^{d-1} (d-k)aₖ zᵏ t^{d-k-1}
# Returns the coefficient list [(d)a₀, (d-1)a₁, …, 1·a_{d-1}] for _bivariate_poly.
function _hpoly_dt(cv::Vector{Complex{Float64}})
    d = length(cv) - 1
    d == 0 && return [complex(0.0)]
    return [Complex{Float64}(d - k) * cv[k + 1] for k in 0:d-1]
end

# Spherical derivative at a homogeneous point (z, t) ∈ ℂ² \ {0}.
#
# The correct formula is chart-sensitive (Euler's identity gives W_t = -(z/t)·W_z):
#   • First chart  |t| ≥ |z|: f^# = |W_z| / |t| / (|F|²+|G|²) · (|z|²+|t|²)
#   • Second chart |z| > |t|: f^# = |W_t| / |z| / (|F|²+|G|²) · (|z|²+|t|²)
# For _homogeneous_normalize output (max(|z|,|t|)=1) the divisor is always 1,
# so the formula collapses to |W_{chart}| · (|z|²+|t|²) / (|F|²+|G|²).
function _sph_deriv_hom(
        cnum :: Vector{Complex{Float64}},
        cden :: Vector{Complex{Float64}},
        d    :: Int,
        z    :: Complex{Float64},
        t    :: Complex{Float64})

    d == 0 && return 0.0
    Fv      = _bivariate_poly(cnum, z, t, d)
    Gv      = _bivariate_poly(cden, z, t, d)
    den     = abs2(Fv) + abs2(Gv)
    den < 1e-300 && return 0.0
    norm_sq = abs2(z) + abs2(t)
    abs_t   = abs(t)
    abs_z   = abs(z)

    if abs_t >= abs_z
        # First chart: Wronskian w.r.t. z
        abs_t < 1e-300 && return 0.0
        dFv = _bivariate_poly(_hpoly_dz(cnum), z, t, d - 1)
        dGv = _bivariate_poly(_hpoly_dz(cden), z, t, d - 1)
        W   = dFv * Gv - Fv * dGv
        return abs(W) / abs_t / den * norm_sq
    else
        # Second chart (near ∞): Wronskian w.r.t. t
        abs_z < 1e-300 && return 0.0
        dFv = _bivariate_poly(_hpoly_dt(cnum), z, t, d - 1)
        dGv = _bivariate_poly(_hpoly_dt(cden), z, t, d - 1)
        W   = dFv * Gv - Fv * dGv
        return abs(W) / abs_z / den * norm_sq
    end
end

# Lyapunov constant c = geometric mean of f^# around a q-cycle.
function _lyapunov_of_cycle(
        cnum      :: Vector{Complex{Float64}},
        cden      :: Vector{Complex{Float64}},
        d         :: Int,
        cycle_pts :: Vector{Tuple{Complex{Float64},Complex{Float64}}})

    q = length(cycle_pts)
    q == 0 && return 1.0
    log_sum = sum(log(max(_sph_deriv_hom(cnum, cden, d, pt[1], pt[2]), 1e-300))
                  for pt in cycle_pts)
    return exp(log_sum / q)
end

# Run warmup iterations, then search for smallest q ∈ 1:max_period with
# chordal_metric(y, f^q(y)) < tol_per.
# Returns (period, orbit_point_after_warmup); period=0 means not detected.
function _detect_period_orbit(
        hpair      ,
        start_pt   :: Tuple{Complex{Float64},Complex{Float64}},
        warmup     :: Int,
        tol        :: Float64,
        max_period :: Int)

    tol_per = 1e-5    # generous tolerance after the transient

    curr = start_pt
    for _ in 1:warmup
        curr = _rational_function(hpair, curr)
        abs(curr[1]) + abs(curr[2]) < tol && return 0, curr   # super-zero hit
    end

    for q in 1:max_period
        trial = curr
        for _ in 1:q
            trial = _rational_function(hpair, trial)
        end
        chordal_metric(curr, trial) < tol_per && return q, curr
    end

    return 0, curr    # indeterminate
end

# ---- Birkhoff average tools for parabolic detection ----------------------

"""
    _birkhoff_partial_averages(hpair, cnum, cden, d, start_pt, checkpoints)

Compute partial Birkhoff averages of `log(f^#)` along the orbit of `start_pt`.

Returns a vector `B` where
    `B[i] = (1/checkpoints[i]) ∑_{k=0}^{checkpoints[i]-1} log(f^#(orbit[k]))`
in the same order as the sorted `checkpoints`.

**Sign convention**: `B[i] < 0` when the orbit is attracted toward a cycle
(where `f^# < 1`).  For a **parabolic** basin `B[i] → 0⁻` at the slow rate
`∼ log(N)/N` (Birkhoff's ergodic theorem applied to the neutral measure on the
parabolic cycle).
"""
function _birkhoff_partial_averages(
        hpair       ,
        cnum        :: Vector{Complex{Float64}},
        cden        :: Vector{Complex{Float64}},
        d           :: Int,
        start_pt    :: Tuple{Complex{Float64},Complex{Float64}},
        checkpoints :: Vector{Int})

    isempty(checkpoints) && return Float64[]
    checkpoints = sort(checkpoints)
    N_max    = last(checkpoints)
    averages = Float64[]

    curr    = start_pt
    log_sum = 0.0
    ci      = 1          # checkpoint index

    for n in 1:N_max
        s        = _sph_deriv_hom(cnum, cden, d, curr[1], curr[2])
        log_sum += log(max(s, 1e-300))
        curr     = _rational_function(hpair, curr)

        if ci <= length(checkpoints) && n == checkpoints[ci]
            push!(averages, log_sum / n)
            ci += 1
        end
    end

    return averages
end

"""
    _aitken_accelerate(seq)

Apply one pass of Aitken's Δ² process to `seq`, returning an accelerated
sequence of length `length(seq) − 2`.

For a sequence converging as `sₙ = L + a·ρⁿ` with `|ρ| < 1`, the transform
recovers `L` exactly from three consecutive terms:
```
sₙ* = sₙ − (sₙ₊₁ − sₙ)² / (sₙ₊₂ − 2sₙ₊₁ + sₙ)
```
Applied to Birkhoff partial averages it removes the leading-order error term
and dramatically accelerates convergence in both the geometric (attracting)
and the logarithmic (parabolic) regimes.
"""
function _aitken_accelerate(seq::Vector{Float64})
    n = length(seq)
    n < 3 && return copy(seq)
    result = Vector{Float64}(undef, n - 2)
    for i in 1:(n-2)
        Δ   = seq[i+1] - seq[i]
        Δ2  = seq[i+2] - 2*seq[i+1] + seq[i]
        result[i] = abs(Δ2) < 1e-30 * (abs(seq[i]) + 1e-100) ? seq[i] :
                    seq[i] - Δ^2 / Δ2
    end
    return result
end

"""
    _classify_marginal(hpair, cnum, cden, d, start_pt, q, cycle_pts, c;
                       N_birkhoff=800)

Attempt to separate `:parabolic` from generic `:indeterminate` for a critical
orbit whose Lyapunov constant `c` lies above the attracting threshold `0.9999`.

**Algorithm**:
1. Compute four partial Birkhoff averages of `log(f^#)` at
   `N = N_birkhoff÷8, N÷4, N÷2, N`.
2. Apply Aitken's Δ² process to accelerate convergence.
3. Use three criteria jointly:
   - **Sign**: all four averages are strictly negative (orbit is contracting).
   - **Monotone growth**: averages increase toward zero (slow convergence).
   - **Rate**: the ratio `|B_{N÷4}| / |B_N|` exceeds 1.3, indicating
     sub-geometric (logarithmic) convergence characteristic of parabolic basins.
4. If all three hold and the Aitken-accelerated estimate is within `1e-5` of
   zero, label the component `:parabolic`.  If the accelerated estimate is
   instead clearly negative (`< −1e-5`), re-label as `:attracting` with the
   corrected Lyapunov constant `exp(accelerated_estimate)`.
   Otherwise return `:indeterminate`.

# Returns
`(label, c_refined)` — `label ∈ {:parabolic, :attracting, :indeterminate}`
and `c_refined` is the best available estimate of the Lyapunov constant.
"""
function _classify_marginal(
        hpair      ,
        cnum       :: Vector{Complex{Float64}},
        cden       :: Vector{Complex{Float64}},
        d          :: Int,
        start_pt   :: Tuple{Complex{Float64},Complex{Float64}},
        q          :: Int,
        cycle_pts  :: Vector{Tuple{Complex{Float64},Complex{Float64}}},
        c          :: Float64;
        N_birkhoff :: Int = 800)

    # Four logarithmically-spaced checkpoints
    cps = [N_birkhoff ÷ 8, N_birkhoff ÷ 4, N_birkhoff ÷ 2, N_birkhoff]
    B   = _birkhoff_partial_averages(hpair, cnum, cden, d, start_pt, cps)

    length(B) < 4 && return :indeterminate, c

    # Criterion 1: all Birkhoff averages negative (orbit is attracted, f^# < 1 on avg)
    all_negative = all(b < 0.0 for b in B)
    # Criterion 2: averages increase monotonically toward zero (not oscillating)
    monotone_up  = all(B[i] < B[i+1] for i in 1:length(B)-1)
    # Criterion 3: sub-geometric convergence rate (parabolic gives log(N)/N decay)
    #   For B_N ≈ A·log(N)/N:  |B_{N/4}| / |B_N| ≈ 4·log(N/4)/log(N) ≈ 2–4
    #   For geometric:          ratio ≈ 1
    ratio        = abs(B[end]) > 1e-15 ? abs(B[2]) / abs(B[end]) : 0.0

    # Aitken-accelerated estimate of the limit
    B_accel      = _aitken_accelerate(B)
    accel_limit  = isempty(B_accel) ? B[end] : B_accel[end]

    # Parabolic: three structural criteria plus Aitken limit not clearly < 0.
    # Note: Aitken applied to a log(N)/N sequence overshoots slightly positive,
    # so we only require accel_limit > -0.01 (not clearly attracting), not ≈ 0.
    if all_negative && monotone_up && ratio > 1.3 && accel_limit > -0.01
        return :parabolic, 1.0
    end

    # If Aitken reveals a clearly attracting cycle (c was barely above threshold)
    if accel_limit < -1e-5
        return :attracting, exp(accel_limit)
    end

    return :indeterminate, c
end


# ---- Leau–Fatou analysis of parabolic cycles -------------------------------
#
# Milnor (1990 lectures), §7.  If z* is a periodic point of period q whose
# multiplier λ = (f^q)'(z*) is a primitive r-th root of unity, then for
# G = f^{qr},  G(z) − z = a (z − z*)^{n+1} + …  with n ≥ 1 a multiple of r,
# and there are n attracting petals (Leau–Fatou flower theorem, Thm 7.2).
# Orbits attracted to z* converge to it tangentially to one of the n
# attracting directions v, characterised by a vⁿ < 0, and slowly:
# |Gᵏ(z) − z*| ~ (n|a|k)^{−1/n}.  The procedure below refines z* (a multiple
# fixed point of G, found by Newton with multiplicity estimation), reduces
# the period, identifies the rotation number p/r of λ, estimates n and a,
# and checks that the critical orbit approaches z* along an attracting
# direction.  This replaces the Birkhoff-average heuristic whenever it applies.

# k-fold iterate of f read in a fixed affine chart (coordinate u).
function _chart_iterate(hpair, first_chart::Bool, u::ComplexF64, k::Int)
    pt = _homogeneous_normalize(first_chart ? (u, complex(1.0)) : (complex(1.0), u))
    for _ in 1:k
        pt = _rational_function(hpair, pt, 15)
    end
    return _chart_coord(pt, first_chart, complex(0.0))
end

function _chart_derivative(hpair, first_chart::Bool, u::ComplexF64, k::Int)
    h = 1e-6 * (1 + abs(u))
    return (_chart_iterate(hpair, first_chart, u + h, k) -
            _chart_iterate(hpair, first_chart, u - h, k)) / (2h)
end

# Newton for a (possibly multiple) fixed point of f^k in a chart.  The
# multiplicity m is estimated from the linear convergence rate (m−1)/m of
# plain Newton and then used in the modified step u ← u − m h/h'.
function _refine_fixed_point(hpair, first_chart::Bool, u0::ComplexF64, k::Int;
                             maxit::Int = 300)
    u, m, prev = u0, 1.0, complex(NaN)
    for it in 1:maxit
        hv = _chart_iterate(hpair, first_chart, u, k) - u
        dh = _chart_derivative(hpair, first_chart, u, k) - 1
        (!isfinite(hv) || abs(hv) < 1e-15 || abs(dh) < 1e-300) && break
        st = hv / dh
        if it > 3 && isfinite(prev) && abs(prev) > 0
            ρ = abs(st) / abs(prev)
            0.2 < ρ < 0.98 && (m = max(1.0, round(1 / (1 - ρ))))
        end
        u -= m * st
        abs(m * st) < 1e-14 * (1 + abs(u)) && break
        prev = st
    end
    return u
end

"""
    _parabolic_from_orbit(hpair, y, q; max_rotation=12)

Given a point `y` of a critical orbit (after the transient) that nearly
returns under `f^q`, decide whether the orbit is attracted to a parabolic
cycle.  Returns `nothing` or a named tuple with `period`, `cycle_points`,
`multiplier`, `rotation` (rational p/r), `petals`, `coefficient` and
`directions` (attracting directions at the first cycle point, in its chart).
"""
function _parabolic_from_orbit(hpair, y::Tuple{ComplexF64,ComplexF64}, q::Int;
                               max_rotation::Int = 12)
    first_chart = abs(y[2]) >= abs(y[1])
    u0 = _chart_coord(y, first_chart, complex(0.0))
    isfinite(u0) || return nothing
    u = _refine_fixed_point(hpair, first_chart, u0, q)
    (isfinite(u) && abs(u - u0) < 0.5) || return nothing
    # minimal period: a fixed point of f^k (k | q) is usually a simple root
    # of f^k − id (multiplier ≠ 1), so Newton recovers it to full precision
    for k in 1:q-1
        q % k == 0 || continue
        uk = _refine_fixed_point(hpair, first_chart, u, k)
        if isfinite(uk) && abs(uk - u) < 1e-3 &&
           abs(_chart_iterate(hpair, first_chart, uk, k) - uk) < 1e-10
            u, q = uk, k
            break
        end
    end
    λ = _chart_derivative(hpair, first_chart, u, q)
    abs(abs(λ) - 1) < 1e-3 || return nothing
    r = findfirst(s -> abs(λ^s - 1) < 1e-3 * s, 1:max_rotation)
    r === nothing && return nothing
    prot = mod(round(Int, angle(λ) / (2π) * r), r)
    # petals: G(z) − z ≈ a (z − z*)^{n+1}
    G(v) = _chart_iterate(hpair, first_chart, v, q * r)
    dir  = cis(0.37)
    D(h) = G(u + h * dir) - (u + h * dir)
    d1, d2 = abs(D(1e-2)), abs(D(1e-3))
    (d1 > 0 && d2 > 0) || return nothing
    n = round(Int, log(d1 / d2) / log(10)) - 1
    n >= 1 || return nothing
    a = D(1e-3) / (1e-3 * dir)^(n + 1)
    dirs = [cis((π - angle(a) + 2π * j) / n) for j in 0:n-1]
    # the orbit must approach u along an attracting direction
    v = u0
    for _ in 1:50
        v = G(v)
    end
    δ = v - u
    (isfinite(δ) && abs(δ) < abs(u0 - u) + 1e-12) || return nothing
    if abs(δ) > 1e-9
        θ = angle(δ)
        minimum(abs(angle(cis(θ) / dd)) for dd in dirs) < 0.45 || return nothing
    end
    pts = Tuple{ComplexF64,ComplexF64}[]
    pt  = _homogeneous_normalize(first_chart ? (u, complex(1.0)) : (complex(1.0), u))
    for _ in 1:q
        push!(pts, pt)
        pt = _rational_function(hpair, pt, 15)
    end
    return (period = q, cycle_points = pts, multiplier = λ,
            rotation = prot // r, petals = n, coefficient = a, directions = dirs)
end

# Smallest q ≤ max_period such that y nearly returns under f^q (loose
# tolerance, for slowly converging parabolic orbits).
function _loose_period(hpair, y, max_period::Int; tol::Float64 = 1e-2)
    for q in 1:max_period
        w = y
        for _ in 1:q
            w = _rational_function(hpair, w)
        end
        chordal_metric(y, w) < tol && return q
    end
    return 0
end

"""
    leau_fatou_analysis(num, den, z; period=1, max_rotation=12)

Leau–Fatou analysis of a parabolic cycle near the point `z` (complex number
or homogeneous pair) of `f = num/den`, starting from a guess of its `period`
(a multiple of the true period is fine).  Returns `nothing` if no parabolic
cycle is found, otherwise a named tuple with

- `period`       — minimal period q of the cycle;
- `point`        — refined cycle point near `z` (homogeneous pair);
- `multiplier`   — λ = (f^q)'(z*), a root of unity;
- `rotation`     — rational p/r with λ = e^{2πi p/r};
- `petals`       — number n of attracting petals of f^{qr} at z*
                   (a multiple of r);
- `coefficient`  — a in f^{qr}(z) − z = a(z − z*)^{n+1} + … (chart of z*);
- `directions`   — the n attracting directions (unit complex numbers).

The orbit test uses the orbit of `z` itself, so `z` should lie in a petal
(for instance, a point of a critical orbit after a transient).
"""
function leau_fatou_analysis(num::Vector{T}, den::Vector{T}, z;
                             period::Int = 1, max_rotation::Int = 12) where {T<:Number}
    cn, cd, _ = _pad_pair(num, den)
    hpair = _pair_of_functions(cn, cd)
    y = z isa Tuple ? _homogeneous_normalize((ComplexF64(z[1]), ComplexF64(z[2]))) :
                      _to_hom(z)
    res = _parabolic_from_orbit(hpair, y, period; max_rotation = max_rotation)
    res === nothing && return nothing
    return (period = res.period, point = res.cycle_points[1],
            multiplier = res.multiplier, rotation = res.rotation,
            petals = res.petals, coefficient = res.coefficient,
            directions = res.directions)
end

export leau_fatou_analysis


# ---- Siegel disk and Herman ring detection --------------------------------

"""
    _hom_to_affine(pt)

Convert a normalised homogeneous pair `(z, t)` to the affine complex number
`z/t`.  Returns `Inf + 0im` when the point is at infinity (`|t| ≪ |z|`).
"""
function _hom_to_affine(pt::Tuple{Complex{Float64},Complex{Float64}})
    z, t = pt
    abs(t) < 1e-13 * max(abs(z), 1.0) && return complex(Inf)
    return z / t
end

"""
    _check_brjuno(rho, k_max = 14)

Return `true` if the rotation number `rho ∈ (0,1)` appears to satisfy the
Brjuno condition  `∑_{n≥1} log(q_{n+1})/q_n < ∞`, estimated via the first
`k_max` partial quotients of its continued-fraction expansion.

The golden ratio `(√5−1)/2` and all numbers of bounded-type satisfy the
condition; Liouville-type numbers do not.
"""
function _check_brjuno(rho::Float64, k_max::Int = 14)
    isnan(rho)                       && return false
    rho < 1e-7 || rho > 1.0 - 1e-7  && return false   # essentially rational

    x       = rho
    q_prev  = Int64(0)   # q_{-1}
    q_curr  = Int64(1)   # q_0
    brjuno  = 0.0

    for _ in 1:k_max
        x < 1e-13 && return false         # orbit closed up → rational
        a      = floor(Int64, 1.0 / x)
        a == 0 && return false
        x      = 1.0 / x - a
        q_next = a * q_curr + q_prev

        # Brjuno sum term: log(q_{n+1}) / q_n
        brjuno += log(Float64(q_next)) / Float64(q_curr)
        brjuno > 50.0 && return false     # sum diverging → not Brjuno

        q_prev  = q_curr
        q_curr  = q_next
        q_curr > 10^14 && break           # overflow guard; sum converged
    end

    return brjuno < 30.0
end

"""
    _winding_number_discrete(orbit_affine, center)

Approximate the winding number of the closed discrete curve `orbit_affine`
around `center` by summing argument increments (divided by 2π).

The curve is closed by connecting `orbit_affine[end]` back to `orbit_affine[1]`.
"""
function _winding_number_discrete(
        orbit_affine :: Vector{Complex{Float64}},
        center       :: Complex{Float64})

    w = 0.0
    N = length(orbit_affine)
    for k in 1:N
        z_k   = orbit_affine[k]
        z_kp1 = orbit_affine[k < N ? k + 1 : 1]
        d_k   = z_k   - center
        d_kp1 = z_kp1 - center
        (abs(d_k) < 1e-10 || abs(d_kp1) < 1e-10) && continue
        w += angle(d_kp1 / d_k) / (2π)
    end
    return w
end

"""
    _classify_quasi_periodic(hpair, cnum, cden, d, cpt_after_warmup,
                              all_crits; N_orbit, eps_var)

Attempt to classify a critical orbit that did not converge to a periodic cycle
as either `:siegel` (Siegel disk), `:herman` (Herman ring), or `:indeterminate`.

Also returns the estimated rotation number `rho`.

**Algorithm**
1. Iterate the map `N_orbit` more steps from `cpt_after_warmup`.
2. Discard if orbit escapes to infinity.
3. Compute variance of the affine orbit; if too small the orbit is still
   converging and is not quasi-periodic.
4. Estimate rotation number by Birkhoff average of argument increments
   around the orbit centroid.
5. Verify the Brjuno condition via the continued-fraction expansion.
6. Distinguish Siegel/Herman by the winding-number signature of the orbit
   around the other finite critical points.
   - **Siegel**: all other critical points on the same side of the orbit
     (all winding numbers equal, hence all inside or all outside).
   - **Herman**: at least one critical point on each side (mixed winding
     numbers, indicating the orbit separates the plane nontrivially).
"""
function _classify_quasi_periodic(
        hpair            ,
        cnum             :: Vector{Complex{Float64}},
        cden             :: Vector{Complex{Float64}},
        d                :: Int,
        cpt_after_warmup :: Tuple{Complex{Float64},Complex{Float64}},
        all_crits        :: Vector{Tuple{Complex{Float64},Complex{Float64}}};
        N_orbit          :: Int     = 1200,
        eps_var          :: Float64 = 1e-6)

    # 1. Run N_orbit additional iterates
    curr    = cpt_after_warmup
    orbit_h = Vector{Tuple{Complex{Float64},Complex{Float64}}}(undef, N_orbit)
    for k in 1:N_orbit
        curr       = _rational_function(hpair, curr)
        orbit_h[k] = curr
    end

    orbit_a = [_hom_to_affine(pt) for pt in orbit_h]

    # 2. Discard if orbit escaped to ∞
    any(isinf(real(z)) for z in orbit_a) && return :indeterminate, NaN

    # 3. Variance check: orbit must be spatially spread out
    n_a   = length(orbit_a)
    mu_z  = sum(orbit_a) / n_a
    var_z = sum(abs2(z - mu_z) for z in orbit_a) / n_a
    var_z < eps_var && return :indeterminate, NaN

    # 4. Estimate rotation number via Birkhoff average of argument increments
    psi_sum = 0.0
    psi_sq  = 0.0
    n_valid = 0
    for k in 1:N_orbit - 1
        d_k   = orbit_a[k]     - mu_z
        d_kp1 = orbit_a[k + 1] - mu_z
        (abs(d_k) < 1e-10 || abs(d_kp1) < 1e-10) && continue
        psi_k    = angle(d_kp1 / d_k) / (2π)   # ∈ (−0.5, 0.5]
        psi_sum += psi_k
        psi_sq  += psi_k^2
        n_valid += 1
    end

    n_valid < 20 && return :indeterminate, NaN

    psi_mean = psi_sum / n_valid
    psi_var  = psi_sq  / n_valid - psi_mean^2

    # Low variance of increments confirms quasi-periodicity (near-constant rotation)
    psi_var > 0.05 && return :indeterminate, NaN

    rho = mod(psi_mean, 1.0)
    abs(rho) < 1e-5 || abs(rho - 1.0) < 1e-5 && return :indeterminate, NaN

    # 5. Brjuno condition
    _check_brjuno(rho) || return :indeterminate, rho

    # 6. Siegel vs Herman: winding-number signature around other finite critical points
    cpt_a         = _hom_to_affine(cpt_after_warmup)
    other_crits_a = Complex{Float64}[]
    for c in all_crits
        ca = _hom_to_affine(c)
        isinf(real(ca))         && continue   # skip ∞
        abs(ca - cpt_a) < 1e-5 && continue   # skip self
        push!(other_crits_a, ca)
    end

    # Only one finite critical point (e.g. quadratic polynomial) → Siegel disk
    isempty(other_crits_a) && return :siegel, rho

    # Compute winding numbers of the orbit around each other critical point
    winds     = [_winding_number_discrete(orbit_a, c) for c in other_crits_a]
    wind_ints = round.(Int, winds)

    # Siegel: all winding numbers equal (all crits on the same side of the orbit)
    # Herman: mixed winding numbers (the orbit separates critical points)
    if all(w == wind_ints[1] for w in wind_ints)
        return :siegel, rho
    else
        return :herman, rho
    end
end

# ---- Public API ----------------------------------------------------------

"""
    critical_points(coefficientlistnum, coefficientlistden;
                    aproxprecision=8)

Return the **critical points** of the rational map `f = p/q` as normalised
homogeneous pairs on `P¹⁺(ℂ)`.

The critical points are the roots of the Wronskian
    W(z) = p′(z)·q(z) − p(z)·q′(z),
a polynomial of degree ≤ 2d−2 for a degree-d map.  By the Riemann-Hurwitz
theorem, f has exactly 2d−2 critical points (counted with multiplicity);
the returned list removes duplicates within chordal distance 10^{-aproxprecision}.

By default (`check_infinity=true`) `∞ = [1:0]` is included when it is a
critical point (detected when deg(W) < 2d−2, i.e. some multiplicity is at ∞).
This is required for the completeness of the critical-orbit analysis (every
attracting cycle attracts *some* critical point, which may be ∞); pass
`check_infinity=false` to list only the finite critical points.

# Returns
`Vector{Tuple{Complex{Float64},Complex{Float64}}}`.
"""
function critical_points(
        coefficientlistnum :: Vector{T},
        coefficientlistden :: Vector{T};
        aproxprecision  :: Int  = 8,
        check_infinity  :: Bool = true) where {T <: Number}

    cnum = ComplexF64.(coefficientlistnum)
    cden = ComplexF64.(coefficientlistden)
    d    = max(length(cnum), length(cden)) - 1
    tol  = 1.0 / 10^aproxprecision

    # Wronskian  W(z) = p′(z)·q(z) − p(z)·q′(z)
    p_poly  = Polynomial(cnum)
    q_poly  = Polynomial(cden)
    wron    = derivative(p_poly) * q_poly - p_poly * derivative(q_poly)
    wcoeffs = collect(coeffs(wron))
    while length(wcoeffs) > 1 && abs(last(wcoeffs)) < 1e-12
        pop!(wcoeffs)
    end

    result = Tuple{Complex{Float64},Complex{Float64}}[]

    # Finite critical points (roots of Wronskian)
    if !(length(wcoeffs) == 1 && abs(wcoeffs[1]) < 1e-12)
        for r in roots(Polynomial(wcoeffs))
            pt = _homogeneous_normalize(
                (Complex{Float64}(r), complex(1.0)), aproxprecision)
            abs(pt[1]) + abs(pt[2]) < tol && continue          # skip super-zero
            any(chordal_metric(pt, ex) < tol * 10 for ex in result) && continue
            push!(result, pt)
        end
    end

    # ∞ = [1:0] is a critical point when Wronskian degree < 2d−2
    if check_infinity
        expected_deg = 2 * d - 2
        actual_deg   = length(wcoeffs) - 1
        if actual_deg < expected_deg
            inf_pt = (complex(1.0), complex(0.0))
            any(chordal_metric(inf_pt, ex) < tol * 10 for ex in result) ||
                push!(result, inf_pt)
        end
    end

    return result
end

"""
    critical_orbit_analysis(coefficientlistnum, coefficientlistden;
                            max_iter=600, aproxprecision=8,
                            max_period=30)

Classify the orbit of **every critical point** of `f = p/q` under iteration.

For each critical point the algorithm:
1. Runs `max_iter ÷ 2` warmup steps to escape the transient.
2. Searches for the smallest period `q ≤ max_period` with
   `chordal_metric(y, fᵠ(y)) < 10⁻⁵` (orbit inside the cycle neighbourhood).
3. Computes `c = (∏ₖ f^#(zₖ))^{1/q}` via the homogeneous spherical-derivative
   formula of [Álvarez et al. 2023, Def. 16].
4. Labels `:superattracting` if `c < 10⁻⁸`, `:attracting` if `c < 0.9999`,
   `:repelling` if `c > 1.01` (the orbit has landed on a repelling cycle),
   `:indeterminate` otherwise.
5. *(When `detect_parabolic=true`)* For marginal cycles (`c ≥ 0.9999`), applies
   Birkhoff average acceleration (`_classify_marginal`) to distinguish
   `:parabolic` components from quasi-periodic ones, then attempts to
   classify the latter as `:siegel` (Siegel disk) or `:herman` (Herman ring)
   via rotation-number estimation and winding-number tests.

By Fatou's theorem this procedure is **complete**: every attracting cycle is
found because it must attract at least one critical point.

# Returns
`Vector{CriticalOrbitResult}` — one entry per critical point.
Possible labels: `:superattracting`, `:attracting`, `:parabolic`,
`:siegel`, `:herman`, `:repelling`, `:indeterminate`.
"""
function critical_orbit_analysis(
        coefficientlistnum :: Vector{T},
        coefficientlistden :: Vector{T};
        max_iter          :: Int  = 600,
        aproxprecision    :: Int  = 8,
        max_period        :: Int  = 30,
        check_infinity    :: Bool = true,
        detect_parabolic  :: Bool = true,
        N_birkhoff        :: Int  = 800) where {T <: Number}

    cnum   = ComplexF64.(coefficientlistnum)
    cden   = ComplexF64.(coefficientlistden)
    d      = max(length(cnum), length(cden)) - 1
    tol    = 1.0 / 10^aproxprecision
    warmup = max_iter ÷ 2

    hpair  = _pair_of_functions(cnum, cden)
    crits  = critical_points(cnum, cden;
                 aproxprecision = aproxprecision,
                 check_infinity = check_infinity)

    results = CriticalOrbitResult[]

    for cpt in crits
        q, y = _detect_period_orbit(hpair, cpt, warmup, tol, max_period)

        if q == 0
            # Orbit did not converge to any periodic cycle within max_period.
            # First test for a slowly converging parabolic cycle (Leau–Fatou);
            # otherwise this is the typical case for Siegel disks and Herman
            # rings (the critical orbit stays quasi-periodic).
            if detect_parabolic
                ql = _loose_period(hpair, y, max_period)
                lf = ql > 0 ? _parabolic_from_orbit(hpair, y, ql) : nothing
                if lf !== nothing
                    push!(results, CriticalOrbitResult(
                        cpt, :parabolic, lf.period, lf.cycle_points, 1.0,
                        Float64(lf.rotation)))
                    continue
                end
            end
            if detect_parabolic
                qp_lbl, rho = _classify_quasi_periodic(
                    hpair, cnum, cden, d, y, crits;
                    N_orbit = N_birkhoff)
                push!(results, CriticalOrbitResult(
                    cpt, qp_lbl, 0,
                    Tuple{Complex{Float64},Complex{Float64}}[], 1.0, rho))
            else
                push!(results, CriticalOrbitResult(
                    cpt, :indeterminate, 0,
                    Tuple{Complex{Float64},Complex{Float64}}[], 1.0))
            end
            continue
        end

        # Collect the q points of the detected cycle
        cycle_pts = Tuple{Complex{Float64},Complex{Float64}}[]
        curr = y
        for _ in 1:q
            push!(cycle_pts, curr)
            curr = _rational_function(hpair, curr)
        end

        c = _lyapunov_of_cycle(cnum, cden, d, cycle_pts)

        label = if c < 1e-8
            :superattracting
        elseif c < 0.9999
            :attracting
        elseif c > 1.01
            # The orbit has landed exactly on a repelling cycle (the critical
            # point is pre-periodic to it), so it lies in the Julia set.  Do
            # not send it to the marginal (parabolic) classifier: the Birkhoff
            # averages start at log f^#(critical point) = −∞ and creep up
            # monotonically, which mimics the parabolic signature.
            :repelling
        else
            :indeterminate
        end

        if label == :indeterminate && detect_parabolic
            lf = _parabolic_from_orbit(hpair, y, q)
            if lf !== nothing
                push!(results, CriticalOrbitResult(
                    cpt, :parabolic, lf.period, lf.cycle_points, 1.0,
                    Float64(lf.rotation)))
                continue
            end
        end

        if label == :indeterminate
            # Attempt to separate parabolic from Siegel/Herman via Birkhoff averages
            if detect_parabolic
                label2, c2 = _classify_marginal(hpair, cnum, cden, d, cpt,
                                                q, cycle_pts, c;
                                                N_birkhoff = N_birkhoff)
                if label2 == :parabolic
                    push!(results, CriticalOrbitResult(cpt, :parabolic, q, cycle_pts, 1.0))
                elseif label2 == :attracting
                    push!(results, CriticalOrbitResult(cpt, :attracting, q, cycle_pts, c2))
                else
                    # _classify_marginal returned :indeterminate but a cycle WAS found.
                    # Could be a Siegel disk with a near-resonant period; try QP test.
                    qp_lbl, rho = _classify_quasi_periodic(
                        hpair, cnum, cden, d, y, crits;
                        N_orbit = N_birkhoff)
                    if qp_lbl !== :indeterminate
                        push!(results, CriticalOrbitResult(
                            cpt, qp_lbl, q, cycle_pts, c, rho))
                    else
                        push!(results, CriticalOrbitResult(
                            cpt, :indeterminate, 0,
                            Tuple{Complex{Float64},Complex{Float64}}[], c))
                    end
                end
            else
                push!(results, CriticalOrbitResult(
                    cpt, :indeterminate, 0,
                    Tuple{Complex{Float64},Complex{Float64}}[], c))
            end
        else
            push!(results, CriticalOrbitResult(cpt, label, q, cycle_pts, c))
        end
    end

    return results
end

"""
    max_attracting_period(coefficientlistnum, coefficientlistden;
                          max_iter=600, aproxprecision=8,
                          max_period=30)

Return the **maximum period** `P` of any attracting or superattracting cycle
of `f = p/q`, found by tracing the orbits of all critical points.

By Fatou's theorem this is **complete**: there is no attracting cycle of
period `> P`.  Returns `0` when no attracting cycle is detected (all Fatou
components are parabolic, Siegel, or Herman, or `max_period` is too small).

# Example
```julia
using RiemannBasins
# Newton for z³−1  (three attracting fixed points, period 1)
num = complex([1.0, 0.0, 0.0, 2.0]);  den = complex([0.0, 0.0, 3.0, 0.0])
max_attracting_period(num, den)        # → 1

# Basilica  z²−1  (attracting 2-cycle  {0, −1})
num2 = complex([-1.0, 0.0, 1.0]);  den2 = complex([1.0])
max_attracting_period(num2, den2)      # → 2
```
"""
function max_attracting_period(
        coefficientlistnum :: Vector{T},
        coefficientlistden :: Vector{T};
        max_iter        :: Int  = 600,
        aproxprecision  :: Int  = 8,
        max_period      :: Int  = 30,
        check_infinity  :: Bool = true) where {T <: Number}

    results = critical_orbit_analysis(
        coefficientlistnum, coefficientlistden;
        max_iter       = max_iter,
        aproxprecision = aproxprecision,
        max_period     = max_period,
        check_infinity = check_infinity)

    P = 0
    for r in results
        r.label in (:attracting, :superattracting) && (P = max(P, r.period))
    end
    return P
end

"""
    print_critical_orbit_summary(coefficientlistnum, coefficientlistden; kwargs...)

Print a human-readable table of all critical orbits and their classifications.
Accepts the same keyword arguments as `critical_orbit_analysis`.

Useful as a quick sanity check before running a full basin portrait, to verify
that all attracting cycles have been found and to determine the correct value
of `p` for `basin_portrait_pcycle`.

# Example
```julia
using RiemannBasins
num2 = complex([-1.0, 0.0, 1.0]);  den2 = complex([1.0])
print_critical_orbit_summary(num2, den2)
# Critical orbit analysis   degree = 2,  1 critical point(s)
# ──────────────────────────────────────────────────────────────────
# #    Critical point (z, t)                Label              Period  c
# ──────────────────────────────────────────────────────────────────
# 1    (0.0 + 0.0im, 1.0 + 0.0im)           attracting         2       0.5
# ──────────────────────────────────────────────────────────────────
# Maximum attracting period  P = 2
# By Fatou's theorem, f has no attracting cycle of period > P.
```
"""
function print_critical_orbit_summary(
        coefficientlistnum :: Vector{T},
        coefficientlistden :: Vector{T};
        kwargs...) where {T <: Number}

    results = critical_orbit_analysis(coefficientlistnum, coefficientlistden; kwargs...)
    d   = max(length(coefficientlistnum), length(coefficientlistden)) - 1
    sep = "─"^68

    println("\nCritical orbit analysis   degree = $(d),  $(length(results)) critical point(s)")
    println(sep)
    println(rpad("#",  5)  *
            rpad("Critical point (z, t)", 38) *
            rpad("Label", 18) *
            rpad("Period", 8) *
            "c")
    println(sep)

    for (i, r) in enumerate(results)
        z, t     = r.critical_point
        pt_str   = "($(round(z, digits=4)), $(round(t, digits=4)))"
        per_str  = r.period == 0 ? "—" : string(r.period)
        c_str    = r.label == :indeterminate ? "—" :
                   string(round(r.lyapunov_constant, digits=6))
        println(rpad(string(i), 5)  *
                rpad(pt_str, 38) *
                rpad(string(r.label), 18) *
                rpad(per_str, 8) *
                c_str)
    end

    println(sep)
    P = maximum((r.period for r in results
                 if r.label in (:attracting, :superattracting)), init = 0)
    println("Maximum attracting period  P = $(P)")
    println("By Fatou's theorem, f has no attracting cycle of period > P.\n")

    return results
end


# ──────────────────────────────────────────────────────────────────────────────
# §15  Spherical subdivision  —  basin_sphere_data, basin_measure
# ──────────────────────────────────────────────────────────────────────────────
#
# Reference: Gutiérrez, Hernández, Magreñán, Rivas (2016).
#   "Measures of the basins of attracting n-cycles for the relaxed Newton's method."
#
# The Riemann sphere S² is covered by  6 × 4^k  near-equal spherical
# quadrilaterals obtained by projecting the uniformly-subdivided faces of the
# circumscribed unit cube.  For each cell the orbit of its spherical centroid
# is iterated to identify the attractor.  The radial projection of the cube
# is NOT equal-area (corner cells are up to ≈5 times smaller than face-centre
# cells), so each cell is weighted by its exact solid angle (closed formula,
# see `_cubic_sphere_weights`); equal weights 4π/(6·4^k) would give an
# O(1) bias that does not vanish as k → ∞.

"""
    SphereBasinData

Result of [`basin_sphere_data`](@ref).

Fields
------
- `points`           — cell-centre positions on S² as `NTuple{3,Float64}`.
- `basin_indices`    — attractor index for each cell (0 = not converged / Julia set,
                        k ≥ 1 = converged to `fixed_point_list[k]`).
- `fixed_point_list` — attractor list (homogeneous pairs); last entry is always
                        ∞ = `(1+0im, 0+0im)`.
- `cell_area`        — mean spherical area per cell, `4π / total_cells`
                        (for reference only; cells are not equal-area).
- `subdivision`      — subdivision level `k` used (`6 × 4^k` cells total).
- `total_cells`      — `6 × 4^subdivision`.
- `cell_weights`     — exact spherical area (solid angle) of each cell;
                        `sum(cell_weights) == 4π`.  Used by [`basin_measure`](@ref).
"""
struct SphereBasinData
    points           :: Vector{NTuple{3,Float64}}
    basin_indices    :: Vector{Int}
    fixed_point_list :: Vector{Tuple{Complex{Float64},Complex{Float64}}}
    cell_area        :: Float64
    subdivision      :: Int
    total_cells      :: Int
    cell_weights     :: Vector{Float64}
end

"""
    _cubic_sphere_points(subdivision) -> Vector{NTuple{3,Float64}}

Generate cell-centre positions for the cubic subdivision of S² at level
`subdivision` (`6 × 4^subdivision` cells).

The unit cube faces are subdivided into `n × n` grids with `n = 2^subdivision`;
each grid-cell centre is projected radially onto S².

The 6 faces (and their parameter directions):
- Face 1 `(u, v, +1)` — top   (+z)
- Face 2 `(u, v, −1)` — bottom (−z)
- Face 3 `(+1, u, v)` — right  (+x)
- Face 4 `(−1, u, v)` — left   (−x)
- Face 5 `(u, +1, v)` — front  (+y)
- Face 6 `(u, −1, v)` — back   (−y)
"""
function _cubic_sphere_points(subdivision::Int)::Vector{NTuple{3,Float64}}
    n      = 2^subdivision          # cells per edge per face
    step   = 2.0 / n                # cell width in parameter space [-1,1]
    c0     = -1.0 + step / 2.0     # centre of first cell

    # 6 face parametrisations: (u,v) ∈ [-1,1]² → cube point
    face_maps = (
        (u, v) -> ( u,  v,  1.0),  # +z top
        (u, v) -> ( u,  v, -1.0),  # -z bottom
        (u, v) -> ( 1.0,  u,  v),  # +x right
        (u, v) -> (-1.0,  u,  v),  # -x left
        (u, v) -> ( u,  1.0,  v),  # +y front
        (u, v) -> ( u, -1.0,  v),  # -y back
    )

    total  = 6 * n * n
    points = Vector{NTuple{3,Float64}}(undef, total)
    idx    = 0

    for face_map in face_maps
        for j in 0:(n-1), i in 0:(n-1)
            u = c0 + i * step
            v = c0 + j * step
            x, y, z = face_map(u, v)
            r = sqrt(x*x + y*y + z*z)
            idx += 1
            points[idx] = (x/r, y/r, z/r)
        end
    end
    return points
end

# Solid angle subtended at the origin by the rectangle [x₁,x₂]×[y₁,y₂] of
# the plane at distance 1:  Ω = F(x₂,y₂) − F(x₁,y₂) − F(x₂,y₁) + F(x₁,y₁),
# F(x,y) = atan(x·y / √(1+x²+y²)).
_rect_F(x, y) = atan(x * y / sqrt(1 + x * x + y * y))
_rect_solid_angle(x1, x2, y1, y2) =
    _rect_F(x2, y2) - _rect_F(x1, y2) - _rect_F(x2, y1) + _rect_F(x1, y1)

"""
    _cubic_sphere_weights(subdivision) -> Vector{Float64}

Exact spherical area (solid angle) of each cell of the cubic subdivision, in
the same order as [`_cubic_sphere_points`](@ref).  The weights sum to `4π`;
the ratio between the largest (face centre) and smallest (cube corner) cell
tends to `3√3 ≈ 5.2`.
"""
function _cubic_sphere_weights(subdivision::Int)::Vector{Float64}
    n    = 2^subdivision
    step = 2.0 / n
    face = Vector{Float64}(undef, n * n)
    idx  = 0
    for j in 0:(n-1), i in 0:(n-1)
        u1 = -1.0 + i * step;  v1 = -1.0 + j * step
        idx += 1
        face[idx] = _rect_solid_angle(u1, u1 + step, v1, v1 + step)
    end
    return repeat(face, 6)     # the six faces are congruent
end

"""
    _sphere_to_homogeneous(pt) -> Tuple{ComplexF64, ComplexF64}

Convert a unit-sphere point `pt = (x₁, x₂, x₃)` to homogeneous coordinates
`[z : t]` via the inverse stereographic projection from the north pole.

Convention (consistent with `sphere_bijection`):
- North pole (0, 0, +1) → `∞` = `[1 : 0]`
- South pole (0, 0, −1) → `0` = `[0 : 1]`
- Generic point         → `z = (x₁ + i x₂)/(1 − x₃)`, `t = 1`
"""
function _sphere_to_homogeneous(
        pt::NTuple{3,Float64})::Tuple{Complex{Float64},Complex{Float64}}

    x1, x2, x3 = pt
    if x3 >= 1.0 - 1e-10          # north pole / near ∞
        return (complex(1.0), complex(0.0))
    else
        z = complex(x1, x2) / (1.0 - x3)
        return (z, complex(1.0))
    end
end

"""
    basin_sphere_data(coefficientlistnum, coefficientlistden;
                      subdivision=5, aproxprecision=8, iterprecision=8, iter=200)
                      -> SphereBasinData

Compute basin membership for the cubic subdivision of the Riemann sphere S².

For each of the `6 × 4^subdivision` cells the orbit of the cell-centre
representative is iterated until it converges to an attractor or the iteration
limit `iter` is reached (algorithm of Gutiérrez, Hernández, Magreñán, Rivas 2016).

**Subdivision levels and cell counts:**
| `subdivision` | cells    | approx. cell area (°) |
|:---:|----------|:---:|
|  4  | 1 536    | 8.2 msr  |
|  5  | 6 144    | 2.0 msr  |
|  6  | 24 576   | 0.51 msr |
|  7  | 98 304   | 0.13 msr |

# Arguments
- `coefficientlistnum`, `coefficientlistden` — numerator / denominator
  coefficients, **constant term first** (Polynomials.jl convention).
- `subdivision::Int` — subdivision level (default `5`; gives 6 144 cells).
- `aproxprecision::Int` — decimal digits for attractor identification
  (tolerance `c₂ = 10^{-aproxprecision}`, default `8`).
- `iterprecision::Int` — decimal digits for Cauchy convergence test
  (tolerance `c₁ = 10^{-iterprecision}`, default `8`).
- `iter::Int` — maximum orbit steps per cell (default `200`).

# Returns
A [`SphereBasinData`](@ref) struct.

# Example
```julia
using RiemannBasins
# Newton's method for z³ − 1:  f(z) = (2z³+1)/(3z²)
num = complex([1.0, 0.0, 0.0, 2.0])
den = complex([0.0, 0.0, 3.0, 0.0])
data = basin_sphere_data(num, den; subdivision=5)
areas = basin_measure(data)        # Dict: attractor index → area (steradians)
```
"""
function basin_sphere_data(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T};
        subdivision   ::Int = 5,
        aproxprecision::Int = 8,
        iterprecision ::Int = 8,
        iter          ::Int = 200,
        stopping      ::Symbol = :residual) where {T<:Number}

    cnum = ComplexF64.(coefficientlistnum)
    cden = ComplexF64.(coefficientlistden)

    # 1. Build rational function and find attractors
    hpair = _pair_of_functions(cnum, cden)
    _, _, finitelist = fixed_points(cnum, cden, aproxprecision)
    fp_list = Vector{Tuple{Complex{Float64},Complex{Float64}}}(finitelist)
    push!(fp_list, (complex(1.0), complex(0.0)))   # ∞ always last
    traps = _traps_for(stopping, cnum, cden, fp_list)

    # 2. Generate cubic subdivision of S²
    pts   = _cubic_sphere_points(subdivision)
    total = length(pts)

    # 3. Classify each cell
    basin_idx = Vector{Int}(undef, total)
    for k in eachindex(pts)
        pt_hom = _sphere_to_homogeneous(pts[k])
        pos, _, _ = _position_iteration(
            fp_list, aproxprecision, iterprecision, pt_hom, hpair, iter;
            traps = traps)
        basin_idx[k] = max(0, pos)   # -1 (super-zero) → 0
    end

    cell_area = 4π / total
    return SphereBasinData(pts, basin_idx, fp_list, cell_area, subdivision, total,
                           _cubic_sphere_weights(subdivision))
end

"""
    basin_measure(data::SphereBasinData) -> Dict{Int,Float64}

Estimate the spherical area of each basin from a [`SphereBasinData`](@ref) result.

Returns a `Dict` mapping attractor index → estimated area (steradians).
Key `0` collects non-converged / Julia-set cells.

Each cell contributes its exact spherical area (`data.cell_weights`), so
the estimate converges to the true area as `subdivision → ∞` (up to the
cells meeting the basin boundary).  Counting cells with the uniform weight
`4π / total_cells` would be biased, because the radial projection of the
cube is not equal-area.

**Initial efficiency** (Gutiérrez et al. 2016, Definition 2.14):
the probability that a uniformly-random point on S² converges to a
*finite* attracting fixed point equals `(sum of finite-basin areas) / 4π`.
"""
function basin_measure(data::SphereBasinData)::Dict{Int,Float64}
    areas = Dict{Int,Float64}()
    for (idx, w) in zip(data.basin_indices, data.cell_weights)
        areas[idx] = get(areas, idx, 0.0) + w
    end
    return areas
end

"""
    basin_measure(coefficientlistnum, coefficientlistden; kwargs...) -> Dict{Int,Float64}

Convenience wrapper: compute [`basin_sphere_data`](@ref) and return basin areas.

All keyword arguments are forwarded to `basin_sphere_data`
(`subdivision`, `aproxprecision`, `iterprecision`, `iter`).

# Example
```julia
num = complex([1.0, 0.0, 0.0, 2.0])   # Newton for z³−1
den = complex([0.0, 0.0, 3.0, 0.0])
areas = basin_measure(num, den; subdivision=6)
# Basin of ∞ has index == length(fp_list)
```
"""
function basin_measure(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T};
        kwargs...) where {T<:Number}
    data = basin_sphere_data(coefficientlistnum, coefficientlistden; kwargs...)
    return basin_measure(data)
end

# ──────────────────────────────────────────────────────────────────────────────

# ──────────────────────────────────────────────────────────────────────────────
# §15b  Spherical basin data and measure for p-cycles
# ──────────────────────────────────────────────────────────────────────────────

"""
    basin_sphere_data_pcycle(cnum, cden, p; kwargs...) -> SphereBasinData

Like [`basin_sphere_data`](@ref) but classifies basins of **attracting
p-cycles** instead of fixed points.

Uses [`critical_orbit_analysis`](@ref) to locate the cycle points, then
classifies each cubic-subdivision cell by proximity to the nearest cycle
point under iteration of `f`.  The `fixed_point_list` field of the returned
[`SphereBasinData`](@ref) contains the flat list of all cycle points (p per
cycle) followed by `[1:0]` (∞) as the last entry.

Basin index meaning:
- `0`  — no convergence (Julia set / indeterminate)
- `k`  — converged to cycle number `k` (1-indexed among attracting p-cycles)
- last index — converged to ∞ (always included)

# Arguments
- `p::Int` — the period of the cycles to measure.

# Keyword arguments
Same as [`basin_sphere_data`](@ref): `subdivision`, `aproxprecision`,
`iterprecision`, `iter`.
"""
function basin_sphere_data_pcycle(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T},
        p::Int;
        subdivision   ::Int = 5,
        aproxprecision::Int = 8,
        iterprecision ::Int = 8,
        iter          ::Int = 200,
        stopping      ::Symbol = :residual) where {T<:Number}

    cnum  = ComplexF64.(coefficientlistnum)
    cden  = ComplexF64.(coefficientlistden)
    hpair = _pair_of_functions(cnum, cden)
    tol_c = 1.0 / 10^aproxprecision

    # ── Step 1: locate attracting p-cycle points ───────────────────────────
    crit = critical_orbit_analysis(cnum, cden;
               aproxprecision = aproxprecision,
               max_iter       = iter)

    # Collect distinct attracting p-cycles
    # Each entry in `cycle_groups`: Vector of p homogeneous points
    cycle_groups = Vector{Vector{Tuple{Complex{Float64},Complex{Float64}}}}()
    for r in crit
        r.period != p && continue
        r.label ∉ (:attracting, :superattracting) && continue
        isempty(r.cycle_points) && continue
        # Deduplicate: skip if first point already in a known cycle
        ref = r.cycle_points[1]
        # ∞ as an attracting fixed point is appended below as the last
        # attractor; do not list it twice (critical_orbit_analysis now
        # includes the critical point ∞ by default).
        p == 1 && chordal_metric(ref, (complex(1.0), complex(0.0))) < tol_c && continue
        already = any(cycle_groups) do grp
            any(grp) do q
                chordal_metric(ref, q) < tol_c
            end
        end
        already && continue
        push!(cycle_groups, r.cycle_points)
    end

    # ── Step 2: build flat fp_list and cycle_map ───────────────────────────
    # fp_list: all cycle points (cycle 1 first, then cycle 2, …), then ∞
    # cycle_map[fp_index] = cycle_index (1-based)
    fp_list  = Vector{Tuple{Complex{Float64},Complex{Float64}}}()
    cycle_map = Int[]

    for (cidx, grp) in enumerate(cycle_groups)
        for pt in grp
            push!(fp_list, pt)
            push!(cycle_map, cidx)
        end
    end
    # Always include ∞ as last attractor
    push!(fp_list, (complex(1.0), complex(0.0)))
    inf_idx = length(cycle_groups) + 1
    push!(cycle_map, inf_idx)
    # Trapping discs of f^p at each cycle point: an f-orbit entering one of
    # them converges to the corresponding cycle.
    traps = stopping === :residual ? nothing :
            _traps_for(stopping, _rational_iterate(cnum, cden, p)..., fp_list)

    # ── Step 3: classify cubic-subdivision cells ───────────────────────────
    pts   = _cubic_sphere_points(subdivision)
    total = length(pts)
    basin_idx = Vector{Int}(undef, total)

    for k in eachindex(pts)
        pt_hom = _sphere_to_homogeneous(pts[k])
        pos, _, _ = _position_iteration(
            fp_list, aproxprecision, iterprecision, pt_hom, hpair, iter;
            traps = traps)
        basin_idx[k] = pos > 0 ? cycle_map[pos] : 0
    end

    cell_area = 4π / total
    return SphereBasinData(pts, basin_idx, fp_list, cell_area, subdivision, total,
                           _cubic_sphere_weights(subdivision))
end

"""
    basin_measure_pcycle(cnum, cden, p; kwargs...) -> Dict{Int,Float64}

Convenience wrapper: calls [`basin_sphere_data_pcycle`](@ref) and returns
the area dictionary from [`basin_measure`](@ref).

Keys:
- `0`   — Julia set / non-converged cells
- `k>0` — k-th attracting p-cycle (numbered as found by
           [`critical_orbit_analysis`](@ref))
- last  — basin of ∞
"""
function basin_measure_pcycle(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T},
        p::Int;
        kwargs...) where {T<:Number}
    data = basin_sphere_data_pcycle(
               coefficientlistnum, coefficientlistden, p; kwargs...)
    return basin_measure(data)
end

# §16  GLMakie sphere portrait stub
# ──────────────────────────────────────────────────────────────────────────────

"""
    basin_sphere_portrait_3d(coefficientlistnum, coefficientlistden; kwargs...)

Render the basin portrait on the actual Riemann sphere S² with **GLMakie**
(OpenGL, interactive rotation).

Requires `using GLMakie` before calling — the extension is loaded automatically
when GLMakie is in scope.

Keyword arguments (forwarded to the extension):
- `subdivision::Int` — cubic-subdivision level (default `5`; gives 6 144 cells).
- `aproxprecision`, `iterprecision`, `iter` — same meaning as `basin_sphere_data`.
- `gseed::RGB{Float64}` — seed colour for the LCHab basin palette.
- `colorblind::Bool` — use the Okabe-Ito palette (default `false`).
- `show_plot::Bool` — display window (default `true`).
- `savepath::String` — save figure to this path (empty = no save).
"""
function basin_sphere_portrait_3d(args...; kwargs...)
    error("""
basin_sphere_portrait_3d requires GLMakie.
Add  `using GLMakie`  before calling this function.
""")
end


# ──────────────────────────────────────────────────────────────────────────────
# §17  HTML sphere portrait (pure Julia – no GLMakie required)
# ──────────────────────────────────────────────────────────────────────────────

"""
    basin_sphere_portrait_html(coefficientlistnum, coefficientlistden; kwargs...)

Export the basin portrait on S² as a **self-contained HTML file** that uses
Three.js and OrbitControls so collaborators can rotate the sphere in any
modern browser — no Julia or GLMakie required.

## Keyword arguments
| Keyword          | Default            | Description                                  |
|------------------|--------------------|----------------------------------------------|
| `ntheta`         | `150`              | Latitude grid points                         |
| `nphi`           | `300`              | Longitude grid points (nphi+1 columns used)  |
| `aproxprecision` | `8`                | Convergence tolerance (10^-p)                |
| `iterprecision`  | `8`                | Same as `basin_sphere_data`                  |
| `iter`           | `200`              | Maximum iteration count                      |
| `bands`          | `6.0`              | Banding frequency (0.0 = no banding)         |
| `smooth`         | `true`             | Kœnigs/Böttcher smooth count (`false` = integer counts) |
| `gseed`          | `RGB(0.2,0.6,0.9)` | Seed colour for LCHab basin palette          |
| `colorblind`     | `false`            | Use Okabe-Ito palette instead (kept for backward compat) |
| `palette`        | `:lchab`           | Colour mode: `:lchab`, `:okabe`, `:grayscale` |
| `htmlpath`       | `"basin_sphere.html"` | Output path for the HTML file             |
| `title`          | `"Basin portrait on S²"` | Page title shown in the browser        |

Returns the `htmlpath` string.
"""
function basin_sphere_portrait_html(
        coefficientlistnum::Vector{T},
        coefficientlistden::Vector{T};
        ntheta        ::Int          = 150,
        nphi          ::Int          = 300,
        aproxprecision::Int          = 8,
        iterprecision ::Int          = 8,
        iter          ::Int          = 200,
        bands         ::Float64      = 6.0,
        smooth        ::Bool         = true,
        gseed         ::RGB{Float64} = RGB{Float64}(0.2, 0.6, 0.9),
        colorblind    ::Bool         = false,
        palette       ::Symbol       = :lchab,
        htmlpath      ::String       = "basin_sphere.html",
        title         ::String       = "Basin portrait on S²") where {T<:Number}

    # ── 1. Build rational-map internals ──────────────────────────────────────
    cnum  = ComplexF64.(coefficientlistnum)
    cden  = ComplexF64.(coefficientlistden)
    hpair = _pair_of_functions(cnum, cden)
    _, _, finitelist = fixed_points(cnum, cden, aproxprecision)
    fp_list = Vector{Tuple{Complex{Float64},Complex{Float64}}}(finitelist)
    push!(fp_list, (complex(1.0), complex(0.0)))
    nfixed = length(fp_list)
    cmap   = _build_colormap(nfixed, gseed; colorblind = colorblind, palette = palette)
    rates  = _rates_or_flat(smooth, cnum, cden, fp_list)

    # ── 2. Grid ──────────────────────────────────────────────────────────────
    thetas = range(1e-4, π - 1e-4, length = ntheta)
    ncols  = nphi + 1

    X = Float64[sin(θ) * cos(φ)
                for θ in thetas, φ in range(0.0, 2π, length = ncols)]
    Y = Float64[sin(θ) * sin(φ)
                for θ in thetas, φ in range(0.0, 2π, length = ncols)]
    Z = Float64[cos(θ)
                for θ in thetas, φ in range(0.0, 2π, length = ncols)]

    # ── 3. Classify ──────────────────────────────────────────────────────────
    basin_idx = Matrix{Int}(undef, ntheta, ncols)
    iter_mat  = Matrix{Int}(undef, ntheta, ncols)
    resid_mat = Matrix{Float64}(undef, ntheta, ncols)
    tol_c     = 1.0 / 10^aproxprecision

    Threads.@threads for j in 1:nphi
        for i in 1:ntheta
            x3 = Z[i, j]
            pt_hom = x3 >= 1.0 - 1e-10 ?
                (complex(1.0), complex(0.0)) :
                (complex(X[i, j], Y[i, j]) / (1.0 - x3), complex(1.0))
            pos, n, residual = _position_iteration(
                fp_list, aproxprecision, iterprecision, pt_hom, hpair, iter)
            basin_idx[i, j] = max(0, pos)
            iter_mat[i, j]  = n
            resid_mat[i, j] = residual
        end
    end
    # close the φ-seam (column ncols repeats column 1)
    basin_idx[:, ncols] = basin_idx[:, 1]
    iter_mat[:, ncols]  = iter_mat[:, 1]
    resid_mat[:, ncols] = resid_mat[:, 1]

    # ── 4. Per-vertex RGB bytes ───────────────────────────────────────────────
    nv        = ntheta * ncols
    rgb_bytes = Vector{UInt8}(undef, 3 * nv)
    for i in 1:ntheta, j in 1:ncols
        v = (i - 1) * ncols + (j - 1)   # 0-indexed vertex in JS
        k = basin_idx[i, j]
        c = cmap[k <= 0 ? 1 : min(k + 1, length(cmap))]
        if k > 0 && bands > 0.0
            r   = max(resid_mat[i, j], 1e-15)
            tv  = max(tol_c, 1e-15)
            lr  = _smooth_correction(r, tv, rates[k])
            ts  = clamp(Float64(iter_mat[i, j]) + lr, 0.0, Float64(iter))
            if palette == :grayscale
                c = _modulate_gray(c, ts, Float64(iter); bands = bands)
            else
                c = _modulate_lab(c, ts, Float64(iter); bands = bands)
            end
        end
        rgb_bytes[3v + 1] = round(UInt8, clamp(red(c),   0.0, 1.0) * 255)
        rgb_bytes[3v + 2] = round(UInt8, clamp(green(c), 0.0, 1.0) * 255)
        rgb_bytes[3v + 3] = round(UInt8, clamp(blue(c),  0.0, 1.0) * 255)
    end

    b64data = Base64.base64encode(rgb_bytes)

    # ── 5. Compose HTML ───────────────────────────────────────────────────────
    html = string(
        "<!DOCTYPE html>\n",
        "<html lang=\"en\">\n",
        "<head>\n",
        "<meta charset=\"utf-8\">\n",
        "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n",
        "<title>", title, "</title>\n",
        "<style>\n",
        "  * { margin: 0; padding: 0; box-sizing: border-box; }\n",
        "  body { background: #000; overflow: hidden; }\n",
        "  canvas { display: block; }\n",
        "  #info {\n",
        "    position: absolute; top: 12px; left: 12px;\n",
        "    color: #ccc; font: 13px/1.5 sans-serif;\n",
        "    pointer-events: none; user-select: none;\n",
        "  }\n",
        "  #info b { color: #fff; font-size: 15px; }\n",
        "</style>\n",
        "</head>\n",
        "<body>\n",
        "<div id=\"info\"><b>", title, "</b><br>",
        "Drag · scroll to zoom · right-drag to pan</div>\n",
        "<script src=\"https://unpkg.com/three@0.128.0/build/three.min.js\"></script>\n",
        "<script src=\"https://unpkg.com/three@0.128.0/examples/js/controls/OrbitControls.js\"></script>\n",
        "<script>\n",
        "// ── data embedded by RiemannBasins.jl ────────────────────────────────────────────────────────────────────────────────\n",
        "const NTHETA = ", string(ntheta), ";\n",
        "const NPHI   = ", string(nphi), ";\n",
        "const B64    = \"", b64data, "\";\n",
        "\n",
        "// ── decode Base64 → Uint8Array ──────────────────────────────────────────────────────────────────────────────\n",
        "function decodeB64(b64) {\n",
        "  const bin = atob(b64);\n",
        "  const arr = new Uint8Array(bin.length);\n",
        "  for (let k = 0; k < bin.length; k++) arr[k] = bin.charCodeAt(k);\n",
        "  return arr;\n",
        "}\n",
        "const colorBytes = decodeB64(B64);\n",
        "\n",
        "// ── Three.js scene ──────────────────────────────────────────────────────────────────────────────────────\n",
        "const scene    = new THREE.Scene();\n",
        "const W = window.innerWidth, H = window.innerHeight;\n",
        "const camera   = new THREE.PerspectiveCamera(45, W / H, 0.01, 100);\n",
        "camera.position.set(0, 0, 2.6);\n",
        "\n",
        "const renderer = new THREE.WebGLRenderer({ antialias: true });\n",
        "renderer.setPixelRatio(window.devicePixelRatio);\n",
        "renderer.setSize(W, H);\n",
        "document.body.appendChild(renderer.domElement);\n",
        "\n",
        "const controls = new THREE.OrbitControls(camera, renderer.domElement);\n",
        "controls.enableDamping = true;\n",
        "controls.dampingFactor = 0.08;\n",
        "controls.minDistance   = 1.1;\n",
        "controls.maxDistance   = 8.0;\n",
        "\n",
        "// ── build BufferGeometry ───────────────────────────────────────────────────────────────────────────────────\n",
        "const NCOLS = NPHI + 1;\n",
        "const NV    = NTHETA * NCOLS;\n",
        "\n",
        "const positions = new Float32Array(NV * 3);\n",
        "const colorsArr = new Float32Array(NV * 3);\n",
        "\n",
        "for (let i = 0; i < NTHETA; i++) {\n",
        "  const theta = 1e-4 + (Math.PI - 2e-4) * i / (NTHETA - 1);\n",
        "  for (let j = 0; j < NCOLS; j++) {\n",
        "    const phi = 2 * Math.PI * j / NPHI;\n",
        "    const v   = i * NCOLS + j;\n",
        "    positions[v*3]     = Math.sin(theta) * Math.cos(phi);\n",
        "    positions[v*3 + 1] = Math.sin(theta) * Math.sin(phi);\n",
        "    positions[v*3 + 2] = Math.cos(theta);\n",
        "    colorsArr[v*3]     = colorBytes[v*3]     / 255;\n",
        "    colorsArr[v*3 + 1] = colorBytes[v*3 + 1] / 255;\n",
        "    colorsArr[v*3 + 2] = colorBytes[v*3 + 2] / 255;\n",
        "  }\n",
        "}\n",
        "\n",
        "// triangulate the grid (two triangles per cell)\n",
        "const indices = [];\n",
        "for (let i = 0; i < NTHETA - 1; i++) {\n",
        "  for (let j = 0; j < NPHI; j++) {\n",
        "    const a = i       * NCOLS + j;\n",
        "    const b = a + 1;\n",
        "    const c = (i + 1) * NCOLS + j;\n",
        "    const d = c + 1;\n",
        "    indices.push(a, c, b,  b, c, d);\n",
        "  }\n",
        "}\n",
        "\n",
        "const geo = new THREE.BufferGeometry();\n",
        "geo.setAttribute('position', new THREE.BufferAttribute(positions, 3));\n",
        "geo.setAttribute('color',    new THREE.BufferAttribute(colorsArr, 3));\n",
        "geo.setIndex(indices);\n",
        "\n",
        "const mat  = new THREE.MeshBasicMaterial({\n",
        "  vertexColors: true,\n",
        "  side: THREE.DoubleSide\n",
        "});\n",
        "scene.add(new THREE.Mesh(geo, mat));\n",
        "\n",
        "// ── resize handler ──────────────────────────────────────────────────────────────────────────────────────────\n",
        "window.addEventListener('resize', () => {\n",
        "  camera.aspect = window.innerWidth / window.innerHeight;\n",
        "  camera.updateProjectionMatrix();\n",
        "  renderer.setSize(window.innerWidth, window.innerHeight);\n",
        "});\n",
        "\n",
        "// ── render loop ─────────────────────────────────────────────────────────────────────────────────────────────\n",
        "(function animate() {\n",
        "  requestAnimationFrame(animate);\n",
        "  controls.update();\n",
        "  renderer.render(scene, camera);\n",
        "})();\n",
        "</script>\n",
        "</body>\n",
        "</html>\n"
    )

    open(htmlpath, "w") do io
        write(io, html)
    end
    return htmlpath
end


# ──────────────────────────────────────────────────────────────────────────────
# §18  Consistency checks: fixed-point count and holomorphic index formula
# ──────────────────────────────────────────────────────────────────────────────
#
# Milnor (1990 lectures), Lemma 9.1: a rational map of degree d ≥ 1 (f ≢ id)
# has exactly d + 1 fixed points counted with multiplicity.  Theorem 9.2
# (holomorphic fixed point formula): if no multiplier equals 1,
#         Σ_j 1/(1 − λ_j) = 1.
# Applied to f^p, the count d^p + 1 and Möbius inversion give the number
# ν_d(p) = Σ_{k|p} μ(p/k)(d^k + 1) of points of formal period p.

# Pad numerator/denominator to the common degree d.
function _pad_pair(num, den)
    cn = ComplexF64.(num); cd = ComplexF64.(den)
    d  = max(length(cn), length(cd)) - 1
    return vcat(cn, zeros(ComplexF64, d + 1 - length(cn))),
           vcat(cd, zeros(ComplexF64, d + 1 - length(cd))), d
end

# Multiplier of f = [F:G] at a fixed point [a:b], chart-free:
#   λ = J(a,b) / (d μ²),  J = F_z G_t − F_t G_z,  (F,G)(a,b) = μ (a,b).
# (DH has eigenvalue dμ along (a,b); λ is the other eigenvalue divided by μ.)
function _multiplier_hom(cn::Vector{ComplexF64}, cd::Vector{ComplexF64}, d::Int,
                         pt::Tuple{ComplexF64,ComplexF64})
    a, b = pt
    F = _bivariate_poly(cn, a, b, d)
    G = _bivariate_poly(cd, a, b, d)
    μ = abs(a) >= abs(b) ? F / a : G / b
    Fz = _bivariate_poly(_hpoly_dz(cn), a, b, d - 1)
    Ft = _bivariate_poly(_hpoly_dt(cn), a, b, d - 1)
    Gz = _bivariate_poly(_hpoly_dz(cd), a, b, d - 1)
    Gt = _bivariate_poly(_hpoly_dt(cd), a, b, d - 1)
    return (Fz * Gt - Ft * Gz) / (d * μ^2)
end

function _mobius(n::Int)
    n == 1 && return 1
    m, k, q = 1, n, 2
    while q * q <= k
        if k % q == 0
            k ÷= q
            k % q == 0 && return 0
            m = -m
        end
        q += 1
    end
    return k > 1 ? -m : m
end

"""
    fixed_point_check(num, den; aproxprecision=8)

Consistency check of the fixed points of `f = num/den` based on the
holomorphic fixed point formula (Milnor, Lemma 9.1 and Theorem 9.2).

Returns a named tuple with fields
- `points`      — fixed points (homogeneous pairs), ∞ repeated with its multiplicity;
- `multipliers` — complex multipliers λ_j (chart-free formula);
- `count`, `expected` — number of fixed points found and `d + 1`;
- `index_sum`   — Σ 1/(1 − λ_j) (`NaN` if some λ_j ≈ 1);
- `index_error` — `|index_sum − 1|` (`NaN` if some λ_j ≈ 1).

A small `index_error` certifies that no fixed point was lost and that the
multipliers are accurate; a large one signals a numerical problem.
"""
function fixed_point_check(num::Vector{T}, den::Vector{T};
                           aproxprecision::Int = 8) where {T<:Number}
    cn, cd, d = _pad_pair(num, den)
    _, _, finitelist = fixed_points(cn, cd, aproxprecision)
    pts = Tuple{ComplexF64,ComplexF64}[(ComplexF64(z[1]), ComplexF64(z[2]))
                                      for z in finitelist]
    n_inf = (d + 1) - length(pts)            # multiplicity of ∞ as a fixed point
    for _ in 1:n_inf
        push!(pts, (complex(1.0), complex(0.0)))
    end
    λs = [_multiplier_hom(cn, cd, d, pt) for pt in pts]
    parabolic = any(abs(λ - 1) < 1e-6 for λ in λs)
    idx = parabolic ? complex(NaN) : sum(1 / (1 - λ) for λ in λs)
    return (points = pts, multipliers = λs, count = length(pts), expected = d + 1,
            index_sum = idx, index_error = parabolic ? NaN : abs(idx - 1))
end

"""
    cycle_count_check(num, den, p; aproxprecision=8, tol=1e-6)

Check that all periodic points of period `p` have been found: compute the
fixed points of `f^p` (expected `d^p + 1`, Milnor Lemma 9.1), keep those of
exact period `p`, and compare their number with
`ν_d(p) = Σ_{k|p} μ(p/k)(d^k + 1)` (points of formal period `p`).  The two
agree unless some cycle of period dividing `p` has a multiplier that is a
root of unity.

Returns a named tuple with `fixed_points_fp`, `expected_fp`, `exact_period`,
`nu`, `n_cycles = exact_period / p`, the `index_error` of `f^p`, and the
exact-period `points`.
"""
function cycle_count_check(num::Vector{T}, den::Vector{T}, p::Int;
                           aproxprecision::Int = 8,
                           tol::Float64 = 1e-6) where {T<:Number}
    cn, cd, d = _pad_pair(num, den)
    num_p, den_p = _rational_iterate(cn, cd, p)
    chk   = fixed_point_check(num_p, den_p; aproxprecision = aproxprecision)
    hpair = _pair_of_functions(cn, cd)
    proper = [k for k in 1:p-1 if p % k == 0]
    function returns_early(z)
        w = z
        for k in 1:p-1
            w = _rational_function(hpair, w, 15)
            (k in proper && chordal_metric(w, z) < tol) && return true
        end
        return false
    end
    exact = [z for z in unique(chk.points) if !returns_early(z)]
    # ∞ may appear repeated (multiplicity); count exact-period points with
    # multiplicity as listed by fixed_point_check
    n_exact = count(z -> !returns_early(z), chk.points)
    nu = sum(_mobius(p ÷ k) * (d^k + 1) for k in 1:p if p % k == 0)
    return (fixed_points_fp = chk.count, expected_fp = d^p + 1,
            exact_period = n_exact, nu = nu, n_cycles = n_exact / p,
            index_error = chk.index_error, points = exact)
end

export fixed_point_check, cycle_count_check


# ──────────────────────────────────────────────────────────────────────────────
# §19  Green function, equipotentials and external rays of a superattracting
#      basin
# ──────────────────────────────────────────────────────────────────────────────
#
# Let z₀ be a superattracting fixed point of local degree m and ζ the affine
# chart coordinate centred at z₀ (ζ = z − z₀, or ζ = w − w₀ with w = 1/z).
# Near z₀, f reads ζ ↦ aζ^m + …, and the Böttcher coordinate is
# φ = c ζ + O(ζ²) with c^{m−1} = a (Milnor 1990, Thm 6.7).  The Green
# function of the basin with pole at z₀ is
#     G(z) = −lim_{n→∞} m^{−n} log|φ(fⁿ(z))| = −lim m^{−n} log|ζ(fⁿ(z))|,
# positive on the basin, 0 outside, +∞ at z₀, with G(f(z)) = m G(z).  For a
# polynomial and z₀ = ∞ it is the usual G(z) = lim d^{−n} log|fⁿ(z)|.
# Numerically we iterate until |ζ_n| < r_esc and use the first-order
# Böttcher correction
#     G ≈ −(log|c| + log|ζ_n|)/mⁿ,   log|c| ≈ (log|ζ_{n+1}| − m log|ζ_n|)/(m−1),
# which makes G continuous across the jumps of n.  Level sets of G are the
# equipotentials; the sign of Im φ_n (binary decomposition) reveals the
# external rays of angles k/(2mⁿ) (Peitgen–Richter; Milnor §17).

function _chart_coord(pt, first_chart::Bool, c0::ComplexF64)
    z, t = pt
    if first_chart
        abs(t) < 1e-300 && return complex(Inf)
        return z / t - c0
    else
        abs(z) < 1e-300 && return complex(Inf)
        return t / z - c0
    end
end

# Returns (G, n, angle of ζ_n); G = 0 if the orbit does not reach the
# escape disc within maxiter steps (point outside the basin, or too slow).
function _green_point(hpair, first_chart::Bool, c0::ComplexF64, m::Int,
                      pt, maxiter::Int, r_esc::Float64)
    for n in 0:maxiter
        ζ = _chart_coord(pt, first_chart, c0)
        if abs(ζ) < r_esc
            abs(ζ) == 0 && return (Inf, n, 0.0)
            ζ1   = _chart_coord(_rational_function(hpair, pt, 15), first_chart, c0)
            logc = abs(ζ1) > 0 ? (log(abs(ζ1)) - m * log(abs(ζ))) / (m - 1) : 0.0
            return (-(logc + log(abs(ζ))) / Float64(m)^n, n, angle(ζ))
        end
        pt = _rational_function(hpair, pt, 15)
    end
    return (0.0, maxiter, NaN)
end

function _green_setup(num, den, attractor)
    cn, cd, d = _pad_pair(num, den)
    hpair = _pair_of_functions(cn, cd)
    fp = _homogeneous_normalize((ComplexF64(attractor[1]), ComplexF64(attractor[2])))
    first_chart = abs(fp[2]) >= abs(fp[1])
    c0 = first_chart ? fp[1] / fp[2] : fp[2] / fp[1]
    g  = _chart_map(cn, cd, d, first_chart)
    abs(g(c0) - c0) < 1e-7 * (1 + abs(c0)) ||
        throw(ArgumentError("attractor is not a fixed point of f"))
    abs(_multiplier_hom(cn, cd, d, fp)) < 1e-8 ||
        throw(ArgumentError("attractor must be a superattracting fixed point " *
                            "(use f^p for a superattracting p-cycle)"))
    m = _local_degree(hpair, fp, d)
    return hpair, first_chart, c0, m
end

_to_hom(z::Number) = isinf(z) ? (complex(1.0), complex(0.0)) :
                     _homogeneous_normalize((ComplexF64(z), complex(1.0)))

"""
    green_function(num, den, z; attractor=∞, maxiter=500, r_esc=1e-6)

Green function at `z` of the basin of a superattracting fixed point
`attractor` (homogeneous pair; default `∞ = (1, 0)`, the natural choice for
polynomials) of `f = num/den`:

    G(z) = −lim m⁻ⁿ log|ζ(fⁿ(z))|,

where `m` is the local degree and `ζ` the chart coordinate centred at the
attractor.  `G > 0` on the basin, `G = 0` outside it, `G(f(z)) = m·G(z)`.
For a polynomial and `attractor = ∞`, `G(z) = lim d⁻ⁿ log|fⁿ(z)|`.
"""
function green_function(num::Vector{T}, den::Vector{T}, z::Number;
                        attractor = (complex(1.0), complex(0.0)),
                        maxiter::Int = 500, r_esc::Float64 = 1e-6) where {T<:Number}
    hpair, fc, c0, m = _green_setup(num, den, attractor)
    return _green_point(hpair, fc, c0, m, _to_hom(z), maxiter, r_esc)[1]
end

"""
    green_portrait(num, den; attractor=∞, xinterval=(-2,2), yinterval=(-2,2),
                   expprecision=8, maxiter=500, r_esc=1e-6, levels=2,
                   rays=true, line_width=0.06, fade_depth=8.0, hue=250.0,
                   show_plot=true, savepath="", figsize=(1000,1000))

Portrait of the basin of a superattracting fixed point (default `∞`) showing
its Green function: lightness grows with `log_m G`, dark **equipotential**
curves are drawn at `G = mᵏ/levels`-spaced levels (consecutive curves are
mapped to each other by `f` when `levels = 1`), and, if `rays = true`, the
**binary decomposition** (sign of `Im ζ_n` at escape) shades alternate cells
whose boundaries are external rays of angles `k/(2mⁿ)`.  Points outside the
basin (e.g. the filled Julia set of a polynomial) are drawn dark grey.
Equipotentials and cells fade out where `log_m G < −fade_depth`, i.e. close
to the Julia set, where they would be thinner than a pixel.

With `critical_levels = true` the **critical equipotentials**
`G = mᵏ G(ω)` (ω a critical point in the basin other than the attractor) are
drawn in `critical_color`.  For `z² + c` with `c ∉ M`, the level `G = G(0)`
is the figure-eight through `0` that splits off the two discs of the Cantor
set construction; its preimages are the nested figure-eights.
"""
function green_portrait(num::Vector{T}, den::Vector{T};
                        attractor = (complex(1.0), complex(0.0)),
                        xinterval::Tuple{Real,Real} = (-2.0, 2.0),
                        yinterval::Tuple{Real,Real} = (-2.0, 2.0),
                        expprecision::Int = 8,
                        maxiter::Int      = 500,
                        r_esc::Float64    = 1e-6,
                        levels::Int       = 2,
                        rays::Bool        = true,
                        line_width::Float64 = 0.06,
                        fade_depth::Float64 = 8.0,
                        critical_levels::Bool = false,
                        critical_color::RGB{Float64} = RGB{Float64}(1.0, 0.62, 0.15),
                        hue::Float64      = 250.0,
                        show_plot::Bool   = true,
                        savepath::String  = "",
                        figsize::Tuple{Int,Int} = (1000, 1000)) where {T<:Number}
    hpair, fc, c0, m = _green_setup(num, den, attractor)
    grid = _rectangle(xinterval, yinterval, expprecision)
    nrows, ncols = size(grid)
    img = Matrix{RGB{Float64}}(undef, nrows, ncols)
    # log_m G at the critical points lying in the basin (excluding the
    # attractor itself): the equipotentials G = m^k G(ω) are the critical
    # level curves (figure-eights through ω and its preimages, and their
    # images), where the Böttcher coordinate stops being injective.
    s_crit = Float64[]
    if critical_levels
        for ω in critical_points(num, den)
            Gω = _green_point(hpair, fc, c0, m, ω, maxiter, r_esc)[1]
            (0 < Gω < Inf) && push!(s_crit, log(Gω) / log(m))
        end
    end
    Threads.@threads for j in 1:ncols
        for i in 1:nrows
            G, _, θ = _green_point(hpair, fc, c0, m, grid[i, j], maxiter, r_esc)
            if G == 0
                img[i, j] = RGB{Float64}(0.12, 0.12, 0.12)
            elseif isinf(G)
                img[i, j] = RGB{Float64}(1.0, 1.0, 1.0)
            else
                s  = log(G) / log(m)                      # log_m G
                # lightness ramp: dark near the Julia set (G → 0), light far away
                L  = 22 + 60 * clamp((s + 12) / 15, 0.0, 1.0)
                # detail weight: equipotentials and cells fade out as G → 0,
                # where they become thinner than a pixel
                w  = clamp((s + fade_depth) / 4, 0.0, 1.0)
                H  = hue
                if rays && !isnan(θ)
                    H += sin(θ) >= 0 ? 0.0 : 25.0 * w     # binary decomposition
                    L += (sin(θ) >= 0 ? 5.0 : -5.0) * w
                end
                frac = abs(s * levels - round(s * levels))
                frac < line_width && (L *= 1 - 0.5w)      # equipotential
                rgb = convert(RGB{Float64}, LCHab{Float64}(clamp(L, 0, 100), 45.0, mod(H, 360)))
                col = RGB{Float64}(clamp(red(rgb), 0, 1), clamp(green(rgb), 0, 1),
                                   clamp(blue(rgb), 0, 1))
                # critical equipotentials G = m^k G(ω)
                wc = clamp((s + fade_depth + 2) / 4, 0.0, 1.0)
                for sc in s_crit
                    if abs((s - sc) - round(s - sc)) < line_width
                        col = RGB{Float64}(wc * red(critical_color)   + (1 - wc) * red(col),
                                           wc * green(critical_color) + (1 - wc) * green(col),
                                           wc * blue(critical_color)  + (1 - wc) * blue(col))
                        break
                    end
                end
                img[i, j] = col
            end
        end
    end
    a, b = Float64(xinterval[1]), Float64(xinterval[2])
    c, d = Float64(yinterval[1]), Float64(yinterval[2])
    plt = plot(img; aspect_ratio = :equal, xlims = (1, ncols), ylims = (1, nrows),
               xticks = (range(1, ncols, length = 5),
                         string.(round.(range(a, b, length = 5), digits = 2))),
               yticks = (range(1, nrows, length = 5),
                         string.(round.(range(d, c, length = 5), digits = 2))),
               xlabel = "Re(z)", ylabel = "Im(z)",
               title = "Green function, equipotentials and external rays",
               legend = false, size = figsize)
    show_plot && display(plt)
    isempty(savepath) || savefig(plt, savepath)
    return plt
end

export green_function, green_portrait


# ──────────────────────────────────────────────────────────────────────────────
# §20  Parameter planes: fate of a free critical point
# ──────────────────────────────────────────────────────────────────────────────
#
# For a one-parameter family f_λ with a marked (free) critical point c(λ)
# and a list of expected attracting fixed points a_1(λ), …, a_r(λ) (e.g. the
# roots of p_λ for a root-finding method), each parameter is classified by
# the fate of the orbit of c(λ):
#   label k > 0 : the orbit converges to a_k(λ) (certified, if `certify`,
#                 by entering a trapping disc of a_k, Proposition prop:trapping);
#   label −1    : the orbit is captured by another attracting cycle (an
#                 extraneous cycle, "bad" parameter); its period is stored;
#   label 0     : undetermined (no convergence detected within the budget);
#   label −2    : degenerate parameter (two expected attractors coincide).
# By Fatou's theorem, label −1 is exactly the set of parameters for which f_λ
# has an attracting cycle other than the a_k that captures the free critical
# point (Curry–Garnett–Sullivan for Newton's method on cubics).

struct ParameterPlaneData
    re          :: Vector{Float64}        # real parts (columns)
    im          :: Vector{Float64}        # imaginary parts (rows, top to bottom)
    label       :: Matrix{Int}
    iterations  :: Matrix{Int}
    period      :: Matrix{Int}            # period of the extraneous cycle (label −1)
end

# Fixed point of f (∞ included) closest to `y` in the chordal metric.
function _nearest_fixed_point(cn, cd, y)
    _, infixed, finitelist = fixed_points(cn, cd)
    cands = copy(finitelist)
    infixed && push!(cands, (1.0 + 0im, 0.0 + 0im))
    isempty(cands) && return y
    return cands[argmin([chordal_metric(y, c) for c in cands])]
end

function _classify_parameter(num, den, crit, atts;
                             maxiter::Int, max_period::Int, certify::Bool,
                             near::Float64 = 1e-3)
    cn, cd, d = _pad_pair(num, den)
    hpair = _pair_of_functions(cn, cd)
    A  = [_to_hom(a) for a in atts]
    # Degenerate parameter: two expected attractors coincide (e.g. a double
    # root of p_λ, where Newton's map drops degree and F, G share a factor).
    for i in eachindex(A), j in i+1:length(A)
        chordal_metric(A[i], A[j]) < 1e-8 && return (-2, 0, 0)
    end
    pt = crit isa Tuple ? (ComplexF64(crit[1]), ComplexF64(crit[2])) : _to_hom(crit)
    pt = _homogeneous_normalize(pt)
    for n in 1:maxiter
        pt = _rational_function(hpair, pt, 15)
        for (k, a) in enumerate(A)
            if chordal_metric(pt, a) < near
                certify || return (k, n, 0)
                tr = _trapping_disc(cn, cd, a; nsamp = 128)
                _in_trap([tr], pt) == 1 && return (k, n, 0)
            end
        end
    end
    # not captured by a known attractor: look for another attracting cycle
    q, y = _detect_period_orbit(hpair, pt, 0, 1e-12, max_period)
    if q == 1
        # The orbit has settled (step < 1e-5), but under slow convergence
        # (multiplier close to 1) it may still be far from the fixed point it
        # approaches: replace y by the nearest true fixed point of f before
        # comparing with the expected attractors (trap not certified, e.g.
        # slow convergence) or declaring an extraneous attracting fixed point.
        y = _nearest_fixed_point(cn, cd, y)
        for (k, a) in enumerate(A)
            chordal_metric(y, a) < near && return (k, maxiter, 0)
        end
    end
    if q > 0
        cyc = Tuple{ComplexF64,ComplexF64}[]
        w = y
        for _ in 1:q
            push!(cyc, w); w = _rational_function(hpair, w)
        end
        _lyapunov_of_cycle(cn, cd, d, cyc) < 0.9999 && return (-1, maxiter, q)
    end
    return (0, maxiter, 0)
end

"""
    parameter_plane(make_coefficients, critical_point, attractors;
                    xinterval=(-2,2), yinterval=(-2,2), expprecision=8,
                    maxiter=300, max_period=30, certify=true)

Classify the parameters `λ` of a grid in the rectangle `xinterval × yinterval`
by the fate of the orbit of a free critical point:

- `make_coefficients(λ)` → `(num, den)` of `f_λ`;
- `critical_point(λ)` → the free critical point (complex number or
  homogeneous pair);
- `attractors(λ)` → the expected attracting fixed points, in an order that
  varies continuously with `λ` (e.g. the roots of `p_λ` for Newton's method).

Returns a [`ParameterPlaneData`](@ref) with labels `k > 0` (converges to
`attractors(λ)[k]`, certified by a trapping disc when `certify=true`), `−1`
(captured by an extraneous attracting cycle; period stored), `0`
(undetermined) or `−2` (degenerate: two expected attractors coincide, e.g. a
double root of `p_λ`).  See also [`parameter_portrait`](@ref) and
[`bad_parameter_area`](@ref).
"""
function parameter_plane(make_coefficients, critical_point, attractors;
                         xinterval::Tuple{Real,Real} = (-2.0, 2.0),
                         yinterval::Tuple{Real,Real} = (-2.0, 2.0),
                         expprecision::Int = 8,
                         maxiter::Int      = 300,
                         max_period::Int   = 30,
                         certify::Bool     = true)
    step = 1.0 / 2^expprecision
    re = collect(Float64(xinterval[1]):step:Float64(xinterval[2]))
    im = collect(Float64(yinterval[2]):-step:Float64(yinterval[1]))
    nr, nc = length(im), length(re)
    label = zeros(Int, nr, nc); iters = zeros(Int, nr, nc); per = zeros(Int, nr, nc)
    Threads.@threads for j in 1:nc
        for i in 1:nr
            λ = complex(re[j], im[i])
            num, den = make_coefficients(λ)
            lab, n, q = _classify_parameter(num, den, critical_point(λ), attractors(λ);
                                            maxiter = maxiter, max_period = max_period,
                                            certify = certify)
            label[i, j] = lab; iters[i, j] = n; per[i, j] = q
        end
    end
    return ParameterPlaneData(re, im, label, iters, per)
end

"""
    bad_parameter_area(data::ParameterPlaneData) -> (area, fraction)

Planar area (in the λ-plane) of the parameters whose free critical point is
captured by an extraneous attracting cycle (label −1), and its fraction of
the rectangle.
"""
function bad_parameter_area(data::ParameterPlaneData)
    dx = length(data.re) > 1 ? data.re[2] - data.re[1] : 0.0
    dy = length(data.im) > 1 ? data.im[1] - data.im[2] : 0.0
    nbad = count(==(-1), data.label)
    return (area = nbad * dx * dy, fraction = nbad / length(data.label))
end

"""
    parameter_portrait(data::ParameterPlaneData; show_plot=true, savepath="",
                       figsize=(1000,1000), title="Parameter plane")

Draw a [`ParameterPlaneData`](@ref): parameters converging to the k-th
attractor in the k-th Okabe–Ito colour (lighter for faster convergence),
extraneous ("bad") parameters in black, undetermined ones in dark grey.
"""
function parameter_portrait(data::ParameterPlaneData; show_plot::Bool = true,
                            savepath::String = "", figsize::Tuple{Int,Int} = (1000, 1000),
                            title::String = "Parameter plane")
    cols = okabe_ito_colors()[2:end]
    nmax = max(1, maximum(data.iterations))
    img = map(CartesianIndices(data.label)) do I
        lab = data.label[I]
        lab == -1 && return RGB{Float64}(0.0, 0.0, 0.0)
        lab == 0  && return RGB{Float64}(0.35, 0.35, 0.35)
        lab == -2 && return RGB{Float64}(1.0, 1.0, 1.0)
        base = convert(LCHab{Float64}, cols[mod1(lab, length(cols))])
        t = sqrt(data.iterations[I] / nmax)
        rgb = convert(RGB{Float64}, LCHab{Float64}(clamp(85 - 45t, 20, 95), base.c, base.h))
        RGB{Float64}(clamp(red(rgb), 0, 1), clamp(green(rgb), 0, 1), clamp(blue(rgb), 0, 1))
    end
    nr, nc = size(img)
    a, b = data.re[1], data.re[end]; c, d = data.im[end], data.im[1]
    plt = plot(img; aspect_ratio = :equal, xlims = (1, nc), ylims = (1, nr),
               xticks = (range(1, nc, length = 5), string.(round.(range(a, b, length = 5), digits = 3))),
               yticks = (range(1, nr, length = 5), string.(round.(range(d, c, length = 5), digits = 3))),
               xlabel = "Re(λ)", ylabel = "Im(λ)", title = title, legend = false, size = figsize)
    show_plot && display(plt)
    isempty(savepath) || savefig(plt, savepath)
    return plt
end

export ParameterPlaneData, parameter_plane, parameter_portrait, bad_parameter_area


# §21  Certified cubical towers (articles 05 and 06)
include("tower.jl")

# §22  Hyperbolic maps: pressure, Bowen dimension, escape rate (article 05)
include("hyperbolic.jl")


# ──────────────────────────────────────────────────────────────────────────────
# Precompilation workload — reduces TTFX (time-to-first-execution)
# Uses Newton z³−1 at minimal resolution to cover the main code paths.
# ──────────────────────────────────────────────────────────────────────────────
@setup_workload begin
    _num = ComplexF64[1.0, 0.0, 0.0, 2.0]   # 1 + 2z³
    _den = ComplexF64[0.0, 0.0, 3.0]        # 3z²
    @compile_workload begin
        fixed_points(_num, _den, 4)
        _basin_matrices(_num, _den, (-1.5, 1.5), (-1.5, 1.5), 4, 4, 20, 4)
        basin_portrait(_num, _den;
            aproxprecision = 4, iterprecision = 4,
            iter = 20, expprecision = 4, show_plot = false)
    end
end

end  # module RiemannBasins
