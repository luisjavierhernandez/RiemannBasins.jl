# ──────────────────────────────────────────────────────────────────────────────
# §22  Hyperbolic maps: topological pressure, Bowen dimension, escape rate
#      (article 05, Section 5)
# ──────────────────────────────────────────────────────────────────────────────
#
# For a hyperbolic rational map f of degree d and t ≥ 0,
#     P(t) = lim (1/n) log Z_n(t),   Z_n(t) = Σ_{y ∈ f^{-n}(z0)} ((f^n)^#(y))^{-t},
# with f^# the spherical derivative and z0 away from the postcritical set.
# P(0) = log d, P is convex and decreasing, and its zero δ is dim_H J (Bowen,
# Ruelle).  The area of the points not yet captured by the trapping discs
# after n steps decays like exp(n P(2)).

# Preimages of the affine point z under f = cn/cd (roots of cn − z cd, or of
# cn/z − cd when |z| > 1); a missing root (degree drop) is ∞.
function _preimages(cn, cd, d, z::ComplexF64)
    if !isfinite(z)
        r = roots(Polynomial(cd))
    else
        c = abs(z) <= 1 ? cn .- z .* cd : cn ./ z .- cd
        P = Polynomial(c)
        r = degree(P) >= 1 ? roots(P) : ComplexF64[]
    end
    pts = Tuple{ComplexF64,ComplexF64}[(ComplexF64(y), complex(1.0)) for y in r]
    while length(pts) < d
        push!(pts, (complex(1.0), complex(0.0)))
    end
    return pts[1:d]
end

# A repelling fixed point of f (largest multiplier), used as default base point.
function _repelling_fixed_point(cn, cd, d)
    _, infixed, fl = fixed_points(cn, cd)
    cand = Tuple{ComplexF64,ComplexF64}[fl...]
    infixed && push!(cand, (complex(1.0), complex(0.0)))
    best, bm = nothing, 1.0
    for p in cand
        m = _sph_deriv_hom(cn, cd, d, p[1], p[2])
        m > bm && ((best, bm) = (p, m))
    end
    best === nothing && throw(ArgumentError("f has no repelling fixed point; give z0"))
    return abs(best[2]) > 1e-300 ? best[1] / best[2] : complex(Inf)
end

"""
    pressure_tree(num, den; nmax = 14, ts = 0:0.02:2.5, z0 = nothing)
        -> NamedTuple (ts, logZ)

Preimage tree of `z0` under `f = num/den`: `logZ[n+1, k] = log Z_n(ts[k])`,
`Z_n(t) = Σ ((fⁿ)^#(y))^(−t)` over the `dⁿ` preimages `y` of `z0`, for
`n = 0, …, nmax`.  The default `z0` is the repelling fixed point of largest
multiplier; it must stay away from the closure of the postcritical set.
The limit does not depend on `z0`, but the speed of convergence does: for
Newton's method on `z³ − 1` the default (∞, multiplier 3/2) gives δ ≈ 1.437
at `nmax = 14`, a generic point such as `0.4 + 0.3im` gives 1.443, the value
of the cell count; for Douady's rabbit the repelling fixed point β works best.
Memory and time grow like `dⁿ` (d = 2: `nmax ≈ 22` is still fast).
"""
function pressure_tree(num::AbstractVector, den::AbstractVector;
                       nmax::Int = 14, ts = 0.0:0.02:2.5, z0 = nothing)
    cn, cd, d = _pad_pair(ComplexF64.(num), ComplexF64.(den))
    ts = collect(Float64, ts)
    zz = z0 === nothing ? _repelling_fixed_point(cn, cd, d) : ComplexF64(z0)
    pts = [isfinite(zz) ? (zz, complex(1.0)) : (complex(1.0), complex(0.0))]
    L = [0.0]
    logZ = zeros(nmax + 1, length(ts))
    for n in 1:nmax
        newpts = Vector{Tuple{ComplexF64,ComplexF64}}(undef, d * length(pts))
        newL   = Vector{Float64}(undef, d * length(pts))
        Threads.@threads for i in eachindex(pts)
            z, t = pts[i]
            pre = _preimages(cn, cd, d, abs(t) > 1e-300 ? z / t : complex(Inf))
            for (j, y) in enumerate(pre)
                k = (i - 1) * d + j
                newpts[k] = y
                newL[k] = log(max(_sph_deriv_hom(cn, cd, d, y[1], y[2]), 1e-300)) + L[i]
            end
        end
        pts, L = newpts, newL
        for (q, t) in enumerate(ts)
            m = maximum(-t .* L)
            logZ[n + 1, q] = m + log(sum(exp.(-t .* L .- m)))
        end
    end
    return (ts = ts, logZ = logZ)
end

# zero of a decreasing function given on a grid (linear interpolation)
function _grid_zero(ts, P)
    for k in 1:length(ts) - 1
        if P[k] >= 0 && P[k+1] < 0
            return ts[k] + P[k] * (ts[k+1] - ts[k]) / (P[k] - P[k+1])
        end
    end
    return NaN
end

"""
    topological_pressure(num, den; nmax = 14, window = 6, ts = 0:0.02:2.5,
                         z0 = nothing) -> NamedTuple (ts, P, delta, entropy)

Estimate of the pressure `P(t) = lim (1/n) log Z_n(t)` of `−t log f^#` on the
grid `ts`, as `(log Z_nmax − log Z_{nmax−window}) / window`; averaging over
`window` levels removes oscillations of period dividing `window` (6 covers
periods 1, 2, 3 and 6, e.g. Douady's rabbit).  `delta` is the zero of `P`
(Bowen: `dim_H J` for hyperbolic `f`) and `entropy = P(0)`, which should be
`log d`.  See [`pressure_tree`](@ref) for `z0`.
"""
function topological_pressure(num::AbstractVector, den::AbstractVector;
                              nmax::Int = 14, window::Int = 6,
                              ts = 0.0:0.02:2.5, z0 = nothing)
    1 <= window <= nmax || throw(ArgumentError("need 1 ≤ window ≤ nmax"))
    tr = pressure_tree(num, den; nmax = nmax, ts = ts, z0 = z0)
    P = (tr.logZ[nmax + 1, :] .- tr.logZ[nmax + 1 - window, :]) ./ window
    i0 = findfirst(==(0.0), tr.ts)
    return (ts = tr.ts, P = P, delta = _grid_zero(tr.ts, P),
            entropy = i0 === nothing ? NaN : P[i0])
end

"""
    bowen_dimension(num, den; nmax = 14, window = 6, z0 = nothing,
                    tmax = 2.5, dt = 0.005) -> Float64

Zero `δ` of the topological pressure (see [`topological_pressure`](@ref)),
interpolated on a grid of step `dt` in `[0, tmax]`.  For hyperbolic `f`,
`δ = dim_H J = dim_B J` (Bowen, Ruelle).  Example: Newton's method on
`z³ − 1` gives `δ ≈ 1.443`; Douady's rabbit (`f³`, `nmax = 22`) `≈ 1.389`.
"""
function bowen_dimension(num::AbstractVector, den::AbstractVector;
                         nmax::Int = 14, window::Int = 6, z0 = nothing,
                         tmax::Real = 2.5, dt::Real = 0.005)
    return topological_pressure(num, den; nmax = nmax, window = window,
                                ts = 0.0:dt:tmax, z0 = z0).delta
end

"""
    escape_rate(num, den; level = 8, nmax = 60, period = 1, fit = nothing)
        -> NamedTuple (n, area, rate)

Area `area[n+1]` of `E_n = {x : fᵏ(x) ∉ V, 0 ≤ k ≤ n}`, where `V` is the
union of the trapping discs of the attracting fixed points of `g = f^period`
(§7b), computed on the centres of the cubic subdivision of level `level` with
exact solid-angle weights, for `n = 0, …, nmax`.  `rate` is the
least-squares slope of `log area` against `n` over the indices `fit`
(default: `n ≥ 3` and area larger than 200 mean cells); for hyperbolic `f`
it estimates `P(2)` (article 05, Proposition 5.3).
"""
function escape_rate(num::AbstractVector, den::AbstractVector;
                     level::Int = 8, nmax::Int = 60, period::Int = 1, fit = nothing)
    cn, cd, _ = _pad_pair(ComplexF64.(num), ComplexF64.(den))
    gn, gd = period == 1 ? (cn, cd) : _rational_iterate(cn, cd, period)
    gn, gd, _ = _pad_pair(gn, gd)
    _, infixed, fl = fixed_points(gn, gd)
    cand = Tuple{ComplexF64,ComplexF64}[fl...]
    infixed && push!(cand, (complex(1.0), complex(0.0)))
    traps = filter(tr -> tr.radius > 0, _trapping_discs(gn, gd, cand))
    isempty(traps) && throw(ArgumentError("g = f^$period has no attracting fixed point"))
    hpair = _pair_of_functions(cn, cd)                 # iterate f, not g
    pts = _cubic_sphere_points(level); w = _cubic_sphere_weights(level)
    entry = fill(typemax(Int), length(pts))
    Threads.@threads for q in eachindex(pts)
        x = _homogeneous_normalize(_sphere_to_homogeneous(pts[q]))
        for n in 0:nmax
            if _in_trap(traps, x) > 0
                entry[q] = n; break
            end
            x = _homogeneous_normalize(_rational_function(hpair, x))
        end
    end
    area = [sum((w[q] for q in eachindex(w) if entry[q] > n); init = 0.0) for n in 0:nmax]
    ns = collect(0:nmax)
    idx = if fit === nothing
        cellA = 4π / (6 * 4^level)        # mean cell area: keep n ≥ 3 and area > 200 cells
        findall(k -> ns[k] >= 3 && area[k] > 200 * cellA, eachindex(area))
    else
        collect(fit)
    end
    rate = if length(idx) >= 2
        A = [ones(length(idx)) ns[idx]]
        (A \ log.(area[idx]))[2]
    else
        NaN
    end
    return (n = ns, area = area, rate = rate)
end

export pressure_tree, topological_pressure, bowen_dimension, escape_rate
