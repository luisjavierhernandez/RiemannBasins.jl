# scripts/hyperbolic_experiments.jl
#
# Experiments for article 05, Section 5 (hyperbolic maps: pressure, escape
# rate) and validation against a published Hausdorff dimension.
#
# E3  Douady's rabbit f(z) = z² + c, f³(0) = 0 (c ≈ −0.12256 + 0.74486 i),
#     whose Julia set has Hausdorff dimension ≈ 1.3934 (McMullen 1998).
#     Certified tower for g = f³ (box dimension from the cells certainly
#     meeting J) and Bowen's pressure from preimage trees.
# E4  Newton on z³ − 1 (box dimension ≈ 1.44 from experiment E1).
#
# For both maps:
#   - pressure P(t) = lim (1/n) log Σ_{y ∈ f^{-n}(z0)} ((f^n)^#(y))^{-t},
#     estimated as P_n(t) = (log Z_n(t) − log Z_{n−6}(t))/6 on a grid of t
#     (the average over 6 levels removes oscillations of period 1, 2, 3, 6);
#     δ = zero of P_n (Bowen: δ = dim_H J);
#   - escape rate: area of E_n = {x : f^k(x) ∉ V for 0 ≤ k ≤ n}, V the union
#     of the trapping discs (§7b), from the centres of the cubic subdivision
#     of level RB_ESC_LEVEL with exact solid-angle weights; its logarithmic
#     slope estimates P(2) (Proposition 5.3);
#   - the bounds (2 − δ) χ(ν_2) ≤ −P(2) ≤ (2 − δ) χ(ν_δ), with χ(ν_t) = −P'(t)
#     (convexity of P; Corollary 5.4).
#
# Output: CSV files in docs/articles/05_uncertainty_exponent/data/ (or RB_OUT).
# Run from the repository root:
#   julia --project -t auto scripts/hyperbolic_experiments.jl
# Environment variables: RB_TOWER_LEVELS (default 11), RB_ESC_LEVEL (default 8),
# RB_OUT.

using RiemannBasins
using Polynomials
using Printf
const RB = RiemannBasins

const OUT = get(ENV, "RB_OUT", joinpath(@__DIR__, "..", "docs", "articles",
                                        "05_uncertainty_exponent", "data"))
const SMAX_TOWER = parse(Int, get(ENV, "RB_TOWER_LEVELS", "11"))
const ESC_LEVEL  = parse(Int, get(ENV, "RB_ESC_LEVEL", "8"))
mkpath(OUT)

function write_csv(name, header, rows)
    open(joinpath(OUT, name), "w") do io
        println(io, join(header, ","))
        for r in rows
            println(io, join((x isa AbstractFloat ? @sprintf("%.10g", x) : string(x)
                              for x in r), ","))
        end
    end
    println("  wrote ", joinpath(OUT, name))
end

# ---------------------------------------------------------------------------
# Preimage tree.  Level n holds the d^n preimages y of z0 under f^n with
# L(y) = log (f^n)^#(y) = log f^#(y) + L(f(y)).  Preimages of z: roots of
# p(y) − z q(y) (affine chart); a missing root (degree drop) is ∞.
function preimages(cn, cd, d, z::ComplexF64)
    c = abs(z) <= 1 ? cn .- z .* cd : cn ./ z .- cd
    P = Polynomial(c)
    r = degree(P) >= 1 ? roots(P) : ComplexF64[]
    pts = Tuple{ComplexF64,ComplexF64}[(ComplexF64(y), complex(1.0)) for y in r]
    while length(pts) < d
        push!(pts, (complex(1.0), complex(0.0)))
    end
    return pts
end

function pressure_tree(num, den, z0; nmax::Int, ts)
    cn, cd, d = RB._pad_pair(ComplexF64.(num), ComplexF64.(den))
    pts = [ (ComplexF64(z0), complex(1.0)) ]
    L   = [0.0]
    logZ = zeros(nmax + 1, length(ts))       # row n+1: level n
    for n in 1:nmax
        newpts = Vector{Tuple{ComplexF64,ComplexF64}}(undef, d * length(pts))
        newL   = Vector{Float64}(undef, d * length(pts))
        Threads.@threads for i in eachindex(pts)
            z, t = pts[i]
            zz = abs(t) > 1e-300 ? z / t : complex(Inf)
            pre = isfinite(zz) ? preimages(cn, cd, d, zz) :
                                 [(y, complex(1.0)) for y in roots(Polynomial(cd))]
            while length(pre) < d; push!(pre, (complex(1.0), complex(0.0))); end
            for (j, y) in enumerate(pre[1:d])
                k = (i - 1) * d + j
                newpts[k] = y
                newL[k] = log(max(RB._sph_deriv_hom(cn, cd, d, y[1], y[2]), 1e-300)) + L[i]
            end
        end
        pts, L = newpts, newL
        for (q, t) in enumerate(ts)
            m = maximum(-t .* L)
            logZ[n + 1, q] = m + log(sum(exp.(-t .* L .- m)))
        end
        @printf("    level %2d: %8d preimages\n", n, length(pts))
    end
    return logZ
end

# zero of a function given on a grid (linear interpolation)
function grid_zero(ts, P)
    for k in 1:length(ts) - 1
        if P[k] >= 0 && P[k+1] < 0
            return ts[k] + P[k] * (ts[k+1] - ts[k]) / (P[k] - P[k+1])
        end
    end
    return NaN
end

# ---------------------------------------------------------------------------
# Escape rate from the centres of the cubic subdivision of level s.
function escape_areas(num, den; s::Int, nmax::Int = 60, period::Int = 1)
    cn, cd, _ = RB._pad_pair(ComplexF64.(num), ComplexF64.(den))
    gn, gd = period == 1 ? (cn, cd) : RB._rational_iterate(cn, cd, period)
    gn, gd, dg = RB._pad_pair(gn, gd)
    _, infixed, fl = fixed_points(gn, gd)
    cand = Tuple{ComplexF64,ComplexF64}[fl...]
    infixed && push!(cand, (complex(1.0), complex(0.0)))
    traps = filter(tr -> tr.radius > 0, RB._trapping_discs(gn, gd, cand))
    hpair = RB._pair_of_functions(cn, cd)            # iterate f, not g
    pts = RB._cubic_sphere_points(s); w = RB._cubic_sphere_weights(s)
    entry = fill(typemax(Int), length(pts))
    Threads.@threads for q in eachindex(pts)
        x = RB._homogeneous_normalize(RB._sphere_to_homogeneous(pts[q]))
        for n in 0:nmax
            # V = union of the trapping discs of g = f^p (around the points of
            # the attracting cycles); n = first time the f-orbit enters V
            if RB._in_trap(traps, x) > 0
                entry[q] = n; break
            end
            x = RB._homogeneous_normalize(RB._rational_function(hpair, x))
        end
    end
    area = [sum(w[q] for q in eachindex(w) if entry[q] > n; init = 0.0) for n in 0:nmax]
    return area
end

function fit_slope(ns, ys)
    A = [ones(length(ns)) ns]
    return (A \ log.(ys))[2]
end

# ---------------------------------------------------------------------------
ts = collect(0.0:0.02:2.5)
summary = []

# z0 must stay away from the closure of the postcritical set; for the rabbit
# we take the repelling fixed point β = (1 + √(1 − 4c))/2, a point of J.
const c_rabbit = -0.12256116687665 + 0.74486176661974im
cases = [
    ("rabbit", ComplexF64[c_rabbit, 0, 1], ComplexF64[1, 0, 0], 3,
               (1 + sqrt(1 - 4c_rabbit)) / 2, 22),
    ("newton_z3", ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0], 1, 0.4 + 0.3im, 14),
]

for (name, num, den, period, z0, npre) in cases
    println("== $name")
    # tower (box dimension from cells certainly meeting J)
    t = @elapsed T = cubical_tower(num, den; levels = SMAX_TOWER, period = period,
                                   rcap = 0.05)   # certificate of v1.1 (published numbers)
    S = tower_summary(T)
    @printf("  tower up to level %d in %.1f s\n", SMAX_TOWER, t)
    write_csv("E_$(name)_tower.csv", ["s", "N", "N_mixed", "A"],
              [(S.levels[ℓ], S.N[ℓ], S.N_mixed[ℓ], S.area[ℓ]) for ℓ in eachindex(S.levels)])
    sel = S.levels .>= SMAX_TOWER - 4
    dim_box = fit_slope(S.levels[sel], S.N_mixed[sel] .* 1.0) / log(2)
    alpha_A = -fit_slope(S.levels[sel], S.area[sel]) / log(2)
    # pressure
    t = @elapsed logZ = pressure_tree(num, den, z0; nmax = npre, ts = ts)
    @printf("  pressure tree (n = %d) in %.1f s\n", npre, t)
    # averaged over M levels: P_n(t) oscillates with the combinatorics of J
    # (period 3 for the rabbit, whose fixed point α has rotation number 1/3)
    M = 6
    Pn  = (logZ[end, :]   .- logZ[end-M, :])   ./ M
    Pn1 = (logZ[end-1, :] .- logZ[end-1-M, :]) ./ M
    write_csv("E_$(name)_pressure.csv", ["t", "P_n", "P_nminus1"],
              [(ts[k], Pn[k], Pn1[k]) for k in eachindex(ts)])
    δ  = grid_zero(ts, Pn); δ1 = grid_zero(ts, Pn1)
    k2 = findfirst(≈(2.0), ts)
    P2 = Pn[k2]
    dP(k) = (Pn[k+1] - Pn[k-1]) / (ts[k+1] - ts[k-1])
    kδ = argmin(abs.(ts .- δ))
    χδ = -dP(kδ); χ2 = -dP(k2)
    # escape rate
    t = @elapsed area = escape_areas(num, den; s = ESC_LEVEL, period = period)
    @printf("  escape areas (level %d) in %.1f s\n", ESC_LEVEL, t)
    write_csv("E_$(name)_escape.csv", ["n", "area_E_n"], [(n - 1, area[n]) for n in eachindex(area)])
    cellA = 4π / (6 * 4^ESC_LEVEL)
    good = [n for n in eachindex(area) if area[n] > 200 * cellA && n > 3]
    esc = isempty(good) ? NaN : fit_slope(good .- 1, area[good])
    push!(summary, (name, dim_box, alpha_A, δ, δ1, P2, esc, (2 - δ) * χ2, (2 - δ) * χδ))
    @printf("  dim_box = %.4f  alpha(A_s) = %.4f  delta = %.4f (n-1: %.4f)\n", dim_box, alpha_A, δ, δ1)
    @printf("  P(2) = %.4f  escape slope = %.4f  bounds for -P(2): [%.4f, %.4f]\n",
            P2, esc, (2 - δ) * χ2, (2 - δ) * χδ)
end

write_csv("E_hyperbolic_summary.csv",
          ["case", "dim_box_Nmixed", "alpha_from_A_s", "delta_pressure", "delta_pressure_nminus1",
           "P2", "escape_slope", "lower_bound_minusP2", "upper_bound_minusP2"], summary)
println("done")
