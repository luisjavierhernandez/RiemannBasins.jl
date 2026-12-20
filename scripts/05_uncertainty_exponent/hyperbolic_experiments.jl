# scripts/05_uncertainty_exponent/hyperbolic_experiments.jl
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
#   julia --project -t auto scripts/05_uncertainty_exponent/hyperbolic_experiments.jl
# Environment variables: RB_TOWER_LEVELS (default 11), RB_ESC_LEVEL (default 8),
# RB_OUT.

using RiemannBasins
using Polynomials
using Printf
const RB = RiemannBasins

const OUT = get(ENV, "RB_OUT", joinpath(@__DIR__, "..", "..", "docs", "articles",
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

# Pressure trees and escape areas: functions of the package (§22,
# src/hyperbolic.jl): pressure_tree, escape_rate.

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
    t = @elapsed logZ = pressure_tree(num, den; nmax = npre, ts = ts, z0 = z0).logZ
    @printf("  pressure tree (n = %d) in %.1f s\n", npre, t)
    # averaged over M levels: P_n(t) oscillates with the combinatorics of J
    # (period 3 for the rabbit, whose fixed point α has rotation number 1/3)
    M = 6
    Pn  = (logZ[end, :]   .- logZ[end-M, :])   ./ M
    Pn1 = (logZ[end-1, :] .- logZ[end-1-M, :]) ./ M
    write_csv("E_$(name)_pressure.csv", ["t", "P_n", "P_nminus1"],
              [(ts[k], Pn[k], Pn1[k]) for k in eachindex(ts)])
    δ  = RB._grid_zero(ts, Pn); δ1 = RB._grid_zero(ts, Pn1)
    k2 = findfirst(≈(2.0), ts)
    P2 = Pn[k2]
    dP(k) = (Pn[k+1] - Pn[k-1]) / (ts[k+1] - ts[k-1])
    kδ = argmin(abs.(ts .- δ))
    χδ = -dP(kδ); χ2 = -dP(k2)
    # escape rate
    t = @elapsed area = escape_rate(num, den; level = ESC_LEVEL, nmax = 60, period = period).area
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
