# Rigorous bounds for P_fail (Newton's method, period-2 component of the
# CGS family p_λ(z) = (z − 1)(z² + z + λ)) with the rigorous certificate of
# RiemannBasins.jl (cubical_tower(...; certificate = :rigorous)).
#
# Usage (from the repository root):
#   julia --project -t auto scripts/04_cubic_failure/pfail_rigorous.jl [levels] [cases]
# levels: maximum level (default 11); cases: comma-separated subset of
# lambdaR,maximiser,lambdac (default all).  Writes
# docs/experiments/cubic_newton/pfail_rigorous.csv (one row per cubic and level).
# Needs IntervalArithmetic in the global environment (Pkg.add) and RiemannBasins ≥ 1.3.1
# (trapping discs of radius < 0.008, needed for the second point of the cycle).
# About 12 minutes per cubic with two threads at level 11.
#
# P_fail is the normalised spherical area of the basin of the attracting
# 2-cycle of N_λ = (2z³ + λ)/(3z² + λ − 1).  Lower bound: certified area of
# the cells mapped into the two cycle traps of g = N_λ²; upper bound: 4π minus
# the certified area of the three root basins.  Both are rounded outward with
# interval arithmetic.  The statements hold for the map with the given
# Float64 coefficients.

using RiemannBasins, IntervalArithmetic, Printf
const RB = RiemannBasins

const LEVELS = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 11
const CASES  = length(ARGS) >= 2 ? split(ARGS[2], ",") : ["lambdaR", "maximiser", "lambdac"]

# ---- parameters -----------------------------------------------------------
# λ_R: real root of λ³ − λ² + 3λ − 1 (centre of the period-2 component in the
# representative where the root 1 has maximal modulus; article 04, Prop. 3.2)
function real_centre()
    λ = 0.36
    for _ in 1:60
        λ -= (λ^3 - λ^2 + 3λ - 1) / (3λ^2 - 2λ + 3)
    end
    return λ
end
# representative with the root 1 of maximal modulus: roots scaled by the root
# r_big of z² + z + λ of maximal modulus; new parameter r_small / r_big²
function unit_representative(λ::ComplexF64)
    sq = sqrt(1 - 4λ); r = ((-1 + sq) / 2, (-1 - sq) / 2)
    rb, rs = abs(r[1]) >= abs(r[2]) ? (r[1], r[2]) : (r[2], r[1])
    return abs(rb) <= 1 ? λ : rs / rb^2
end
# Schur–Cohn with intervals: both roots of z² + z + b in the open unit disc
# iff |b| < 1 and |1 − b| < 1 − |b|²  (a = 1 real)
function roots_in_unit_disc(b::ComplexF64)
    br, bi = interval(real(b)), interval(imag(b))
    m2 = br^2 + bi^2
    lhs = (interval(1) - br)^2 + bi^2           # |1 − b|²
    rhs = interval(1) - m2                       # 1 − |b|²
    return sup(m2) < 1 && inf(rhs) > 0 && sup(lhs) < inf(rhs^2)
end

λR   = real_centre()
λmax = unit_representative(0.3274 + 1.6300im)   # maximiser of article 04 (CGS coords)
λc   = 0.31944846 + 1.63317024im                 # article 05, E2 (CGS coords)

cases = Dict(
    "lambdaR"   => (ComplexF64(λR), "04: centre, normalised (root 1 maximal)"),
    "maximiser" => (λmax,           "04: maximiser 0.3274+1.6300i, normalised"),
    "lambdac"   => (λc,             "05 E2: centre, CGS coordinates"))

for (k, (λ, d)) in cases
    @printf("%-10s λ = %.17g %+.17gi   roots in unit disc (proved): %s   %s\n",
            k, real(λ), imag(λ), roots_in_unit_disc(λ), d)
end

# ---- towers ---------------------------------------------------------------
const FOURPI = 4 * interval(π)
const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_newton",
                     "pfail_rigorous.csv")
rows = String[]
push!(rows, "case,lambda_re,lambda_im,level,N,N_mixed,Pfail_lower_pct,Pfail_upper_pct,time_total_s,soundness_wrong,soundness_undecided,soundness_npts")

for key in CASES
    λ, desc = cases[key]
    num = ComplexF64[λ, 0, 0, 2]; den = ComplexF64[λ - 1, 0, 3, 0]
    sq = sqrt(1 - 4λ)
    roots = ComplexF64[1.0, (-1 + sq) / 2, (-1 - sq) / 2]
    println("\n$key: building rigorous tower to level $LEVELS ..."); flush(stdout)
    t = @elapsed T = cubical_tower(num, den; levels = LEVELS, period = 2,
                                   certificate = :rigorous)
    # attractors as points of the Riemann sphere (z : t)
    zs = [abs(a[2]) > 1e-12 ? a[1] / a[2] : Inf + 0im for a in T.attractors]
    isroot = [any(abs(z - r) < 1e-6 for r in roots) for z in zs]
    icyc = findall(!, isroot); iroot = findall(isroot)
    @printf("  %.1f s; attractors %s; cycle indices %s; trap radii %s\n", t,
            string(round.(zs; digits = 5)), string(icyc),
            string(round.([tr.radius for tr in T.traps]; digits = 4)))
    length(icyc) == 2 && length(iroot) == 3 ||
        @warn "unexpected attractors: $(length(iroot)) roots, $(length(icyc)) cycle points"
    S = tower_summary(T)
    snd = tower_soundness(T; npts = 100_000, maxiter = 3000)
    @printf("  soundness: wrong %d, undecided %d of %d\n", snd.wrong, snd.undecided, snd.npts)
    for (ℓ, s) in enumerate(T.levels)
        s < 5 && continue
        low = sum(interval.(T.certified_area[ℓ, icyc]))       # each entry a lower bound
        rts = sum(interval.(T.certified_area[ℓ, iroot]))
        L = inf(interval(100) * low / FOURPI)
        U = sup(interval(100) * (FOURPI - rts) / FOURPI)
        @printf("  s = %2d  N = %8d  N_mixed = %7d   %.4f %% ≤ P_fail ≤ %.4f %%\n",
                s, S.N[ℓ], S.N_mixed[ℓ], L, U)
        push!(rows, @sprintf("%s,%.17g,%.17g,%d,%d,%d,%.6f,%.6f,%.1f,%d,%d,%d", key,
                             real(λ), imag(λ), s, S.N[ℓ], S.N_mixed[ℓ], L, U, t,
                             snd.wrong, snd.undecided, snd.npts))
    end
    flush(stdout)
    open(io -> foreach(r -> println(io, r), rows), OUT, "w")
end
println("\ndone")
