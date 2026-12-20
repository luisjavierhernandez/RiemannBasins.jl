# scripts/05_uncertainty_exponent/uncertainty_experiments.jl
#
# Experiments for article 05 (docs/articles/05_uncertainty_exponent):
# convergence of basin measures on the cubic subdivision of S² versus the
# prediction 2^(−sα) of the a priori error theorem.
#
# E1  Newton on z³ − 1.  The three basins have area exactly 4π/3 (the map
#     commutes with the rotation z ↦ e^{2πi/3} z, an isometry of S², and J
#     has zero area).
# E2  Newton on p_λ(z) = (z − 1)(z² + z + λ) (Curry–Garnett–Sullivan family)
#     at the centre λ_c of the period-2 copy, where the free critical point
#     is captured by an extraneous attracting 2-cycle.  The tower is built
#     for g = N_λ², whose attracting fixed points are the three roots and the
#     two points of the cycle; P_fail is the normalised area of the basin of
#     the cycle (CGS coordinates, not the normalisation of article 04).
#
# For each case:
#   - certified cubical tower (§21) up to level RB_TOWER_LEVELS: N_s, cells
#     certainly meeting J, A_s = area(K_s) = gap between certified bounds,
#     lower/upper bounds for the basin areas;
#   - centre-classification estimates μ_s (§15, basin_sphere_data with
#     certified stopping) up to level RB_UNIF_LEVELS, and their errors.
#
# Output: CSV files in docs/articles/05_uncertainty_exponent/data/ (or RB_OUT).
#
# Run from the repository root:
#   julia --project -t auto scripts/05_uncertainty_exponent/uncertainty_experiments.jl
# Environment variables: RB_TOWER_LEVELS (default 11), RB_UNIF_LEVELS
# (default 9), RB_OUT.

using RiemannBasins
using Printf
const RB = RiemannBasins

const OUT = get(ENV, "RB_OUT", joinpath(@__DIR__, "..", "..", "docs", "articles",
                                        "05_uncertainty_exponent", "data"))
const SMAX_TOWER = parse(Int, get(ENV, "RB_TOWER_LEVELS", "11"))
const SMAX_UNIF  = parse(Int, get(ENV, "RB_UNIF_LEVELS", "9"))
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

# index of the point of `list` nearest (chordal metric) to the homogeneous pt
nearest(list, pt) = argmin([chordal_metric(q, pt) for q in list])
hom(z) = (ComplexF64(z), complex(1.0))

# ---------------------------------------------------------------------------
# Tower table: one row per level.  `groups` maps a group name to the indices
# of the tower's attractors that form it; for each group we report the
# certified lower bound and the upper bound 4π − (certified area of all other
# attractors).
function tower_rows(T, groups)
    S = tower_summary(T)
    rows = []
    for ℓ in eachindex(S.levels)
        tot = sum(S.basin_lower[ℓ, :])
        r = Any[S.levels[ℓ], S.N[ℓ], S.N_mixed[ℓ], S.area[ℓ]]
        for (_, idx) in groups
            lo = sum(S.basin_lower[ℓ, idx])
            push!(r, lo, 4π - (tot - lo))
        end
        push!(rows, r)
    end
    header = ["s", "N", "N_mixed", "A"]
    for (g, _) in groups
        push!(header, "lower_" * g, "upper_" * g)
    end
    return header, rows
end

# Centre-classification estimates μ_s (§15) for the attractor groups given as
# lists of homogeneous points.
function uniform_rows(num, den, groups_pts; smin = 3, smax = SMAX_UNIF)
    rows = []
    for s in smin:smax
        t = @elapsed data = basin_sphere_data(num, den; subdivision = s,
                                              stopping = :certified, iter = 600)
        μ = basin_measure(data)
        fpl = data.fixed_point_list
        r = Any[s]
        for (_, pts) in groups_pts
            ks = [nearest(fpl, p) for p in pts]
            push!(r, sum(get(μ, k, 0.0) for k in ks))
        end
        push!(r, get(μ, 0, 0.0))                   # unclassified cells
        push!(rows, r)
        @printf("    uniform s = %2d  (%6.1f s)\n", s, t)
    end
    header = vcat(["s"], ["mu_" * g for (g, _) in groups_pts], ["mu_unclassified"])
    return header, rows
end

# ---------------------------------------------------------------------------
println("E1: Newton on z^3 - 1")
n1 = ComplexF64[1, 0, 0, 2]; d1 = ComplexF64[0, 0, 3, 0]
roots1 = [hom(cis(2π * k / 3)) for k in 0:2]
t = @elapsed T1 = cubical_tower(n1, d1; levels = SMAX_TOWER,
                          rcap = 0.05)   # certificate of v1.1 (published numbers)
@printf("  tower up to level %d in %.1f s\n", SMAX_TOWER, t)
g1 = [("root$k", [nearest(T1.attractors, roots1[k])]) for k in 1:3]
h, r = tower_rows(T1, g1); write_csv("E1_newton_z3_tower.csv", h, r)
h, r = uniform_rows(n1, d1, [("root$k", [roots1[k]]) for k in 1:3])
write_csv("E1_newton_z3_uniform.csv", h, r)

# ---------------------------------------------------------------------------
println("E2: Newton on (z-1)(z^2+z+λc), period-2 centre")
λc = 0.31944846 + 1.63317024im
nE2 = ComplexF64[λc, 0, 0, 2]; dE2 = ComplexF64[λc - 1, 0, 3, 0]
sq  = sqrt(complex(1 - 4λc))
roots2 = [hom(1.0), hom((-1 + sq) / 2), hom((-1 - sq) / 2)]
t = @elapsed T2 = cubical_tower(nE2, dE2; levels = SMAX_TOWER, period = 2,
                          rcap = 0.05)   # certificate of v1.1 (published numbers)
@printf("  tower up to level %d in %.1f s\n", SMAX_TOWER, t)
iroots = [nearest(T2.attractors, p) for p in roots2]
icycle = setdiff(eachindex(T2.attractors), iroots)
length(icycle) == 2 || @warn "expected two cycle points, found $(length(icycle))"
h, r = tower_rows(T2, [("roots", iroots), ("cycle", icycle)])
write_csv("E2_newton_lambda_c_tower.csv", h, r)
# uniform estimates for g = N², attractors grouped as roots / cycle
cn, cd, _ = RB._pad_pair(nE2, dE2)
gn, gd = RB._rational_iterate(cn, cd, 2)
h, r = uniform_rows(gn, gd, [("roots", roots2), ("cycle", T2.attractors[icycle])];
                    smax = min(SMAX_UNIF, 8))
write_csv("E2_newton_lambda_c_uniform.csv", h, r)

println("done")
