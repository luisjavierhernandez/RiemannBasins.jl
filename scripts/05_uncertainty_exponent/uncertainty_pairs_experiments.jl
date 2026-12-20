# scripts/05_uncertainty_exponent/uncertainty_pairs_experiments.jl
#
# Experiment A2 of article 05: uncertainty exponent from random pairs on the
# Riemann sphere (Grebogi–McDonald–Ott–Yorke), compared with the exponent
# α = 2 − dim_B J obtained from the certified cubical tower (experiments E1–E3).
#
# Maps: z² (J = unit circle, α = 1 exactly), Newton on z³ − 1, and Newton on
# (z − 1)(z² + z + λ_c) at the centre λ_c of the period-2 copy.
#
# Output: docs/articles/05_uncertainty_exponent/data/A2_pairs.csv (or RB_OUT)
# Run from the repository root:
#   julia --project -t auto scripts/05_uncertainty_exponent/uncertainty_pairs_experiments.jl
# Environment variables: RB_NPAIRS (default 200000), RB_OUT.

using RiemannBasins
using Printf

const OUT = get(ENV, "RB_OUT", joinpath(@__DIR__, "..", "..", "docs", "articles",
                                        "05_uncertainty_exponent", "data"))
const NPAIRS = parse(Int, get(ENV, "RB_NPAIRS", "200000"))
mkpath(OUT)

λc = 0.31944846 + 1.63317024im
cases = [
    ("z2",          ComplexF64[0, 0, 1],          ComplexF64[1, 0, 0]),
    ("newton_z3",   ComplexF64[1, 0, 0, 2],       ComplexF64[0, 0, 3, 0]),
    ("newton_lc",   ComplexF64[λc, 0, 0, 2],      ComplexF64[λc - 1, 0, 3, 0]),
]
eps = [2.0^-k for k in 3:14]

rows = String[]
summary = String[]
for (name, num, den) in cases
    t = @elapsed r = uncertainty_fraction(num, den; eps = eps, npairs = NPAIRS,
                                          iter = 600, stopping = :certified)
    @printf("%-10s alpha = %.4f ± %.4f   (%.1f s)\n", name, r.alpha, r.alpha_se, t)
    for k in eachindex(r.eps)
        push!(rows, @sprintf("%s,%.10g,%d,%d,%.10g", name, r.eps[k], r.uncertain[k],
                             r.npairs, r.fraction[k]))
    end
    push!(summary, @sprintf("%s,%.6f,%.6f", name, r.alpha, r.alpha_se))
end
open(joinpath(OUT, "A2_pairs.csv"), "w") do io
    println(io, "case,eps,uncertain,npairs,fraction")
    foreach(l -> println(io, l), rows)
end
open(joinpath(OUT, "A2_pairs_summary.csv"), "w") do io
    println(io, "case,alpha_pairs,alpha_pairs_se")
    foreach(l -> println(io, l), summary)
end
println("wrote ", joinpath(OUT, "A2_pairs.csv"))
