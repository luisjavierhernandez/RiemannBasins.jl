# scripts/06_julia_shape/julia_shape_mcmullen.jl
#
# Article 06, first experiment: McMullen maps f(z) = z^q + λ/z^q, whose Julia
# set is a Cantor set of circles for small λ (q ≥ 3).  For each map we build
# the certified cubical tower K_s and record, at every level,
#   - N_s, β₀(K_s), β₁(K_s) (Euler) and β₁ by Alexander duality;
#   - for each component C of K_s: its size, β₁(C) and the persistent β₁(C)
#     (holes that contain a cell certified as Fatou at level ≤ s − 3).
# Expected signature of a Cantor set of circles: β₀(K_s) grows with s and
# every component has persistent β₁ = 1, although the raw β₁ is large.
#
# Output: docs/articles/06_julia_shape/data/ (or RB_OUT)
#   mcmullen_levels.csv, mcmullen_components.csv, mcmullen_persistence.csv
# Run from the repository root:
#   julia --project -t auto scripts/06_julia_shape/julia_shape_mcmullen.jl
# Environment variables: RB_LEVELS (default 10) sets the deepest level;
# RB_CASES (comma-separated names, e.g. "q4_l0.001") selects some of the maps,
# and then the CSV names get the suffix _L<levels>, so that the default run
# is not overwritten:
#   RB_LEVELS=12 RB_CASES=q4_l0.001 julia --project -t auto scripts/06_julia_shape/julia_shape_mcmullen.jl

using RiemannBasins
using Printf

const OUT = get(ENV, "RB_OUT", joinpath(@__DIR__, "..", "..", "docs", "articles",
                                        "06_julia_shape", "data"))
const LEVELS = parse(Int, get(ENV, "RB_LEVELS", "10"))
mkpath(OUT)

# z^q + λ/z^q = (z^{2q} + λ)/z^q, coefficients from the constant term up
function mcmullen(q::Int, λ)
    num = zeros(ComplexF64, 2q + 1); num[1] = λ; num[end] = 1
    den = zeros(ComplexF64, 2q + 1); den[q+1] = 1
    return num, den
end

cases = [("q3_l0.01", 3, 0.01), ("q3_l0.001", 3, 0.001), ("q4_l0.001", 4, 0.001)]
const SELECT = get(ENV, "RB_CASES", "")
if !isempty(SELECT)
    wanted = split(SELECT, ",")
    cases = filter(c -> c[1] in wanted, cases)
    isempty(cases) && error("RB_CASES matches no case")
end
const SUFFIX = isempty(SELECT) ? "" : "_L$(LEVELS)"

lv = ["case,s,N,beta0,beta1,beta1_dual"]
cp = ["case,s,persist,component,cells,beta1,beta1_persistent"]
pr = ["case,s_birth,s_end,rank0,rank1"]
for (name, q, λ) in cases
    num, den = mcmullen(q, λ)
    t = @elapsed T = cubical_tower(num, den; levels = LEVELS,
                                   rcap = 0.05)   # certificate of v1.1 (published numbers)
    B = tower_betti(T)
    @printf("%-10s tower to level %d in %.1f s (%d cells)\n", name, LEVELS, t, length(T.cells[end]))
    for (ℓ, s) in enumerate(T.levels)
        push!(lv, @sprintf("%s,%d,%d,%d,%d,%d", name, s, length(T.cells[ℓ]),
                           B.beta0[ℓ], B.beta1[ℓ], B.beta1_dual[ℓ]))
        p = s - 3
        p in T.levels || continue
        C = tower_component_betti(T; level = s, persist = p)
        for i in 1:C.ncomp
            push!(cp, @sprintf("%s,%d,%d,%d,%d,%d,%d", name, s, p, i, C.cells[i],
                               C.beta1[i], C.beta1_persistent[i]))
        end
        @printf("   s = %2d  beta0 = %3d  beta1 = %5d  persistent beta1 per component = %s\n",
                s, B.beta0[ℓ], B.beta1[ℓ], string(C.beta1_persistent))
    end
    P = tower_persistence(T)
    for i in eachindex(T.levels), j in i:length(T.levels)
        push!(pr, @sprintf("%s,%d,%d,%d,%d", name, T.levels[i], T.levels[j],
                           P.rank0[i, j], P.rank1[i, j]))
    end
end
for (file, rows) in (("mcmullen_levels$SUFFIX.csv", lv),
                     ("mcmullen_components$SUFFIX.csv", cp),
                     ("mcmullen_persistence$SUFFIX.csv", pr))
    open(io -> foreach(l -> println(io, l), rows), joinpath(OUT, file), "w")
end
println("wrote ", normpath(OUT))
