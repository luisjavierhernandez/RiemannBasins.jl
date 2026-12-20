# Article 06: a Sierpiński carpet Julia set, f(z) = z^3 + (i/8)/z^3, compared with
# Newton's method on z^3 - 1 through the contacts between holes of the tower.
#
#   julia --project -t auto scripts/06_julia_shape/julia_shape_carpet.jl
#
# The critical values ±v = ±2√λ satisfy f(v) = 0, so the critical orbits go
# 0 -> ∞ and enter the trap door after one step from v: by the escape trichotomy
# of Devaney-Look-Uminsky, J is a Sierpiński curve.  Writes to
# docs/articles/06_julia_shape/data/: carpet_levels.csv (N_s, β0, β1) and
# contact_{newton,carpet}_s{5,6}.csv (cells of K_s between pairs of close holes,
# followed through the levels; -1 = another hole now lies between them).
using RiemannBasins
include(joinpath(@__DIR__, "tower_holes.jl"))

const ROOT = dirname(dirname(@__DIR__))
const OUT = get(ENV, "RB_OUT", joinpath(ROOT, "docs", "articles", "06_julia_shape", "data"))
mkpath(OUT)

λ = 0.125im
num = zeros(ComplexF64, 7); num[1] = λ; num[7] = 1          # z^6 + λ
den = zeros(ComplexF64, 7); den[4] = 1                      # z^3
Tc = cubical_tower(num, den; levels = 10)                   # rcap = 0.5 (version 1.2)
Tn = cubical_tower(ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0]; levels = 10)

S = tower_summary(Tc); B = tower_betti(Tc)
open(joinpath(OUT, "carpet_levels.csv"), "w") do io
    println(io, "level,N,beta0,beta1,beta1_dual")
    for (ℓ, s) in enumerate(Tc.levels)
        println(io, s, ",", S.N[ℓ], ",", B.beta0[ℓ], ",", B.beta1[ℓ], ",", B.beta1_dual[ℓ])
    end
end
println("carpet soundness: ", tower_soundness(Tc; npts = 100_000))

for (name, T) in (("carpet", Tc), ("newton", Tn)), s1 in (5, 6)
    lev, pairs, G = contact_persistence(T; s1 = s1, smax = 10, minsize = 4, maxgap = 5)
    open(joinpath(OUT, "contact_$(name)_s$(s1).csv"), "w") do io
        println(io, "pair,hole_a,hole_b,", join(("gap_s$s" for s in lev), ","))
        for p in eachindex(pairs)
            println(io, p, ",", pairs[p][1], ",", pairs[p][2], ",", join(G[p, :], ","))
        end
    end
    println(name, " s1=", s1, ": ", length(pairs), " pairs; still at most 5 cells apart at level 10: ",
            count(x -> 0 < x <= 5, G[:, end]))
end
