# recompute_measures.jl
# Recalcula las áreas esféricas de las cuencas y la entropía normalizada
# H_norm de la tabla resumen de draft_pcycle_basins.tex, con las celdas de la
# subdivisión cúbica pesadas por su ángulo sólido exacto.
#
# Uso (desde la raíz del repositorio):
#     julia --project -t auto scripts/01_pcycle_basins/recompute_measures.jl
#
# Escribe docs/articles/01_pcycle_basins/measures_recomputed.md

using RiemannBasins, Printf

# Centros de componentes hiperbólicas: raíz de f_c^p(0) = 0 por Newton en c
function centre(p, c0)
    c = complex(c0)
    for _ in 1:100
        z = 0.0im; dz = 0.0im
        for _ in 1:p
            z, dz = z^2 + c, 2z * dz + 1
        end
        c -= z / dz
    end
    return c
end

c_air = centre(3, -1.75)
c_rab = centre(3, -0.12 + 0.74im)
c_p5  = centre(5, -0.5024 + 0.5629im)
quad(c) = (ComplexF64[c, 0, 1], ComplexF64[1, 0, 0])

maps = [
    ("z^2",               ComplexF64[0, 0, 1],    ComplexF64[1, 0, 0],    1),
    ("z^2-1 (basilica)",  ComplexF64[-1, 0, 1],   ComplexF64[1, 0, 0],    2),
    ("Newton z^3-1",      ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0], 1),
    ("Halley z^3-1",      ComplexF64[0, 2, 0, 0, 1], ComplexF64[1, 0, 0, 2, 0], 1),
    ("Airplane",          quad(c_air)..., 3),
    ("Rabbit",            quad(c_rab)..., 3),
    ("Period-5",          quad(c_p5)...,  5),
    ("(z^2-1)/(z^2+1)",   ComplexF64[-1, 0, 1],   ComplexF64[1, 0, 1],    2),
]

# Basins of attracting cycles only: entries below 0.02 sr are numerical
# artefacts (cells landing on a repelling point within the tolerance).
function hnorm(areas)
    a = [v for (k, v) in areas if k > 0 && v > 0.02]
    K = length(a)
    K <= 1 && return 0.0
    q = a ./ sum(a)
    return -sum(x * log(x) for x in q) / log(K)
end

io = IOBuffer()
println(io, "# Áreas de cuencas recalculadas (celdas con peso exacto)\n")
println(io, "Generado por `scripts/01_pcycle_basins/recompute_measures.jl`. Claves: 1..r = ciclos ",
            "atractores (o puntos fijos si p=1), última = ∞, 0 = sin converger.\n")
for n in (5, 6)
    println(io, "## Subdivisión n = $n  (M = $(6*4^n) celdas)\n")
    println(io, "| Mapa | p | áreas [sr] (clave => área) | H_norm |")
    println(io, "|---|---|---|---|")
    for (name, num, den, p) in maps
        t = @elapsed areas = p == 1 ?
            basin_measure(num, den; subdivision = n, iter = 300) :
            basin_measure_pcycle(num, den, p; subdivision = n, iter = 600)
        ks = sort(collect(keys(areas)))
        s  = join([@sprintf("%d => %.3f", k, areas[k]) for k in ks], ", ")
        @printf(io, "| %s | %d | %s | %.3f |\n", name, p, s, hnorm(areas))
        @printf("n=%d  %-20s  %.1fs\n", n, name, t)
    end
    println(io)
end
out = joinpath(@__DIR__, "..", "..", "docs", "articles", "01_pcycle_basins",
               "measures_recomputed.md")
write(out, String(take!(io)))
println("Escrito: ", out)
