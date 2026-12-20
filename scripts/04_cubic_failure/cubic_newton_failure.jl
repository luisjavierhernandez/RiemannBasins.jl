# cubic_newton_failure.jl — Experimento 2: probabilidad de fallo de Newton
# sobre las cúbicas p_λ(z) = (z − 1)(z² + z + λ).
#
# Para cada parámetro malo λ (el punto crítico libre 0 cae en un ciclo
# atractor ajeno) se mide el área esférica de los puntos iniciales que NO
# convergen a una raíz:  P_fail(λ) = área / 4π  (probabilidad de fallo para un
# punto inicial uniforme en la esfera).  Subdivisión cúbica con pesos exactos y
# parada certificada.  Pregunta: ¿dónde alcanza P_fail su máximo y cuánto vale?
#
# Uso:  julia --project -t auto scripts/04_cubic_failure/cubic_newton_failure.jl
# Salidas en docs/experiments/cubic_newton/: failure_*.png, failure_results.md

using RiemannBasins, Printf, Plots

const RB  = RiemannBasins
const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_newton")
mkpath(OUT)

mk(λ)     = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])

function failure_probability(λ; subdivision = 5, iter = 400)
    num, den = mk(λ)
    a = basin_measure(num, den; subdivision = subdivision, iter = iter,
                      stopping = :certified)
    return get(a, 0, 0.0) / (4π)       # clave 0: no converge a ningún punto fijo
end

# (nombre, centro, semiancho, píxeles por lado)
windows = [
    ("A_period2",  0.31944846 + 1.63317024im, 0.060, 121),
    ("B",          1.0166     + 0.9606im,     0.020, 81),
    ("C",          1.1227     + 0.5476im,     0.010, 61),
    ("R_real",     0.36110308 + 0.0im,        0.010, 61),
]

io = IOBuffer()
println(io, "# Experimento 2 — probabilidad de fallo de Newton en cúbicas\n")
println(io, "P_fail(λ) = área esférica de los puntos iniciales que no convergen a una raíz / 4π",
        " (subdivisión n = 5, pesos exactos, parada certificada, 400 iteraciones).\n")
println(io, "| ventana | centro | parámetros malos | P_fail máx | λ del máximo | P_fail en el centro |")
println(io, "|---|---|---|---|---|---|")

for (name, c0, h, npx) in windows
    xs = range(real(c0) - h, real(c0) + h; length = npx)
    ys = range(imag(c0) + h, imag(c0) - h; length = npx)
    P  = fill(NaN, npx, npx)
    t  = @elapsed Threads.@threads for j in 1:npx
        for i in 1:npx
            λ = complex(xs[j], ys[i])
            lab, _, _ = RB._classify_parameter(mk(λ)..., 0.0 + 0im, roots3(λ);
                            maxiter = 600, max_period = 30, certify = true)
            lab == -1 && (P[i, j] = failure_probability(λ))
        end
    end
    nbad = count(!isnan, P)
    pc   = failure_probability(c0)
    if nbad > 0
        k = argmax(replace(P, NaN => -1.0))
        λmax = complex(xs[k[2]], ys[k[1]])
        @printf(io, "| %s | %.6f%+.6fi | %d | %.4f %% | %.6f%+.6fi | %.4f %% |\n",
                name, real(c0), imag(c0), nbad, 100 * P[k], real(λmax), imag(λmax), 100 * pc)
        hm = heatmap(collect(xs), reverse(collect(ys)), 100 .* reverse(P; dims = 1);
                     aspect_ratio = :equal, c = :inferno, xlabel = "Re(λ)", ylabel = "Im(λ)",
                     colorbar_title = "P_fail (%)", size = (900, 800),
                     title = "Newton failure probability, window $name")
        savefig(hm, joinpath(OUT, "failure_$name.png"))
    else
        @printf(io, "| %s | %.6f%+.6fi | 0 | — | — | %.4f %% |\n", name, real(c0), imag(c0), 100 * pc)
    end
    @printf("%s: %d malos, %.1f s\n", name, nbad, t)
end

write(joinpath(OUT, "failure_results.md"), String(take!(io)))
println("Resultados en ", OUT)
