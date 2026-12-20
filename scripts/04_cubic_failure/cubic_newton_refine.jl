# cubic_newton_refine.jl — Experimento 3: refinamiento del máximo de la
# probabilidad de fallo de Newton sobre p_λ(z) = (z − 1)(z² + z + λ).
#
#   P_fail(λ) = (área esférica de los puntos iniciales que no convergen a una
#                raíz) / 4π      (pesos exactos, parada certificada)
#
# 1. Barrido global: P_fail en TODOS los parámetros malos del plano completo
#    (malla 1/128) → ¿dónde está el máximo global?
# 2. Búsqueda local del máximo (mallas encajadas, subdivisión n = 6).
# 3. Estabilidad en el máximo y en el centro de la copia: n = 5, 6, 7 y
#    400 / 1000 iteraciones.
#
# Uso:  julia --project -t auto scripts/04_cubic_failure/cubic_newton_refine.jl
# Salidas en docs/experiments/cubic_newton/: refine_results.md, refine_local.png

using RiemannBasins, Printf, Plots

const RB  = RiemannBasins
const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_newton")
mkpath(OUT)

mk(λ)     = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])

function pfail(λ; n = 6, iter = 400)
    num, den = mk(λ)
    a = basin_measure(num, den; subdivision = n, iter = iter, stopping = :certified)
    return get(a, 0, 0.0) / (4π)
end

isbad(λ) = RB._classify_parameter(mk(λ)..., 0.0 + 0im, roots3(λ);
                                  maxiter = 600, max_period = 30, certify = true)[1] == -1

function main()
io = IOBuffer()
println(io, "# Experimento 3 — máximo de la probabilidad de fallo de Newton en cúbicas\n")
println(io, "Generado por `scripts/04_cubic_failure/cubic_newton_refine.jl` (", Threads.nthreads(), " hilos).\n")

# ── 1. Barrido global de los parámetros malos ────────────────────────────────
t = @elapsed d = parameter_plane(mk, λ -> 0.0 + 0im, roots3; xinterval = (-2.0, 3.0),
                                 yinterval = (-2.5, 2.5), expprecision = 7, maxiter = 600)
badλ = [complex(d.re[j], d.im[i]) for i in axes(d.label, 1), j in axes(d.label, 2)
        if d.label[i, j] == -1]
Pg = zeros(length(badλ))
Threads.@threads for k in eachindex(badλ)
    Pg[k] = pfail(badλ[k]; n = 5)
end
order = sortperm(Pg; rev = true)
println(io, "## 1. Barrido global (malla 1/128, ", length(badλ), " parámetros malos, n = 5)\n")
println(io, "Los 10 valores mayores:\n")
println(io, "| λ | periodo | P_fail |")
println(io, "|---|---|---|")
for k in order[1:min(10, end)]
    λ = badλ[k]
    i = findfirst(==(imag(λ)), d.im); j = findfirst(==(real(λ)), d.re)
    @printf(io, "| %.5f%+.5fi | %d | %.4f %% |\n", real(λ), imag(λ), d.period[i, j], 100 * Pg[k])
end
@printf("1. barrido global: %d malos (%.0f s)\n", length(badλ), t)

# ── 2. Búsqueda local con mallas encajadas ──────────────────────────────────
λbest = badλ[order[1]]
# arrancamos desde el máximo del experimento 2 si es mejor candidato
λexp2 = 0.325448 + 1.640170im
pfail(λexp2) > pfail(λbest) && (λbest = λexp2)
h = 0.006
println(io, "\n## 2. Búsqueda local (mallas 11×11 encajadas, n = 6)\n")
println(io, "| ronda | semiancho | λ mejor | P_fail |")
println(io, "|---|---|---|---|")
Pbest = 0.0
for ronda in 1:5
    xs = range(real(λbest) - h, real(λbest) + h; length = 11)
    ys = range(imag(λbest) - h, imag(λbest) + h; length = 11)
    P  = fill(-1.0, 11, 11)
    Threads.@threads for j in 1:11
        for i in 1:11
            λ = complex(xs[j], ys[i])
            isbad(λ) && (P[i, j] = pfail(λ; n = 6))
        end
    end
    k = argmax(P)
    λbest = complex(xs[k[2]], ys[k[1]]); Pbest = P[k]
    @printf(io, "| %d | %.2e | %.6f%+.6fi | %.4f %% |\n", ronda, h, real(λbest), imag(λbest), 100Pbest)
    if ronda == 1
        hm = heatmap(collect(xs), collect(ys), 100 .* replace(P, -1.0 => NaN);
                     aspect_ratio = :equal, c = :inferno, xlabel = "Re(λ)", ylabel = "Im(λ)",
                     colorbar_title = "P_fail (%)", size = (800, 700),
                     title = "P_fail near the maximum (n = 6)")
        savefig(hm, joinpath(OUT, "refine_local.png"))
    end
    h /= 3
    @printf("2. ronda %d: %.4f %%\n", ronda, 100Pbest)
end

# ── 3. Estabilidad ──────────────────────────────────────────────────────────
λc = 0.31944846 + 1.63317024im
println(io, "\n## 3. Estabilidad de P_fail\n")
println(io, "| λ | n | iter | P_fail |")
println(io, "|---|---|---|---|")
for (nombre, λ) in (("máximo", λbest), ("centro copia", λc))
    for (n, it) in ((5, 400), (6, 400), (7, 400), (7, 1000))
        @printf(io, "| %s %.6f%+.6fi | %d | %d | %.4f %% |\n", nombre, real(λ), imag(λ),
                n, it, 100 * pfail(λ; n = n, iter = it))
    end
    println("3. estabilidad: ", nombre)
end

write(joinpath(OUT, "refine_results.md"), String(take!(io)))
println("Resultados en ", OUT)
end

main()
