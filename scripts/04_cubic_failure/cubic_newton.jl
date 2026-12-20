# cubic_newton.jl — Experimento 1: método de Newton sobre las cúbicas
#     p_λ(z) = (z − 1)(z² + z + λ) = z³ + (λ − 1)z − λ
#     N_λ(z) = (2z³ + λ)/(3z² + λ − 1),   punto crítico libre: 0 (inflexión).
# Familia de Curry–Garnett–Sullivan (1983): recorre todas las cúbicas con
# raíces simples módulo conjugación afín.
#
# Uso (desde la raíz del repositorio):
#     julia --project -t auto scripts/04_cubic_failure/cubic_newton.jl
#
# Salidas en docs/experiments/cubic_newton/:
#     plane_full.png, plane_zoom_copy.png, dyn_copy_centre.png, results.md

using RiemannBasins, Printf

const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_newton")
mkpath(OUT)

mk(λ)     = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
crit(λ)   = 0.0 + 0im
roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])

io = IOBuffer()
println(io, "# Experimento 1 — Newton sobre p_λ(z) = (z−1)(z²+z+λ)\n")
println(io, "Generado por `scripts/04_cubic_failure/cubic_newton.jl` (", Threads.nthreads(), " hilos).\n")

# ── 1. Plano completo ────────────────────────────────────────────────────────
full = ((-2.0, 3.0), (-2.5, 2.5))
t = @elapsed d = parameter_plane(mk, crit, roots3; xinterval = full[1],
                                 yinterval = full[2], expprecision = 7, maxiter = 400)
parameter_portrait(d; show_plot = false, savepath = joinpath(OUT, "plane_full.png"),
                   title = "Newton on (z-1)(z^2+z+λ): fate of the free critical point 0")
@printf("Plano completo: %.1f s\n", t)

# ── 2. Convergencia del área mala con la resolución ──────────────────────────
println(io, "## Área del conjunto malo en [-2,3]×[-2.5,2.5]\n")
println(io, "| expprecision | paso | píxeles | malos | área | fracción | indeterminados |")
println(io, "|---|---|---|---|---|---|---|")
for e in (6, 7, 8)
    dd = e == 7 ? d : parameter_plane(mk, crit, roots3; xinterval = full[1],
                                      yinterval = full[2], expprecision = e, maxiter = 400)
    ba = bad_parameter_area(dd)
    @printf(io, "| %d | 1/%d | %d | %d | %.5f | %.2e | %d |\n", e, 2^e, length(dd.label),
            count(==(-1), dd.label), ba.area, ba.fraction, count(==(0), dd.label))
    if e == 8
        # periodos de los ciclos ajenos
        ps = dd.period[dd.label .== -1]
        println(io, "\nPeriodos de los ciclos ajenos (n = 8):\n")
        for q in sort(unique(ps))
            @printf(io, "- periodo %d: %d parámetros\n", q, count(==(q), ps))
        end
    end
    @printf("expprecision = %d hecho\n", e)
end

# ── 3. Zoom en la copia de periodo 2 ─────────────────────────────────────────
λc = 0.31944846 + 1.63317024im          # raíz de λ³ − λ² + 3λ − 1
dz = parameter_plane(mk, crit, roots3; xinterval = (real(λc) - 0.06, real(λc) + 0.06),
                     yinterval = (imag(λc) - 0.06, imag(λc) + 0.06),
                     expprecision = 11, maxiter = 600)
parameter_portrait(dz; show_plot = false, savepath = joinpath(OUT, "plane_zoom_copy.png"),
                   title = "Period-2 Mandelbrot copy near λ ≈ 0.3194 + 1.6332i")
baz = bad_parameter_area(dz)
@printf(io, "\n## Copia de periodo 2 (centro λ ≈ %.6f %+.6fi)\n\n", real(λc), imag(λc))
@printf(io, "Ventana ±0.06: %d píxeles, área mala %.6f (fracción %.3f).\n",
        length(dz.label), baz.area, baz.fraction)

# ── 4. Plano dinámico en el centro de la copia ───────────────────────────────
num, den = mk(λc)
basin_portrait_pcycle(num, den, 2; xinterval = (-2.0, 2.0), yinterval = (-2.0, 2.0),
                      iter = 400, show_plot = false, expprecision = 9,
                      savepath = joinpath(OUT, "dyn_copy_centre.png"))
areas = basin_measure(num, den; subdivision = 6, iter = 400, stopping = :certified)
println(io, "\n## Plano dinámico en el centro de la copia\n")
println(io, "Áreas esféricas (n = 6, pesos exactos, parada certificada) de las cuencas de ",
        "los puntos fijos de N_λ (claves de `basin_measure`):\n")
for k in sort(collect(keys(areas)))
    @printf(io, "- clave %d: %.4f sr\n", k, areas[k])
end
a2 = basin_measure_pcycle(num, den, 2; subdivision = 6, iter = 400, stopping = :certified)
println(io, "\nCuenca del 2-ciclo ajeno (`basin_measure_pcycle`, clave 1): ",
        @sprintf("%.4f sr = %.2f%% de la esfera.", get(a2, 1, 0.0), 100 * get(a2, 1, 0.0) / (4π)))

write(joinpath(OUT, "results.md"), String(take!(io)))
println("Resultados en ", OUT)
