# cubic_halley.jl — Experimento 7: método de Halley sobre las cúbicas
#     p_λ(z) = (z − 1)(z² + z + λ) = z³ + (λ − 1)z − λ
#     H_λ(z) = z − 2pp'/(2p'² − pp'')
#            = (3z⁵ − (λ−1)z³ + 6λz² + λ(λ−1)) / (6z⁴ + 3(λ−1)z² + 3λz + (λ−1)²)
# Grado 5. Puntos críticos (2·5 − 2 = 8):
#     H' ∝ (z − 1)² (z² + z + λ)² (6z² − (λ − 1))
#     → cada raíz es crítica doble (convergencia cúbica) y quedan DOS libres
#       c± = ±√((λ − 1)/6).
# Resultante(num, den) = 9(λ−1)(λ+2)⁶(4λ−1)³: degenerados λ = 1 (z³−1, grado 4),
# λ = −2, λ = 1/4 (raíces dobles).
# ∞ es punto fijo repulsor (multiplicador 2).
#
# Uso: julia --project -t auto scripts/04_cubic_failure/cubic_halley.jl
# Salidas en docs/experiments/cubic_halley/

using RiemannBasins, Printf

const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_halley")
mkpath(OUT)

function mk(λ)
    a = λ - 1
    (ComplexF64[a * λ, 0, 6λ, -a, 0, 3], ComplexF64[a^2, 3λ, 3a, 0, 6, 0])
end
cplus(λ)  =  sqrt(complex((λ - 1) / 6))
cminus(λ) = -sqrt(complex((λ - 1) / 6))
roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])

# Combinación de los dos planos: malo si alguno de los dos puntos críticos libres
# cae en un ciclo ajeno; indeterminado si alguno es indeterminado; si no, la raíz
# a la que va c₊.
function combine(dp::ParameterPlaneData, dm::ParameterPlaneData)
    lab = similar(dp.label); per = similar(dp.period)
    for I in eachindex(lab)
        a, b = dp.label[I], dm.label[I]
        if a == -1 || b == -1
            lab[I] = -1; per[I] = a == -1 ? dp.period[I] : dm.period[I]
        elseif a == -2 || b == -2
            lab[I] = -2; per[I] = 0
        elseif a == 0 || b == 0
            lab[I] = 0; per[I] = 0
        else
            lab[I] = a; per[I] = 0
        end
    end
    ParameterPlaneData(dp.re, dp.im, lab, max.(dp.iterations, dm.iterations), per)
end

io = IOBuffer()
println(io, "# Experimento 7 — Halley sobre p_λ(z) = (z−1)(z²+z+λ)\n")
println(io, "Generado por `scripts/04_cubic_failure/cubic_halley.jl` (", Threads.nthreads(), " hilos).\n")
println(io, "Puntos críticos libres c± = ±√((λ−1)/6). Rama principal de √: c₊ y c₋ ",
        "se intercambian al cruzar λ ∈ (−∞, 1); por eso los planos individuales tienen ",
        "un corte en el eje real λ < 1 y el plano combinado no.\n")

# ── 0. Comprobaciones ────────────────────────────────────────────────────────
λt = 0.3 + 1.1im
num, den = mk(λt)
cps = critical_points(num, den)
println(io, "## Comprobaciones en λ = ", λt, "\n")
println(io, "Puntos críticos calculados por el paquete (", length(cps), "):\n")
for c in cps
    println(io, "- ", c)
end
println(io, "\nc₊ = ", cplus(λt), ", c₋ = ", cminus(λt), "\n")

# ── 1. Planos en la ventana de Newton y en una ventana amplia ────────────────
for (name, win, e) in (("newton_window", ((-2.0, 3.0), (-2.5, 2.5)), 7),
                       ("wide", ((-6.0, 6.0), (-6.0, 6.0)), 6))
    t = @elapsed begin
        dp = parameter_plane(mk, cplus,  roots3; xinterval = win[1], yinterval = win[2],
                             expprecision = e, maxiter = 400)
        dm = parameter_plane(mk, cminus, roots3; xinterval = win[1], yinterval = win[2],
                             expprecision = e, maxiter = 400)
    end
    dc = combine(dp, dm)
    for (tag, d) in (("cplus", dp), ("cminus", dm), ("both", dc))
        parameter_portrait(d; show_plot = false,
                           savepath = joinpath(OUT, "plane_$(name)_$(tag).png"),
                           title = "Halley on (z-1)(z^2+z+λ): $(tag)")
    end
    @printf("%s: %.1f s\n", name, t)
    @printf(io, "## Ventana %s: [%g,%g]×[%g,%g], paso 1/%d\n\n", name, win[1]..., win[2]..., 2^e)
    println(io, "| plano | malos | área | fracción | indeterminados |")
    println(io, "|---|---|---|---|---|")
    for (tag, d) in (("c₊", dp), ("c₋", dm), ("combinado", dc))
        ba = bad_parameter_area(d)
        @printf(io, "| %s | %d | %.5f | %.2e | %d |\n", tag, count(==(-1), d.label),
                ba.area, ba.fraction, count(==(0), d.label))
    end
    ps = dc.period[dc.label .== -1]
    println(io, "\nPeriodos de los ciclos ajenos (combinado):\n")
    for q in sort(unique(ps))
        @printf(io, "- periodo %d: %d parámetros\n", q, count(==(q), ps))
    end
    # dónde están los parámetros malos
    if !isempty(ps)
        idx = findall(==(-1), dc.label)
        res = [dc.re[I[2]] for I in idx]; ims = [dc.im[I[1]] for I in idx]
        @printf(io, "\nCaja de los malos: Re ∈ [%.3f, %.3f], Im ∈ [%.3f, %.3f]\n",
                minimum(res), maximum(res), minimum(ims), maximum(ims))
    end
    # ambos críticos malos a la vez
    @printf(io, "\nParámetros con c₊ y c₋ malos simultáneamente: %d\n\n",
            count(I -> dp.label[I] == -1 && dm.label[I] == -1, eachindex(dp.label)))
end

write(joinpath(OUT, "results.md"), String(take!(io)))
println("Resultados en ", OUT)
