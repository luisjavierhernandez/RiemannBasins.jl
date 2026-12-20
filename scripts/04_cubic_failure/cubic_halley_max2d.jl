# cubic_halley_max2d.jl — Experimento 9: máximo 2D de P_fail para Halley en las dos
# copias de periodo 2 halladas en el exp8 (crítico libre c₋):
#     R: centro λ ≈ 1.49889895 (eje real)      D: centro λ ≈ 2.00476216 + 3.29496527i
# Malla 11×11 (solo parámetros malos) con n = 8; refinamiento 5×5 con n = 9.
#
# Uso:  julia --project -t auto scripts/04_cubic_failure/cubic_halley_max2d.jl
# Salidas: docs/experiments/cubic_halley/max2d_results.md, max2d_{R,D}.png

using RiemannBasins, Printf, Plots

const RB  = RiemannBasins
const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_halley")

function mk(λ)
    a = λ - 1
    (ComplexF64[a * λ, 0, 6λ, -a, 0, 3], ComplexF64[a^2, 3λ, 3a, 0, 6, 0])
end
crit(λ, s) = s * sqrt(complex((λ - 1) / 6))
roots3(λ)  = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])

function pfail(λ; n = 8, iter = 400)
    num, den = mk(λ)
    a = basin_measure(num, den; subdivision = n, iter = iter, stopping = :certified)
    get(a, 0, 0.0) / (4π)
end
isbad(λ) = any(s -> RB._classify_parameter(mk(λ)..., crit(λ, s), roots3(λ); maxiter = 600,
                                            max_period = 30, certify = true)[1] == -1, (1, -1))

function grid_eval(xs, ys, n)
    P = fill(NaN, length(ys), length(xs))
    Threads.@threads for j in eachindex(xs)
        for i in eachindex(ys)
            λ = complex(xs[j], ys[i])
            isbad(λ) && (P[i, j] = pfail(λ; n = n))
        end
    end
    P
end

function main()
    io = IOBuffer()
    println(io, "# Experimento 9 — máximo 2D de P_fail para Halley (copias de periodo 2)\n")
    println(io, "Generado por `scripts/04_cubic_failure/cubic_halley_max2d.jl` (", Threads.nthreads(), " hilos).\n")
    for (name, λc, h) in (("R", 1.49889895 + 0.0im, 0.010),
                          ("D", 2.00476216 + 3.29496527im, 0.025))
        xs = range(real(λc) - h, real(λc) + h; length = 11)
        ys = range(imag(λc) + h, imag(λc) - h; length = 11)
        t = @elapsed P = grid_eval(xs, ys, 8)
        Q = replace(P, NaN => -1.0); k = argmax(Q); λ1 = complex(xs[k[2]], ys[k[1]])
        @printf("%s malla n = 8: %.1f s, máximo %.4f %%\n", name, t, 100Q[k])
        @printf(io, "## Copia %s (centro %.8f %+.8fi)\n\n", name, real(λc), imag(λc))
        @printf(io, "Malla 11×11, paso %.4f, n = 8: %d parámetros malos. Máximo **%.4f %%** en λ = %.5f%+.5fi.\n",
                2h / 10, count(!isnan, P), 100Q[k], real(λ1), imag(λ1))
        hm = heatmap(collect(xs), reverse(collect(ys)), 100 .* reverse(P; dims = 1);
                     aspect_ratio = :equal, c = :inferno, xlabel = "Re(λ)", ylabel = "Im(λ)",
                     colorbar_title = "P_fail (%)", size = (800, 700),
                     title = "Halley: P_fail in copy $(name) (n = 8)")
        scatter!(hm, [real(λc)], [imag(λc)]; marker = :x, color = :cyan, label = "centre")
        scatter!(hm, [real(λ1)], [imag(λ1)]; marker = :star5, color = :white, label = "max (n=8)")
        savefig(hm, joinpath(OUT, "max2d_$(name).png"))

        d2 = h / 10
        xs2 = range(real(λ1) - d2, real(λ1) + d2; length = 5)
        ys2 = range(imag(λ1) + d2, imag(λ1) - d2; length = 5)
        t = @elapsed P2 = grid_eval(xs2, ys2, 9)
        Q2 = replace(P2, NaN => -1.0); k2 = argmax(Q2); λ2 = complex(xs2[k2[2]], ys2[k2[1]])
        @printf("%s refinamiento n = 9: %.1f s, máximo %.4f %%\n", name, t, 100Q2[k2])
        @printf(io, "\nRefinamiento 5×5, paso %.5f, n = 9: máximo **%.4f %%** en λ = %.6f%+.6fi.\n\n",
                d2 / 2, 100Q2[k2], real(λ2), imag(λ2))
        println(io, "| n | P_fail en el máximo | P_fail en el centro |")
        println(io, "|---|---|---|")
        for n in (7, 8, 9)
            @printf(io, "| %d | %.4f %% | %.4f %% |\n", n, 100pfail(λ2; n = n), 100pfail(λc; n = n))
        end
        println(io)
    end
    write(joinpath(OUT, "max2d_results.md"), String(take!(io)))
    println("Resultados en ", OUT)
end

main()
