# cubic_newton_max2d.jl — Experimento 5: máximo 2D de P_fail con subdivisión
# fina.  Malla 9×9 con n = 8 en la cardioide de la copia de periodo 2 y
# refinamiento 5×5 con n = 9 alrededor del mejor punto.
#
# Uso:  julia --project -t auto scripts/04_cubic_failure/cubic_newton_max2d.jl
# Salidas: docs/experiments/cubic_newton/max2d_results.md, max2d.png

using RiemannBasins, Printf, Plots

const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_newton")
mk(λ) = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
function pfail(λ; n = 8, iter = 400)
    num, den = mk(λ)
    a = basin_measure(num, den; subdivision = n, iter = iter, stopping = :certified)
    return get(a, 0, 0.0) / (4π)
end

function grid_eval(xs, ys, n)
    P = zeros(length(ys), length(xs))
    Threads.@threads for j in eachindex(xs)
        for i in eachindex(ys)
            P[i, j] = pfail(complex(xs[j], ys[i]); n = n)
        end
    end
    return P
end

function main()
    io = IOBuffer()
    println(io, "# Experimento 5 — máximo 2D de P_fail (copia de periodo 2)\n")
    λc = 0.31944846 + 1.63317024im

    # Malla gruesa n = 8
    xs = range(0.318, 0.334; length = 9); ys = range(1.641, 1.625; length = 9)
    t = @elapsed P = grid_eval(xs, ys, 8)
    k = argmax(P); λ1 = complex(xs[k[2]], ys[k[1]])
    @printf("malla n = 8: %.1f s, máximo %.4f %% en %.4f%+.4fi\n", t, 100P[k], real(λ1), imag(λ1))
    @printf(io, "## Malla 9×9, n = 8, paso 0.002\n\nMáximo: **%.4f %%** en λ = %.4f%+.4fi ",
            100P[k], real(λ1), imag(λ1))
    @printf(io, "(centro de la copia: %.4f %%).\n", 100 * pfail(λc; n = 8))
    hm = heatmap(collect(xs), reverse(collect(ys)), 100 .* reverse(P; dims = 1);
                 aspect_ratio = :equal, c = :inferno, xlabel = "Re(λ)", ylabel = "Im(λ)",
                 colorbar_title = "P_fail (%)", size = (800, 700),
                 title = "P_fail in the period-2 cardioid (n = 8)")
    scatter!(hm, [real(λc)], [imag(λc)]; marker = :x, color = :cyan, label = "centre")
    scatter!(hm, [real(λ1)], [imag(λ1)]; marker = :star5, color = :white, label = "max (n=8)")
    savefig(hm, joinpath(OUT, "max2d.png"))

    # Refinamiento n = 9
    xs2 = range(real(λ1) - 0.001, real(λ1) + 0.001; length = 5)
    ys2 = range(imag(λ1) + 0.001, imag(λ1) - 0.001; length = 5)
    t = @elapsed P2 = grid_eval(xs2, ys2, 9)
    k2 = argmax(P2); λ2 = complex(xs2[k2[2]], ys2[k2[1]])
    @printf("refinamiento n = 9: %.1f s, máximo %.4f %%\n", t, 100P2[k2])
    @printf(io, "\n## Refinamiento 5×5, n = 9, paso 0.0005\n\nMáximo: **%.4f %%** en λ = %.5f%+.5fi.\n",
            100P2[k2], real(λ2), imag(λ2))
    println(io, "\n| n | P_fail en el máximo | P_fail en el centro |")
    println(io, "|---|---|---|")
    for n in (7, 8, 9)
        @printf(io, "| %d | %.4f %% | %.4f %% |\n", n, 100 * pfail(λ2; n = n), 100 * pfail(λc; n = n))
    end
    write(joinpath(OUT, "max2d_results.md"), String(take!(io)))
    println("Resultados en ", OUT)
end

main()
