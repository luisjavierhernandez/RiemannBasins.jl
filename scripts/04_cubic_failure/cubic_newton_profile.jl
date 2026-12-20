# cubic_newton_profile.jl — Experimento 4: perfil de P_fail en la cardioide de
# la copia de periodo 2, con subdivisiones finas (n = 7, 8) y convergencia en
# el centro (n = 5 … 9).  Objetivo: separar la variación real de P_fail del
# error de discretización (≈ 0,1–0,2 % con n = 5–6).
#
# Uso:  julia --project -t auto scripts/04_cubic_failure/cubic_newton_profile.jl
# Salidas: docs/experiments/cubic_newton/profile_results.md, profile.png

using RiemannBasins, Printf, Plots

const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_newton")
mk(λ) = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
function pfail(λ; n = 7, iter = 400)
    num, den = mk(λ)
    a = basin_measure(num, den; subdivision = n, iter = iter, stopping = :certified)
    return get(a, 0, 0.0) / (4π)
end

function main()
    λc = 0.31944846 + 1.63317024im
    io = IOBuffer()
    println(io, "# Experimento 4 — perfil de P_fail en la copia de periodo 2\n")

    # Convergencia en el centro
    println(io, "## Convergencia en el centro λc = 0.319448+1.633170i\n")
    println(io, "| n | celdas | P_fail |")
    println(io, "|---|---|---|")
    for n in 5:9
        t = @elapsed p = pfail(λc; n = n)
        @printf(io, "| %d | %d | %.4f %% |\n", n, 6 * 4^n, 100p)
        @printf("centro n = %d: %.4f %% (%.1f s)\n", n, 100p, t)
    end

    # Perfiles horizontal y vertical a través del centro
    s = range(-0.015, 0.015; length = 13)
    plt = plot(xlabel = "desplazamiento desde λc", ylabel = "P_fail (%)", size = (900, 500),
               title = "P_fail across the main cardioid of the period-2 copy")
    println(io, "\n## Perfiles (13 puntos, semiancho 0.015)\n")
    println(io, "| dirección | desplazamiento | P_fail n=7 | P_fail n=8 |")
    println(io, "|---|---|---|---|")
    for (nombre, u) in (("real", 1.0 + 0im), ("imaginaria", 0.0 + 1im))
        P7 = zeros(length(s)); P8 = zeros(length(s))
        Threads.@threads for k in eachindex(s)
            λ = λc + s[k] * u
            P7[k] = pfail(λ; n = 7); P8[k] = pfail(λ; n = 8)
        end
        for k in eachindex(s)
            @printf(io, "| %s | %+.4f | %.4f %% | %.4f %% |\n", nombre, s[k], 100P7[k], 100P8[k])
        end
        plot!(plt, collect(s), 100 .* P7; marker = :circle, ls = :dash, label = "$nombre, n=7")
        plot!(plt, collect(s), 100 .* P8; marker = :square, label = "$nombre, n=8")
        println("perfil ", nombre, " hecho")
    end
    savefig(plt, joinpath(OUT, "profile.png"))
    write(joinpath(OUT, "profile_results.md"), String(take!(io)))
    println("Resultados en ", OUT)
end

main()
