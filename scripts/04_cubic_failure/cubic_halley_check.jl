# cubic_halley_check.jl — Experimento 11: P_fail con n = 8, 9 en los centros de las
# copias de periodo 2 de Halley halladas en el barrido (exp10).
# Uso: julia --project -t auto scripts/04_cubic_failure/cubic_halley_check.jl
using RiemannBasins, Printf
const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_halley")
function mk(λ)
    a = λ - 1
    (ComplexF64[a * λ, 0, 6λ, -a, 0, 3], ComplexF64[a^2, 3λ, 3a, 0, 6, 0])
end
function pfail(λ; n)
    num, den = mk(λ)
    get(basin_measure(num, den; subdivision = n, iter = 400, stopping = :certified), 0, 0.0) / (4π)
end
centres = [("R (real, c₋)", 1.49889895 + 0.0im), ("D (c₋)", 2.00476216 + 3.29496527im),
           ("c₊ cerca de 0.78+0.25i", 0.778186 + 0.248160im),
           ("c₋ cerca de -1.98+2.68i", -1.979246 + 2.681935im),
           ("c₊ cerca de 0.32+0.13i", 0.320846 + 0.132943im),
           ("c₊ cerca de -0.77+0.84i", -0.769960 + 0.838368im)]
io = IOBuffer()
println(io, "# Experimento 11 — P_fail en centros de periodo 2 de Halley\n")
println(io, "| copia | λ centro | n = 7 | n = 8 | n = 9 |\n|---|---|---|---|---|")
for (name, λ) in centres
    p = [100pfail(λ; n = n) for n in 7:9]
    @printf(io, "| %s | %.6f %+.6fi | %.4f%% | %.4f%% | %.4f%% |\n", name, real(λ), imag(λ), p...)
    println(name, " hecho")
end
write(joinpath(OUT, "check_results.md"), String(take!(io)))
println("Resultados en ", OUT)
