# cubic_period2_centres.jl — Experimento 12: P_fail en TODOS los centros de periodo 2
# (módulo conjugación) de Newton y de Halley sobre p_λ(z) = (z−1)(z²+z+λ).
#
# Newton: centros = raíces de λ³ − λ² + 3λ − 1 (N_λ²(0) = 0).
# Halley: con c = crítico libre, λ = 1 + 6c²; H_λ²(c) = c se factoriza como
#   −3c(c−1)(7c²+c+1)·Q(c), Q de grado 15:
#   Q = 1830821c¹⁵ + 2328150c¹⁴ + 3317076c¹³ + 2467025c¹² + 2086764c¹¹ + 1117260c¹⁰
#     + 746189c⁹ + 238050c⁸ + 163512c⁷ + 31225c⁶ + 18168c⁵ + 3600c⁴ + 757c³ + 300c² + 10.
#   (c = 0: λ = 1 degenerado; c = 1 y 7c²+c+1 = 0: c es raíz de p_λ.)
#   Las 15 raíces de Q dan 7 pares conjugados + 1 centro real.
#
# Uso: julia --project -t auto scripts/04_cubic_failure/cubic_period2_centres.jl
# Salida: docs/experiments/cubic_halley/period2_centres_results.md

using RiemannBasins, Printf

const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_halley")
mkN(λ) = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
function mkH(λ)
    a = λ - 1
    (ComplexF64[a * λ, 0, 6λ, -a, 0, 3], ComplexF64[a^2, 3λ, 3a, 0, 6, 0])
end
function pfail(mk, λ; n)
    num, den = mk(λ)
    get(basin_measure(num, den; subdivision = n, iter = 400, stopping = :certified), 0, 0.0) / (4π)
end

newton = [0.36110308 + 0.0im, 0.31944846 + 1.63317024im]
halley = [(1.49889895 + 0.0im, "c₋"), (2.00476216 + 3.29496527im, "c₋"),
          (-1.97924608 + 2.68193501im, "c₋"), (0.77818575 + 0.24815986im, "c₊"),
          (0.32084641 + 0.13294339im, "c₊"), (0.26205393 + 0.02817865im, "c₊"),
          (0.11435098 + 0.73773480im, "c₊"), (-0.76995984 + 0.83836836im, "c₊")]

io = IOBuffer()
println(io, "# Experimento 12 — P_fail en todos los centros de periodo 2 (mód. conjugación)\n")
println(io, "| método | λ centro | crítico | n = 7 | n = 8 | n = 9 |\n|---|---|---|---|---|---|")
for λ in newton
    p = [100pfail(mkN, λ; n = n) for n in 7:9]
    @printf(io, "| Newton | %.8f %+.8fi | 0 | %.4f%% | %.4f%% | %.4f%% |\n", real(λ), imag(λ), p...)
    println("Newton ", λ, " hecho")
end
for (λ, cr) in halley
    p = [100pfail(mkH, λ; n = n) for n in 7:9]
    @printf(io, "| Halley | %.8f %+.8fi | %s | %.4f%% | %.4f%% | %.4f%% |\n", real(λ), imag(λ), cr, p...)
    println("Halley ", λ, " hecho")
end
write(joinpath(OUT, "period2_centres_results.md"), String(take!(io)))
println("Resultados en ", OUT)
