# cubic_timing.jl — tiempo de cálculo de P_fail (basin_measure, parada certificada,
# 400 iteraciones) para Newton y Halley en un parámetro malo, n = 7, 8, 9.
# La primera llamada (n = 5) solo sirve para compilar y no se mide.
#
# Uso: julia --project -t auto scripts/04_cubic_failure/cubic_timing.jl
# Salida: docs/experiments/cubic_halley/timing_results.md

using RiemannBasins, Printf

const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_halley")
mkN(λ) = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
function mkH(λ)
    a = λ - 1
    (ComplexF64[a * λ, 0, 6λ, -a, 0, 3], ComplexF64[a^2, 3λ, 3a, 0, 6, 0])
end
pfail(mk, λ, n) = (nd = mk(λ);
    get(basin_measure(nd...; subdivision = n, iter = 400, stopping = :certified), 0, 0.0) / (4π))

cases = [("Newton", mkN, 0.31944846 + 1.63317024im), ("Halley", mkH, 1.49889895 + 0.0im)]

io = IOBuffer()
println(io, "# Tiempo de cálculo de P_fail\n")
@printf(io, "%d hilos, Julia %s, %s.\n\n", Threads.nthreads(), VERSION, Sys.CPU_NAME)
println(io, "| método | λ | n | celdas | tiempo (s) | P_fail |\n|---|---|---|---|---|---|")
for (name, mk, λ) in cases
    pfail(mk, λ, 5)                                  # compilación
    for n in 7:9
        GC.gc()
        t = @elapsed P = pfail(mk, λ, n)
        @printf(io, "| %s | %.4f%+.4fi | %d | %d | %.1f | %.4f%% |\n",
                name, real(λ), imag(λ), n, 6 * 4^n, t, 100P)
        @printf("%s n = %d: %.1f s\n", name, n, t)
    end
end
write(joinpath(OUT, "timing_results.md"), String(take!(io)))
println("Resultados en ", OUT)
