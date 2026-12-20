# cubic_period34_centres.jl — Experimento 14 (revisión M3): P_fail (normalización
# max: baricentro 0, raíz mayor de módulo 1) en los centros de periodo 3 y 4.
#
# Centros obtenidos algebraicamente (SymPy + mpmath; ver comentarios):
#   Newton: N^q(0) = 0 en coordenadas homogéneas; tras quitar los factores de
#     periodos divisores quedan polinomios en λ de grado 12 (q = 3) y 36 (q = 4).
#   Halley: con λ = 1 + 6c², H^3(c) = c; quitando el factor de periodo 1 queda un
#     polinomio en c de grado 90 (raíces simples).
#   Las raíces se agrupan en clases (misma cúbica) por λ ↦ r₃/r₂², r₂/r₃² y
#   conjugación; de cada clase se toma el representante con max|r_j| = 1, donde
#   P_fail = P_fail^CGS.  Newton: q=3 → 3 cúbicas, q=4 → 8; Halley: q=3 → 16.
#   Halley q = 4 (grado ≈ 470) no se ha hecho algebraicamente: se usan los dos
#   centros de periodo 4 del barrido (exp10), refinados aquí.
#
# Uso: julia --project -t auto scripts/04_cubic_failure/cubic_period34_centres.jl
# Salida: docs/experiments/cubic_normalisation/period34_results.md

using RiemannBasins, Printf

const RB  = RiemannBasins
const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_normalisation")
mkpath(OUT)

roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])
function scale(λ, norm)
    r = roots3(λ)
    norm === :max ? maximum(abs, r) : sqrt(sum(abs2, r) / 3)
end
newton_ab(a, b) = (ComplexF64[-b, 0, 0, 2], ComplexF64[a, 0, 3, 0])
halley_ab(a, b) = (ComplexF64[-a * b, 0, -6b, -a, 0, 3], ComplexF64[a^2, -3b, 3a, 0, 6, 0])
coeffs(m, λ, R) = (a = (λ - 1) / R^2; b = -λ / R^3; m === :newton ? newton_ab(a, b) : halley_ab(a, b))
function pfail(m, λ; norm = :max, n = 8)
    num, den = coeffs(m, λ, scale(λ, norm))
    get(basin_measure(num, den; subdivision = n, iter = 400, stopping = :certified), 0, 0.0) / (4π)
end
crit(m, λ, s) = m === :newton ? 0.0 + 0im : s * sqrt(complex((λ - 1) / 6))
Tλ(m, λ, z) = (nd = coeffs(m, λ, 1.0); evalpoly(z, nd[1]) / evalpoly(z, nd[2]))
function centre(m, λ0, s, q)
    g(l) = (c = crit(m, l, s); z = c; for _ in 1:q; z = Tλ(m, l, z); end; z - c)
    λ = complex(λ0)
    for _ in 1:60
        f = g(λ); h = 1e-8 * (1 + abs(λ)); δ = f / ((g(λ + h) - f) / h)
        λ -= δ
        abs(δ) < 1e-14 * (1 + abs(λ)) && return λ, true
    end
    λ, false
end

newton3 = [0.26744849, 0.51065046, 0.33771431 - 0.01135713im]
newton4 = [0.25375410, 0.28758511, 0.35689684, 0.64180428, 0.26600599 + 0.00077462im,
           0.33854534 + 0.00549822im, 0.32986463 + 0.00929715im, 0.47524876 - 0.01999037im]
halley3 = [0.64381800 - 0.32325973im, 0.95687334 - 0.06723000im, 0.78450667 - 0.20710432im,
           0.83499097 - 0.13857404im, 0.40623282 - 0.24129131im, 0.34561371 - 0.16391166im,
           0.31521773 + 0.11456413im, 0.30665643 - 0.13007911im, 0.29592369 + 0.12049835im,
           0.28595234 - 0.07335375im, 0.27062096 - 0.04486149im, 0.26150657 + 0.02492008im,
           0.25970434 + 0.02707407im, 0.25810031 - 0.02533362im, 0.25445506 - 0.01056592im,
           0.25107471 + 0.00260211im]
halley4 = [0.31982208 - 0.13230023im, 0.58031444 + 0.34569600im]   # del barrido (aprox.)

io = IOBuffer()
println(io, "# Experimento 14 — P_fail (normalización max) en centros de periodo 3 y 4\n")
println(io, "Generado por `scripts/04_cubic_failure/cubic_period34_centres.jl` (", Threads.nthreads(), " hilos). ",
        "λ = representante con max|r_j| = 1 de cada clase (cúbica). Clasificación ",
        "verificada en el centro (etiqueta −1 y periodo).\n")
println(io, "| método | q | λ centro | crítico | clasif. (lab, q) | P_fail n=8 | P_fail n=9 | P_rms n=9 |")
println(io, "|---|---|---|---|---|---|---|---|")
best = Dict{Tuple{Symbol,Int},Float64}()
for (m, q, list) in ((:newton, 3, newton3), (:newton, 4, newton4),
                     (:halley, 3, halley3), (:halley, 4, halley4))
    for λ0 in list
        # refinar (y elegir el crítico periódico)
        sols = [(centre(m, λ0, s, q)..., s) for s in (m === :newton ? (1,) : (1, -1))]
        k = findfirst(x -> x[2] && abs(x[1] - λ0) < 1e-3, sols)
        k === nothing && (@printf(io, "| %s | %d | %.8f %+.8fi | — | no converge | | | |\n",
                                  m, q, real(λ0), imag(λ0)); continue)
        λ, _, s = sols[k]
        lab, _, qv = RB._classify_parameter(coeffs(m, λ, 1.0)..., crit(m, λ, s), roots3(λ);
                                            maxiter = 800, max_period = 30, certify = true)
        p8 = pfail(m, λ; n = 8); p9 = pfail(m, λ; n = 9); r9 = pfail(m, λ; norm = :rms, n = 9)
        best[(m, q)] = max(get(best, (m, q), 0.0), p9)
        @printf(io, "| %s | %d | %.8f %+.8fi | %s | (%d, %d) | %.4f%% | %.4f%% | %.4f%% |\n",
                m, q, real(λ), imag(λ), m === :newton ? "0" : (s > 0 ? "c₊" : "c₋"),
                lab, qv, 100p8, 100p9, 100r9)
        @printf("%s q=%d λ=%.5f%+.5fi: %.4f %%\n", m, q, real(λ), imag(λ), 100p9)
    end
end
println(io, "\n## Máximo por método y periodo (n = 9)\n")
for k in sort(collect(keys(best)))
    @printf(io, "- %s, periodo %d: %.4f%%\n", k[1], k[2], 100best[k])
end
write(joinpath(OUT, "period34_results.md"), String(take!(io)))
println("Resultados en ", OUT)
