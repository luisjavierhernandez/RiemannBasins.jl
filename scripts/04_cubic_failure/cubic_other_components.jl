# cubic_other_components.jl — Experimento 14 (art. 04, revisión):
# P_fail NORMALIZADO en todos los parámetros malos del barrido global de Newton
# y en los centros de periodo ≥ 3 del barrido de Halley (exp. 10).
#
# En el artículo (§5, "Other components") las demás componentes se descartan con
# P_fail^CGS (n = 5) y la desigualdad P_fail ≤ P_fail^CGS de la Remark rem:choice,
# que solo está apoyada numéricamente (Tabla tab:scale).  Aquí se calcula
# directamente P_fail (normalización :max) y P_fail^rms en los mismos 146
# parámetros malos (malla 1/128 en [-2,3] × [-2.5,2.5]), de modo que el
# descarte ya no depende de esa desigualdad.  De paso se comprueba
# P_fail ≤ P_fail^CGS en los 146 puntos.
#
# Halley (§6, "components of period ≥ 3"): el artículo usa P_fail^CGS ≤ 0.055 %
# (n = 7) y la misma desigualdad.  Aquí se calcula P_fail directamente en TODOS
# los centros de periodo ≥ 3 de scan_results.md (incluidos los 5 que allí
# quedaron sin calcular, marcados "—").
#
# Conjugación: q(w) = p_λ(Rw)/R³ = w³ + a w + b, a = (λ−1)/R², b = −λ/R³,
#   R = max_j |r_j| (:max),  R = (Σ|r_j|²/3)^{1/2} (:rms),  R = 1 (:cgs).
#
# Uso:  julia --project -t auto scripts/04_cubic_failure/cubic_other_components.jl
# Salida: docs/experiments/cubic_normalisation/other_components_results.md

using RiemannBasins, Printf

const RB  = RiemannBasins
const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_normalisation")
mkpath(OUT)

roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])
mk(λ)     = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])   # Newton de p_λ (R = 1)

function scale(λ, norm)
    norm === :cgs && return 1.0
    r = roots3(λ)
    norm === :max && return maximum(abs, r)
    norm === :rms && return sqrt(sum(abs2, r) / 3)
    error("norm")
end
function newton_coeffs(λ, R)
    a = (λ - 1) / R^2; b = -λ / R^3
    (ComplexF64[-b, 0, 0, 2], ComplexF64[a, 0, 3, 0])
end
function pfail(λ; norm = :max, n = 5, iter = 400)
    num, den = newton_coeffs(λ, scale(λ, norm))
    get(basin_measure(num, den; subdivision = n, iter = iter, stopping = :certified), 0, 0.0) / (4π)
end

# Halley para w³ + a w + b (coeficientes en orden ascendente)
function halley_coeffs(λ, R)
    a = (λ - 1) / R^2; b = -λ / R^3
    (ComplexF64[-a * b, 0, -6b, -a, 0, 3], ComplexF64[a^2, -3b, 3a, 0, 6, 0])
end
function pfail_halley(λ; norm = :max, n = 7, iter = 400)
    num, den = halley_coeffs(λ, scale(λ, norm))
    get(basin_measure(num, den; subdivision = n, iter = iter, stopping = :certified), 0, 0.0) / (4π)
end
crit_h(λ, s) = s * sqrt(complex((λ - 1) / 6))
# Centros de periodo ≥ 3 de docs/experiments/cubic_halley/scan_results.md (exp. 10)
const HALLEY_P3 = [
    (0.109844 + 0.737858im, +1, 4), (1.921429 + 0.0im, -1, 6), (2.918796 + 1.228474im, -1, 3),
    (0.644503 + 0.324249im, +1, 9), (-2.031468 + 2.496102im, -1, 3), (0.003665 + 3.850721im, -1, 3),
    (1.535288 + 3.441762im, -1, 3), (1.981532 + 3.289710im, -1, 6), (2.191682 + 0.0im, -1, 4),
    (2.339841 + 0.0im, -1, 5), (2.531053 + 2.612274im, -1, 3), (2.878935 + 1.007374im, -1, 8)]

# Componente de periodo 2: como los únicos centros de periodo 2 son λ_R, λ_c y λ̄_c
# (Prop. 3.2), todo parámetro malo con ciclo extraño de periodo 2 está en una de
# sus tres copias.  (Un criterio por distancia al centro es demasiado estrecho:
# la componente llega a ≈ 0.035 del centro.)

function main()
    io = IOBuffer()
    println(io, "# Experimento 14 — P_fail normalizado en todos los parámetros malos (Newton)\n")
    println(io, "Generado por `scripts/04_cubic_failure/cubic_other_components.jl` (",
            Threads.nthreads(), " hilos).\n")

    # ── Barrido: mismos parámetros malos que el experimento 3 ───────────────
    t = @elapsed d = parameter_plane(mk, λ -> 0.0 + 0im, roots3; xinterval = (-2.0, 3.0),
                                     yinterval = (-2.5, 2.5), expprecision = 7, maxiter = 600)
    badλ = [complex(d.re[j], d.im[i]) for i in axes(d.label, 1), j in axes(d.label, 2)
            if d.label[i, j] == -1]
    per  = [d.period[i, j] for i in axes(d.label, 1), j in axes(d.label, 2)
            if d.label[i, j] == -1]
    N = length(badλ)
    @printf("barrido: %d malos (%.0f s)\n", N, t)

    # ── P_fail en las tres normalizaciones (n = 5) ──────────────────────────
    Pc = zeros(N); Pm = zeros(N); Pr = zeros(N)
    t = @elapsed Threads.@threads for k in 1:N
        Pc[k] = pfail(badλ[k]; norm = :cgs)
        Pm[k] = pfail(badλ[k]; norm = :max)
        Pr[k] = pfail(badλ[k]; norm = :rms)
    end
    @printf("medidas n = 5: %.0f s\n", t)

    inP2  = per .== 2
    other = findall(!, inP2)

    println(io, "## 1. Resumen (malla 1/128, ", N, " parámetros malos, n = 5)\n")
    @printf(io, "- En la componente de periodo 2 (tres copias): %d puntos.\n", count(inP2))
    @printf(io, "- En otras componentes: %d puntos.\n", length(other))
    @printf(io, "- Máximo de P_fail en la componente de periodo 2: %.4f %%.\n", 100maximum(Pm[inP2]))
    if !isempty(other)
        @printf(io, "- Máximo de P_fail en otras componentes: %.4f %%.\n", 100maximum(Pm[other]))
        @printf(io, "- Máximo de P_fail^rms en otras componentes: %.4f %%.\n", 100maximum(Pr[other]))
    end
    viol = findall(k -> Pm[k] > Pc[k] + 1e-12, 1:N)
    @printf(io, "- Puntos con P_fail > P_fail^CGS: %d de %d", length(viol), N)
    if !isempty(viol)
        @printf(io, " (máximo exceso %.4f pp)", 100maximum(Pm[viol] .- Pc[viol]))
    end
    println(io, ".\n")
    println(io, "Error de discretización a n = 5: ≈ 0.1 pp.\n")

    # ── Los 15 mayores fuera de la componente de periodo 2 ──────────────────
    println(io, "## 2. Otras componentes: los 15 valores mayores de P_fail (n = 5)\n")
    println(io, "| λ (CGS) | periodo | R = max|r_j| | P_fail^CGS | P_fail | P_fail^rms |")
    println(io, "|---|---|---|---|---|---|")
    ord = other[sortperm(Pm[other]; rev = true)]
    for k in ord[1:min(15, end)]
        λ = badλ[k]
        @printf(io, "| %.5f%+.5fi | %d | %.4f | %.4f %% | %.4f %% | %.4f %% |\n",
                real(λ), imag(λ), per[k], scale(λ, :max), 100Pc[k], 100Pm[k], 100Pr[k])
    end

    # ── Comprobación a n = 7 de los 5 mayores ───────────────────────────────
    println(io, "\n## 3. Comprobación a n = 7 de los 5 mayores fuera del periodo 2\n")
    println(io, "| λ (CGS) | P_fail n=5 | P_fail n=7 | P_fail^rms n=7 |")
    println(io, "|---|---|---|---|")
    top = ord[1:min(5, end)]
    P7 = zeros(length(top)); R7 = zeros(length(top))
    Threads.@threads for i in eachindex(top)
        P7[i] = pfail(badλ[top[i]]; norm = :max, n = 7)
        R7[i] = pfail(badλ[top[i]]; norm = :rms, n = 7)
    end
    for (i, k) in enumerate(top)
        λ = badλ[k]
        @printf(io, "| %.5f%+.5fi | %.4f %% | %.4f %% | %.4f %% |\n",
                real(λ), imag(λ), 100Pm[k], 100P7[i], 100R7[i])
    end
    println("comprobación n = 7 hecha")

    # ── Halley: centros de periodo ≥ 3 ─────────────────────────────────────
    println(io, "\n## 4. Halley: centros de periodo ≥ 3 (n = 7)\n")
    println(io, "Centros de `docs/experiments/cubic_halley/scan_results.md`; `lab` = clasificación ",
            "del crítico indicado en el centro (−1: capturado por un ciclo extraño).\n")
    println(io, "| λ centro | crítico | periodo | lab | R = max|r_j| | P_fail^CGS | P_fail | P_fail^rms |")
    println(io, "|---|---|---|---|---|---|---|---|")
    nh = length(HALLEY_P3)
    Hc = zeros(nh); Hm = zeros(nh); Hr = zeros(nh); Hl = zeros(Int, nh)
    Threads.@threads for i in 1:nh
        λ, sg, _ = HALLEY_P3[i]
        Hl[i] = RB._classify_parameter(halley_coeffs(λ, 1.0)..., crit_h(λ, sg), roots3(λ);
                                       maxiter = 600, max_period = 30, certify = true)[1]
        Hc[i] = pfail_halley(λ; norm = :cgs)
        Hm[i] = pfail_halley(λ; norm = :max)
        Hr[i] = pfail_halley(λ; norm = :rms)
    end
    for i in 1:nh
        λ, sg, q = HALLEY_P3[i]
        @printf(io, "| %.6f%+.6fi | c%s | %d | %d | %.4f | %.4f %% | %.4f %% | %.4f %% |\n",
                real(λ), imag(λ), sg > 0 ? "₊" : "₋", q, Hl[i], scale(λ, :max),
                100Hc[i], 100Hm[i], 100Hr[i])
    end
    @printf(io, "\nMáximos: P_fail^CGS %.4f %%, P_fail %.4f %%, P_fail^rms %.4f %%. ",
            100maximum(Hc), 100maximum(Hm), 100maximum(Hr))
    @printf(io, "Centros con P_fail > P_fail^CGS: %d de %d.\n", count(Hm .> Hc .+ 1e-12), nh)
    println("Halley hecho")

    # ── Tabla completa ──────────────────────────────────────────────────────
    println(io, "\n## 5. Newton: tabla completa\n")
    println(io, "| λ (CGS) | periodo | comp. periodo 2 | P_fail^CGS | P_fail | P_fail^rms |")
    println(io, "|---|---|---|---|---|---|")
    for k in sortperm(Pm; rev = true)
        λ = badλ[k]
        @printf(io, "| %.5f%+.5fi | %d | %s | %.4f %% | %.4f %% | %.4f %% |\n",
                real(λ), imag(λ), per[k], inP2[k] ? "sí" : "no", 100Pc[k], 100Pm[k], 100Pr[k])
    end

    write(joinpath(OUT, "other_components_results.md"), String(take!(io)))
    println("Resultados en ", OUT)
end

main()
