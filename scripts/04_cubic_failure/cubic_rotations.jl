# cubic_rotations.jl — Experimento 15 (art. 04, revisión M2): error de
# discretización de P_fail mediante rotaciones aleatorias de la esfera.
#
# Una rotación de S² es una Möbius U(z) = (a z + b)/(−b̄ z + ā), |a|²+|b|² = 1
# (matriz de SU(2)).  Es una isometría de la métrica esférica, así que el mapa
# conjugado g = U⁻¹ ∘ f ∘ U tiene un conjunto de no convergencia U⁻¹(E_f) con la
# MISMA área que E_f.  Lo único que cambia es la posición de ese conjunto
# respecto de la subdivisión cúbica.  La dispersión de P_fail sobre rotaciones
# aleatorias (medida de Haar en SU(2)) mide por tanto el error de
# discretización a n fijo.
#
# Casos (normalización :max, Def. 3.1):
#   Newton: centro de periodo 2 (λ_c) y máximo 2D (0.327448+1.629970i).
#   Halley: centro de la clase III (1.49889895) y máximo 2D (1.500899−0.000500i).
# Para cada caso y n ∈ {8, 9}: valor sin rotar y K = 10 rotaciones aleatorias.
#
# Uso:  julia --project -t auto scripts/04_cubic_failure/cubic_rotations.jl
# Salida: docs/experiments/cubic_normalisation/rotations_results.md

using RiemannBasins, Printf, Random, Statistics, LinearAlgebra

const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_normalisation")
mkpath(OUT)

const K    = 10          # rotaciones por caso
const SEED = 20261208

# ── Cúbicas normalizadas ────────────────────────────────────────────────────
roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])
Rmax(λ)   = maximum(abs, roots3(λ))
function newton_coeffs(λ)
    R = Rmax(λ); a = (λ - 1) / R^2; b = -λ / R^3
    (ComplexF64[-b, 0, 0, 2], ComplexF64[a, 0, 3, 0])
end
function halley_coeffs(λ)
    R = Rmax(λ); a = (λ - 1) / R^2; b = -λ / R^3
    (ComplexF64[-a * b, 0, -6b, -a, 0, 3], ComplexF64[a^2, -3b, 3a, 0, 6, 0])
end

# ── Conjugación por una Möbius en coordenadas homogéneas ────────────────────
# Un polinomio homogéneo de grado d, P(x,y) = Σ p_k x^k y^(d−k), se guarda como
# el vector ascendente p (p[k+1] = coeficiente de x^k), igual que en el paquete.
function linpow(α, β, k)                 # (αX + βY)^k
    [binomial(k, j) * α^j * β^(k - j) for j in 0:k]
end
function conv(u, v)
    w = zeros(ComplexF64, length(u) + length(v) - 1)
    for i in eachindex(u), j in eachindex(v)
        w[i + j - 1] += u[i] * v[j]
    end
    w
end
function compose_lin(p, M)               # P(aX + bY, cX + dY)
    d = length(p) - 1
    a, b, c, dd = M[1, 1], M[1, 2], M[2, 1], M[2, 2]
    out = zeros(ComplexF64, d + 1)
    for k in 0:d
        out .+= p[k + 1] .* conv(linpow(a, b, k), linpow(c, dd, d - k))
    end
    out
end
# g = U⁻¹ ∘ f ∘ U, con U dada por M: G = adj(M) · F(M v)
function conjugate(num, den, M)
    P = compose_lin(num, M); Q = compose_lin(den, M)
    a, b, c, dd = M[1, 1], M[1, 2], M[2, 1], M[2, 2]
    (dd .* P .- b .* Q, -c .* P .+ a .* Q)
end
function haar_su2(rng)
    q = randn(rng, 4); q ./= norm(q)
    a = complex(q[1], q[2]); b = complex(q[3], q[4])
    ComplexF64[a b; -conj(b) conj(a)]
end

# Comprobación numérica de la conjugación en un punto
function check_conjugation(num, den, M)
    f(z)    = evalpoly(z, num) / evalpoly(z, den)
    a, b, c, dd = M[1, 1], M[1, 2], M[2, 1], M[2, 2]
    U(z)    = (a * z + b) / (c * z + dd)
    Uinv(w) = (dd * w - b) / (-c * w + a)
    gn, gd  = conjugate(num, den, M)
    z0 = 0.3 + 0.2im
    abs(evalpoly(z0, gn) / evalpoly(z0, gd) - Uinv(f(U(z0))))
end

pfail(num, den, n) =
    get(basin_measure(num, den; subdivision = n, iter = 400, stopping = :certified), 0, 0.0) / (4π)

function main()
    io = IOBuffer()
    println(io, "# Experimento 15 — error de discretización por rotaciones aleatorias\n")
    println(io, "Generado por `scripts/04_cubic_failure/cubic_rotations.jl` (", Threads.nthreads(),
            " hilos). Normalización de la Def. 3.1; ", K,
            " rotaciones de Haar en SU(2) por caso (semilla ", SEED, ").\n")

    cases = [("Newton, centro p2",  :newton, 0.31944846 + 1.63317024im),
             ("Newton, máximo 2D",  :newton, 0.327448 + 1.629970im),
             ("Halley, centro III", :halley, 1.49889895 + 0.0im),
             ("Halley, máximo 2D",  :halley, 1.500899 - 0.000500im)]

    rng  = MersenneTwister(SEED)
    rots = [haar_su2(rng) for _ in 1:K]

    # comprobación de la conjugación
    err = maximum(check_conjugation((m === :newton ? newton_coeffs(λ) : halley_coeffs(λ))..., M)
                  for (_, m, λ) in cases, M in rots)
    @printf(io, "Comprobación de la conjugación: max |g(z₀) − U⁻¹f(U z₀)| = %.1e.\n\n", err)
    @printf("conjugación: error %.1e\n", err)

    println(io, "## Resumen (P_fail en %)\n")
    println(io, "| caso | λ (CGS) | n | sin rotar | media | desv. típ. | mín | máx |")
    println(io, "|---|---|---|---|---|---|---|---|")
    detail = IOBuffer()
    for (name, m, λ) in cases, n in (8, 9)
        num, den = m === :newton ? newton_coeffs(λ) : halley_coeffs(λ)
        P0 = pfail(num, den, n)
        P  = zeros(K)
        t = @elapsed Threads.@threads for k in 1:K
            g = conjugate(num, den, rots[k])
            P[k] = pfail(g..., n)
        end
        @printf(io, "| %s | %.6f%+.6fi | %d | %.4f | %.4f | %.4f | %.4f | %.4f |\n",
                name, real(λ), imag(λ), n, 100P0, 100mean(P), 100std(P),
                100minimum(P), 100maximum(P))
        @printf(detail, "| %s | %d | %s |\n", name, n, join((@sprintf("%.4f", 100p) for p in P), ", "))
        @printf("%s, n = %d: %.0f s\n", name, n, t)
    end
    println(io, "\n## Valores individuales (P_fail en %)\n")
    println(io, "| caso | n | rotaciones 1–", K, " |\n|---|---|---|")
    print(io, String(take!(detail)))

    write(joinpath(OUT, "rotations_results.md"), String(take!(io)))
    println("Resultados en ", OUT)
end

main()
