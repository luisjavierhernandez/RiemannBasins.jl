# cubic_normalisation.jl — Experimento 13 (revisión M1): P_fail con normalización
# intrínseca.
#
# En la familia de CGS, p_λ = (z−1)(z²+z+λ), una raíz se fija en 1; la misma cúbica
# (módulo afinidad) aparece en tres parámetros, uno por cada raíz enviada a 1:
#     λ, λ' = r₃/r₂², λ'' = r₂/r₃²       (r₂, r₃ raíces de z²+z+λ)
# relacionados por z ↦ z/r_j (rotación + homotecia).  La medida esférica es
# invariante por rotaciones pero no por homotecias, así que P_fail^CGS no es una
# función de la cúbica.  Normalizaciones únicas salvo rotación (baricentro 0 ya):
#     :max  max_j |r_j| = 1          :rms  (Σ|r_j|²/3)^{1/2} = 1
# Conjugar por z ↦ Rz: q(w) = p(Rw)/R³ = w³ + a w + b,  a = (λ−1)/R², b = −λ/R³.
#
# Partes:
#  A. Representantes del centro de periodo 2 de Newton: λc, λ̄c y λ_R son la MISMA
#     cúbica.  P_fail en las tres normalizaciones en cada representante.
#  B. Dependencia de la escala: P_fail(s) en el centro con R = s·R_max.
#  C. Newton: máximo 2D de P_fail^max y P_fail^rms en la componente de periodo 2.
#  D. Halley: los 15 centros de periodo 2 forman 3 clases (mód. reetiquetado y
#     conjugación); P_fail en las tres normalizaciones y máximo 2D en la mejor.
#
# Uso: julia --project -t auto scripts/04_cubic_failure/cubic_normalisation.jl
# Salida: docs/experiments/cubic_normalisation/normalisation_results.md

using RiemannBasins, Printf

const RB  = RiemannBasins
const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_normalisation")
mkpath(OUT)

roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])
reps(λ)   = (r = roots3(λ); [complex(λ), r[3] / r[2]^2, r[2] / r[3]^2])
function scale(λ, norm)
    r = roots3(λ)
    norm === :cgs && return 1.0
    norm === :max && return maximum(abs, r)
    norm === :rms && return sqrt(sum(abs2, r) / 3)
    error("norm")
end
# coeficientes (orden ascendente) para w³ + a w + b
newton_ab(a, b) = (ComplexF64[-b, 0, 0, 2], ComplexF64[a, 0, 3, 0])
halley_ab(a, b) = (ComplexF64[-a * b, 0, -6b, -a, 0, 3], ComplexF64[a^2, -3b, 3a, 0, 6, 0])
function coeffs(method, λ, R)
    a = (λ - 1) / R^2; b = -λ / R^3
    method === :newton ? newton_ab(a, b) : halley_ab(a, b)
end
function pfail(method, λ; norm = :cgs, n = 8, s = 1.0)
    num, den = coeffs(method, λ, s * scale(λ, norm))
    get(basin_measure(num, den; subdivision = n, iter = 400, stopping = :certified), 0, 0.0) / (4π)
end
# parámetro malo (en la normalización CGS; ser malo es intrínseco)
crits(method, λ) = method === :newton ? [0.0 + 0im] :
                   [sqrt(complex((λ - 1) / 6)), -sqrt(complex((λ - 1) / 6))]
isbad(method, λ) = any(c -> RB._classify_parameter(coeffs(method, λ, 1.0)..., c, roots3(λ);
                           maxiter = 600, max_period = 30, certify = true)[1] == -1,
                       crits(method, λ))

function max2d(method, λc, h, norm, io, tag)
    xs = range(real(λc) - h, real(λc) + h; length = 11)
    ys = range(imag(λc) + h, imag(λc) - h; length = 11)
    P = fill(-1.0, 11, 11)
    Threads.@threads for j in 1:11
        for i in 1:11
            λ = complex(xs[j], ys[i])
            isbad(method, λ) && (P[i, j] = pfail(method, λ; norm = norm, n = 8))
        end
    end
    k = argmax(P); λ1 = complex(xs[k[2]], ys[k[1]])
    d = h / 10
    xs2 = range(real(λ1) - d, real(λ1) + d; length = 5)
    ys2 = range(imag(λ1) + d, imag(λ1) - d; length = 5)
    P2 = fill(-1.0, 5, 5)
    Threads.@threads for j in 1:5
        for i in 1:5
            λ = complex(xs2[j], ys2[i])
            isbad(method, λ) && (P2[i, j] = pfail(method, λ; norm = norm, n = 9))
        end
    end
    k2 = argmax(P2); λ2 = complex(xs2[k2[2]], ys2[k2[1]])
    pc = pfail(method, λc; norm = norm, n = 9)
    @printf(io, "| %s | %s | %d | %.4f%% en %.5f%+.5fi | %.4f%% en %.6f%+.6fi | %.4f%% |\n",
            tag, norm, count(>=(0), P), 100P[k], real(λ1), imag(λ1),
            100P2[k2], real(λ2), imag(λ2), 100pc)
    @printf("%s %s: máx n=9 %.4f %%\n", tag, norm, 100P2[k2])
end

function main()
    io = IOBuffer()
    println(io, "# Experimento 13 — P_fail con normalización intrínseca (revisión M1)\n")
    println(io, "Generado por `scripts/04_cubic_failure/cubic_normalisation.jl` (", Threads.nthreads(), " hilos).\n")

    # ── A ────────────────────────────────────────────────────────────────────
    λc = 0.31944846 + 1.63317024im
    println(io, "## A. Representantes del centro de periodo 2 de Newton (n = 9)\n")
    println(io, "| representante | módulos de las raíces | CGS | max | rms |\n|---|---|---|---|---|")
    for λ in reps(λc)
        m = sort(abs.(roots3(λ)))
        p = [100pfail(:newton, λ; norm = nm, n = 9) for nm in (:cgs, :max, :rms)]
        @printf(io, "| %.6f %+.6fi | %.4f, %.4f, %.4f | %.4f%% | %.4f%% | %.4f%% |\n",
                real(λ), imag(λ), m..., p...)
    end
    println("A hecho")

    # ── B ────────────────────────────────────────────────────────────────────
    println(io, "\n## B. Dependencia de la escala en el centro de Newton (n = 8)\n")
    println(io, "Conjugación por z ↦ R z con R = s·max|r_j| (s = 1: normalización :max).\n")
    println(io, "| s | P_fail |\n|---|---|")
    for s in (0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0, 8.0)
        @printf(io, "| %.2f | %.4f%% |\n", s, 100pfail(:newton, λc; norm = :max, n = 8, s = s))
    end
    println("B hecho")

    # ── C ────────────────────────────────────────────────────────────────────
    println(io, "\n## C. Newton: máximo 2D en la componente de periodo 2\n")
    println(io, "Malla 11×11 (n = 8, solo malos) y refinamiento 5×5 (n = 9). La componente ",
            "es la misma en las tres copias; se recorre la de λc.\n")
    println(io, "| método | norma | malos | máx n=8 | máx n=9 | centro n=9 |\n|---|---|---|---|---|---|")
    for nm in (:max, :rms)
        max2d(:newton, λc, 0.016, nm, io, "Newton")
    end

    # ── D ────────────────────────────────────────────────────────────────────
    println(io, "\n## D. Halley: clases de centros de periodo 2 (n = 9)\n")
    classes = [("I",   [-1.97924608 + 2.68193501im, -0.76995984 + 0.83836836im, 0.26205393 + 0.02817865im]),
               ("II",  [0.11435098 + 0.73773480im, 0.32084641 + 0.13294339im, 2.00476216 + 3.29496527im]),
               ("III", [0.77818575 + 0.24815986im, 1.49889895 + 0.0im])]
    println(io, "| clase | representante | CGS | max | rms |\n|---|---|---|---|---|")
    for (name, ls) in classes, λ in ls
        p = [100pfail(:halley, λ; norm = nm, n = 9) for nm in (:cgs, :max, :rms)]
        @printf(io, "| %s | %.6f %+.6fi | %.4f%% | %.4f%% | %.4f%% |\n", name, real(λ), imag(λ), p...)
    end
    println("D tabla hecha")
    println(io, "\nMáximo 2D (clase III, copia de λ = 1.4989, la mayor de la clase):\n")
    println(io, "| método | norma | malos | máx n=8 | máx n=9 | centro n=9 |\n|---|---|---|---|---|---|")
    for nm in (:max, :rms)
        max2d(:halley, 1.49889895 + 0.0im, 0.010, nm, io, "Halley III")
    end

    write(joinpath(OUT, "normalisation_results.md"), String(take!(io)))
    println("Resultados en ", OUT)
end

main()
