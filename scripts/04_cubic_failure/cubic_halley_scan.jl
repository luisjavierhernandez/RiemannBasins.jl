# cubic_halley_scan.jl — Experimento 10: barrido fino del plano de Halley para no
# perder copias malas.  Las copias de periodo 2 del exp8 tienen área ~2e-4 y a paso
# 1/64 (exp7) aparecen como 0–3 píxeles; aquí paso 1/256 en la mitad superior
# [-3,4]×[0,4.5] (simetría λ ↦ λ̄), ambos críticos.  Agrupa los píxeles malos en
# componentes conexas, calcula su centro (Newton en λ) y P_fail (n = 7) en él.
#
# Uso:  julia --project -t auto scripts/04_cubic_failure/cubic_halley_scan.jl
# Salidas: docs/experiments/cubic_halley/scan_results.md, scan_both.png

using RiemannBasins, Printf

const RB  = RiemannBasins
const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_halley")

function mk(λ)
    a = λ - 1
    (ComplexF64[a * λ, 0, 6λ, -a, 0, 3], ComplexF64[a^2, 3λ, 3a, 0, 6, 0])
end
crit(λ, s) = s * sqrt(complex((λ - 1) / 6))
roots3(λ)  = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])
Hλ(λ, z)   = (nd = mk(λ); evalpoly(z, nd[1]) / evalpoly(z, nd[2]))

function centre(λ0, s, q; maxit = 60)
    g(l) = (c = crit(l, s); z = c; for _ in 1:q; z = Hλ(l, z); end; z - c)
    λ = complex(λ0)
    for _ in 1:maxit
        f = g(λ); h = 1e-7 * (1 + abs(λ)); δ = f / ((g(λ + h) - f) / h)
        λ -= δ
        isfinite(λ) || return λ, false
        abs(δ) < 1e-13 * (1 + abs(λ)) && return λ, true
    end
    λ, false
end
function pfail(λ; n = 7, iter = 400)
    num, den = mk(λ)
    get(basin_measure(num, den; subdivision = n, iter = iter, stopping = :certified), 0, 0.0) / (4π)
end

# componentes conexas (8-vecindad) de una máscara
function components(mask)
    lab = zeros(Int, size(mask)); nc = 0
    for I in CartesianIndices(mask)
        (mask[I] && lab[I] == 0) || continue
        nc += 1; stack = [I]; lab[I] = nc
        while !isempty(stack)
            J = pop!(stack)
            for di in -1:1, dj in -1:1
                K = J + CartesianIndex(di, dj)
                checkbounds(Bool, mask, K) && mask[K] && lab[K] == 0 && (lab[K] = nc; push!(stack, K))
            end
        end
    end
    lab, nc
end

function main()
    xi, yi, e = (-3.0, 4.0), (0.0, 4.5), 8
    t = @elapsed begin
        dp = parameter_plane(mk, λ -> crit(λ, +1), roots3; xinterval = xi, yinterval = yi,
                             expprecision = e, maxiter = 400)
        dm = parameter_plane(mk, λ -> crit(λ, -1), roots3; xinterval = xi, yinterval = yi,
                             expprecision = e, maxiter = 400)
    end
    @printf("barrido: %.1f s\n", t)
    io = IOBuffer()
    println(io, "# Experimento 10 — barrido fino del plano de Halley\n")
    @printf(io, "Ventana [%g,%g]×[%g,%g] (mitad superior), paso 1/%d, %d píxeles por plano, %.0f s.\n\n",
            xi..., yi..., 2^e, length(dp.label), t)
    rows = Tuple{ComplexF64,Int,Int,Int,Float64}[]
    for (s, d) in ((+1, dp), (-1, dm))
        mask = d.label .== -1
        lab, nc = components(mask)
        @printf(io, "c%s: %d píxeles malos, %d componentes, indeterminados %d\n\n",
                s > 0 ? "₊" : "₋", count(mask), nc, count(==(0), d.label))
        for c in 1:nc
            idx = findall(==(c), lab)
            # periodo más frecuente en la componente y píxel de arranque
            qs = [d.period[I] for I in idx]; q = argmax(qq -> count(==(qq), qs), unique(qs))
            I0 = idx[findfirst(I -> d.period[I] == q, idx)]
            λ0 = complex(d.re[I0[2]], d.im[I0[1]])
            λc, ok = q > 0 ? centre(λ0, s, q) : (λ0, false)
            (ok && abs(λc - λ0) < 0.05) || (λc = λ0)
            push!(rows, (λc, s, q, length(idx), NaN))
        end
    end
    sort!(rows; by = r -> -r[4])
    println(io, "## Componentes malas (ordenadas por número de píxeles; P_fail n = 7 en el centro para las 15 mayores)\n")
    println(io, "| λ centro | crítico | periodo | píxeles | área aprox. | P_fail (n=7) |")
    println(io, "|---|---|---|---|---|---|")
    for (k, (λc, s, q, np, _)) in enumerate(rows)
        P = k <= 15 ? 100pfail(λc) : NaN
        @printf(io, "| %.6f %+.6fi | c%s | %d | %d | %.1e | %s |\n", real(λc), imag(λc),
                s > 0 ? "₊" : "₋", q, np, np / 4^e, isnan(P) ? "—" : @sprintf("%.4f%%", P))
    end
    write(joinpath(OUT, "scan_results.md"), String(take!(io)))
    println("Resultados en ", OUT)
end

main()
