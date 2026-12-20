# cubic_halley_copies.jl — Experimento 8: copias malas de Halley y P_fail en sus centros
#     H_λ = Halley para p_λ(z) = (z − 1)(z² + z + λ); críticos libres c± = ±√((λ−1)/6).
# El exp7 (resolución 1/128, 1/64) muestra el conjunto malo solo como píxeles sueltos:
#   (R) cadena sobre el eje real λ ∈ (1, 2.6);  (D) λ ≈ 2.0 ± 3.31i;  (E) λ ≈ 2.94 ± 1.24i.
# Aquí: (1) planos finos en esas ventanas (mitad superior; simetría λ ↦ λ̄),
#       (2) centros de las copias resolviendo H_λ^q(c(λ)) = c(λ) por Newton en λ
#           a partir de cada píxel malo, (3) P_fail en los centros.
#
# Uso: julia --project -t auto scripts/04_cubic_failure/cubic_halley_copies.jl
# Salidas en docs/experiments/cubic_halley/: copies_*.png, copies_results.md

using RiemannBasins, Printf

const RB  = RiemannBasins
const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_halley")
mkpath(OUT)

function mk(λ)
    a = λ - 1
    (ComplexF64[a * λ, 0, 6λ, -a, 0, 3], ComplexF64[a^2, 3λ, 3a, 0, 6, 0])
end
crit(λ, s) = s * sqrt(complex((λ - 1) / 6))
roots3(λ)  = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])

function Hλ(λ, z)
    num, den = mk(λ)
    evalpoly(z, num) / evalpoly(z, den)
end

# Centro: cero de g(λ) = H_λ^q(c_s(λ)) − c_s(λ)
function centre(λ0, s, q; maxit = 60)
    g(l) = (c = crit(l, s); z = c; for _ in 1:q; z = Hλ(l, z); end; z - c)
    λ = complex(λ0)
    for _ in 1:maxit
        f = g(λ); h = 1e-7 * (1 + abs(λ))
        df = (g(λ + h) - f) / h
        δ = f / df
        λ -= δ
        isfinite(λ) || return λ, false
        abs(δ) < 1e-13 * (1 + abs(λ)) && return λ, true
    end
    return λ, false
end

function pfail(λ; n = 6, iter = 400)
    num, den = mk(λ)
    a = basin_measure(num, den; subdivision = n, iter = iter, stopping = :certified)
    get(a, 0, 0.0) / (4π)
end

# (nombre, xinterval, yinterval, expprecision)
windows = [
    ("R_real", (1.0, 2.6), (-0.06, 0.06), 9),
    ("D",      (1.8, 2.2), (3.10, 3.50),  9),
    ("E",      (2.8, 3.1), (1.05, 1.45),  9),
]

io = IOBuffer()
println(io, "# Experimento 8 — copias malas de Halley y P_fail en sus centros\n")
println(io, "Generado por `scripts/04_cubic_failure/cubic_halley_copies.jl` (", Threads.nthreads(), " hilos).\n")

cands = Tuple{ComplexF64,Int,Int,String}[]     # (λ píxel, signo, periodo, ventana)
for (name, xi, yi, e) in windows
    t = @elapsed begin
        dp = parameter_plane(mk, λ -> crit(λ, +1), roots3; xinterval = xi, yinterval = yi,
                             expprecision = e, maxiter = 600)
        dm = parameter_plane(mk, λ -> crit(λ, -1), roots3; xinterval = xi, yinterval = yi,
                             expprecision = e, maxiter = 600)
    end
    for (tag, d) in (("cplus", dp), ("cminus", dm))
        parameter_portrait(d; show_plot = false, savepath = joinpath(OUT, "copies_$(name)_$(tag).png"),
                           title = "Halley, window $(name), $(tag)")
    end
    @printf("%s: %.1f s\n", name, t)
    @printf(io, "## Ventana %s: [%g,%g]×[%g,%g], paso 1/%d\n\n", name, xi..., yi..., 2^e)
    for (s, d) in ((+1, dp), (-1, dm))
        idx = findall(==(-1), d.label)
        ba = bad_parameter_area(d)
        @printf(io, "- c%s: %d píxeles malos, área %.3e, indeterminados %d\n",
                s > 0 ? "₊" : "₋", length(idx), ba.area, count(==(0), d.label))
        for I in idx
            push!(cands, (complex(d.re[I[2]], d.im[I[1]]), s, d.period[I], name))
        end
    end
    println(io)
end

# ── Centros ──────────────────────────────────────────────────────────────────
centres = Tuple{ComplexF64,Int,Int,String,Int}[]   # (λc, signo, q, ventana, nº píxeles)
for (λ0, s, q, name) in cands
    q > 0 || continue
    λc, ok = centre(λ0, s, q)
    ok || continue
    abs(λc - λ0) < 0.05 || continue                 # que no salte a otra copia lejana
    k = findfirst(c -> abs(c[1] - λc) < 1e-7 && c[2] == s, centres)
    if k === nothing
        push!(centres, (λc, s, q, name, 1))
    else
        c = centres[k]; centres[k] = (c[1], c[2], c[3], c[4], c[5] + 1)
    end
end
sort!(centres; by = c -> -c[5])

println(io, "## Centros de las copias (Newton en λ sobre H_λ^q(c) = c)\n")
println(io, "Periodo verificado reclasificando en el centro. P_fail con n = 6 (pesos exactos, parada certificada).\n")
println(io, "| ventana | λ centro | crítico | periodo | píxeles que convergen | P_fail (n=6) |")
println(io, "|---|---|---|---|---|---|")
res = Tuple{ComplexF64,Float64}[]
for (λc, s, q, name, np) in centres
    lab, _, qv = RB._classify_parameter(mk(λc)..., crit(λc, s), roots3(λc);
                                        maxiter = 600, max_period = 30, certify = true)
    P = pfail(λc)
    push!(res, (λc, P))
    @printf(io, "| %s | %.8f %+.8fi | c%s | %d (clasif. %d, lab %d) | %d | %.4f%% |\n",
            name, real(λc), imag(λc), s > 0 ? "₊" : "₋", q, qv, lab, np, 100P)
end

if !isempty(res)
    k = argmax(last.(res)); λb = res[k][1]
    @printf(io, "\n## Convergencia en el centro con mayor P_fail (λ = %.8f %+.8fi)\n\n", real(λb), imag(λb))
    println(io, "| n | P_fail |"); println(io, "|---|---|")
    for n in 5:8
        @printf(io, "| %d | %.4f%% |\n", n, 100pfail(λb; n = n))
        @printf("n = %d hecho\n", n)
    end
    num, den = mk(λb)
    basin_portrait(num, den; xinterval = (-2.0, 2.0), yinterval = (-2.0, 2.0), iter = 400,
                   show_plot = false, expprecision = 9,
                   savepath = joinpath(OUT, "copies_dyn_best_centre.png"))
end

write(joinpath(OUT, "copies_results.md"), String(take!(io)))
println("Resultados en ", OUT)
