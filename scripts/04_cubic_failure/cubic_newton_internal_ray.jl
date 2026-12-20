# cubic_newton_internal_ray.jl — Experimento 6: P_fail en la coordenada del
# multiplicador de la componente hiperbólica de periodo 2 (copia mayor).
#
# Para ρ ∈ 𝔻 se resuelve λ(ρ): N_λ tiene un 2-ciclo {z, N_λ(z)} con
# multiplicador (N_λ²)'(z) = ρ  (ρ = 0: centro, ρ = 1: cúspide).  Sistema en
# (z, λ) resuelto por Newton con continuación desde el centro.
#   1. Rayo interno de ángulo 0: ρ ∈ [0, 0.95] real.
#   2. Circunferencia |ρ| = ρ* (máximo del rayo), arg ρ ∈ [−180°, 180°).
#   3. Refinamiento con n = 9 alrededor del máximo del rayo.
#
# Uso:  julia --project -t auto scripts/04_cubic_failure/cubic_newton_internal_ray.jl
# Salidas: docs/experiments/cubic_newton/ray_results.md, ray_profile.png, ray_circle.png

using RiemannBasins, Printf, Plots

const OUT = joinpath(@__DIR__, "..", "..", "docs", "experiments", "cubic_newton")
mk(λ) = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
N(z, λ)  = (2z^3 + λ) / (3z^2 + λ - 1)
dN(z, λ) = 6z * (z^3 + (λ - 1) * z - λ) / (3z^2 + λ - 1)^2

function pfail(λ; n = 8, iter = 400)
    num, den = mk(λ)
    a = basin_measure(num, den; subdivision = n, iter = iter, stopping = :certified)
    return get(a, 0, 0.0) / (4π)
end

# Resuelve N²(z) = z, (N²)'(z) = ρ en (z, λ) partiendo de v0 = [z0, λ0]
function solve_rho(ρ, v0; maxit = 50)
    F(v) = (w = N(v[1], v[2]); [N(w, v[2]) - v[1], dN(v[1], v[2]) * dN(w, v[2]) - ρ])
    v = ComplexF64.(v0)
    for _ in 1:maxit
        f = F(v)
        maximum(abs, f) < 1e-13 && break
        J = zeros(ComplexF64, 2, 2); h = 1e-7
        for k in 1:2
            e = zeros(ComplexF64, 2); e[k] = h
            J[:, k] = (F(v + e) - f) / h
        end
        det = J[1,1] * J[2,2] - J[1,2] * J[2,1]          # 2×2 explícito
        v -= [J[2,2] * f[1] - J[1,2] * f[2], -J[2,1] * f[1] + J[1,1] * f[2]] ./ det
    end
    return v
end

function main()
    io = IOBuffer()
    println(io, "# Experimento 6 — P_fail en la coordenada del multiplicador (copia de periodo 2)\n")
    λc = 0.31944846 + 1.63317024im
    v  = [0.0 + 0im, λc]                         # centro: 0 está en el 2-ciclo

    # 1. Rayo interno de ángulo 0
    ρs = collect(0.0:0.025:0.95)
    sols = Vector{Vector{ComplexF64}}(undef, length(ρs))
    for (k, ρ) in enumerate(ρs)               # continuación (secuencial)
        v = solve_rho(ρ, v); sols[k] = copy(v)
    end
    vcusp = solve_rho(1.0, sols[end])
    P8 = zeros(length(ρs))
    Threads.@threads for k in eachindex(ρs)
        P8[k] = pfail(sols[k][2]; n = 8)
    end
    kmax = argmax(P8)
    println(io, "## 1. Rayo interno de ángulo 0 (n = 8)\n")
    @printf(io, "Cúspide (ρ = 1): λ = %.6f%+.6fi.\n\n", real(vcusp[2]), imag(vcusp[2]))
    println(io, "| ρ | λ(ρ) | P_fail |")
    println(io, "|---|---|---|")
    for k in eachindex(ρs)
        λ = sols[k][2]
        @printf(io, "| %.3f | %.6f%+.6fi | %.4f %% |\n", ρs[k], real(λ), imag(λ), 100P8[k])
    end
    plt = plot(ρs, 100 .* P8; marker = :circle, xlabel = "ρ (multiplier of the extraneous 2-cycle)",
               ylabel = "P_fail (%)", label = "n = 8", size = (900, 500),
               title = "Newton failure probability along the internal ray of angle 0")
    println("1. rayo hecho; máximo n=8 en ρ = ", ρs[kmax])

    # 3. Refinamiento n = 9 alrededor del máximo del rayo
    ρf = collect(max(0.0, ρs[kmax] - 0.1):0.01:min(0.95, ρs[kmax] + 0.1))
    vf = sols[max(1, kmax - 4)]
    solf = Vector{Vector{ComplexF64}}(undef, length(ρf))
    for (k, ρ) in enumerate(ρf)
        vf = solve_rho(ρ, vf); solf[k] = copy(vf)
    end
    P9 = zeros(length(ρf))
    Threads.@threads for k in eachindex(ρf)
        P9[k] = pfail(solf[k][2]; n = 9)
    end
    k9 = argmax(P9); ρstar = ρf[k9]; λstar = solf[k9][2]
    plot!(plt, ρf, 100 .* P9; marker = :square, label = "n = 9")
    savefig(plt, joinpath(OUT, "ray_profile.png"))
    println(io, "\n## 3. Refinamiento en el rayo (n = 9, paso 0.01)\n")
    println(io, "| ρ | P_fail |")
    println(io, "|---|---|")
    for k in eachindex(ρf)
        @printf(io, "| %.3f | %.4f %% |\n", ρf[k], 100P9[k])
    end
    @printf(io, "\nMáximo en el rayo: **ρ* ≈ %.2f**, λ* ≈ %.6f%+.6fi, **P_fail ≈ %.4f %%** (n = 9).\n",
            ρstar, real(λstar), imag(λstar), 100P9[k9])
    println("3. refinamiento hecho; ρ* = ", ρstar)

    # 2. Circunferencia |ρ| = ρ*
    θs = collect(-180.0:5.0:175.0)
    solc = Dict{Float64,Vector{ComplexF64}}()
    for dir in (1, -1)                          # continuación desde θ = 0 en ambos sentidos
        vv = solf[k9]
        θ = 0.0
        while abs(θ) <= 180.0
            vv = solve_rho(ρstar * cis(deg2rad(θ)), vv)
            θ in θs && (solc[θ] = copy(vv))
            θ += 5.0 * dir
        end
    end
    Pc = zeros(length(θs))
    Threads.@threads for k in eachindex(θs)
        Pc[k] = pfail(solc[θs[k]][2]; n = 8)
    end
    println(io, "\n## 2. Circunferencia |ρ| = ρ* (n = 8, paso 5°)\n")
    println(io, "| arg ρ (°) | λ | P_fail |")
    println(io, "|---|---|---|")
    for k in eachindex(θs)
        λ = solc[θs[k]][2]
        @printf(io, "| %.0f | %.6f%+.6fi | %.4f %% |\n", θs[k], real(λ), imag(λ), 100Pc[k])
    end
    kc = argmax(Pc)
    @printf(io, "\nMáximo sobre la circunferencia en arg ρ = %.0f°.\n", θs[kc])
    pc = plot(θs, 100 .* Pc; marker = :circle, xlabel = "arg ρ (degrees)", ylabel = "P_fail (%)",
              label = "|ρ| = $(ρstar), n = 8", size = (900, 500),
              title = "P_fail on the circle |ρ| = ρ* of the period-2 component")
    savefig(pc, joinpath(OUT, "ray_circle.png"))
    println("2. circunferencia hecha; máximo en arg = ", θs[kc])

    write(joinpath(OUT, "ray_results.md"), String(take!(io)))
    println("Resultados en ", OUT)
end

main()
