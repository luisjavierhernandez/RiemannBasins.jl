# gen_cubic_failure_figures.jl — figuras del artículo 04 (docs/articles/04_cubic_failure/figures)
#   newton_plane_full.png, newton_plane_zoom.png   planos de parámetros (CGS) con leyenda
#   halley_plane_wide.png                          plano de Halley con los malos engrosados
#   halley_copy_D.png                              copia de periodo 2 de c₋ (zoom)
#   newton_dyn_centre.png, halley_dyn_centre.png   planos dinámicos de la cúbica NORMALIZADA
#                                                  (max|r|=1); fallo en negro; raíces marcadas
# Sin títulos internos y con marcas de ejes en valores redondos.
#
# Uso: julia --project -t auto scripts/04_cubic_failure/gen_cubic_failure_figures.jl

using RiemannBasins, Plots, Printf

const FIG = joinpath(@__DIR__, "..", "..", "docs", "articles", "04_cubic_failure", "figures")
mkpath(FIG)

roots3(λ) = (s = sqrt(complex(1 - 4λ)); [1.0 + 0im, (-1 + s) / 2, (-1 - s) / 2])
mkN(λ) = (ComplexF64[λ, 0, 0, 2], ComplexF64[λ - 1, 0, 3, 0])
function mkH(λ)
    a = λ - 1
    (ComplexF64[a * λ, 0, 6λ, -a, 0, 3], ComplexF64[a^2, 3λ, 3a, 0, 6, 0])
end
cH(λ, s) = s * sqrt(complex((λ - 1) / 6))

# marcas de eje en valores redondos (imagen: píxel 1 = arriba / izquierda)
function nice_ticks!(plt, a, b, c, d, nc, nr; step = nothing, ystep = nothing,
                     xl = "Re", yl = "Im")
    st  = step === nothing ? (b - a) / 4 : step
    sty = ystep === nothing ? st : ystep
    xv = collect(ceil(a / st) * st:st:b + 1e-12)
    yv = collect(ceil(c / sty) * sty:sty:d + 1e-12)
    fx(v) = 1 + (v - a) / (b - a) * (nc - 1)
    fy(v) = 1 + (d - v) / (d - c) * (nr - 1)
    lab(v, s) = s >= 1 ? @sprintf("%.0f", v) : s >= 0.1 ? @sprintf("%.1f", v) :
                s >= 0.01 ? @sprintf("%.2f", v) : @sprintf("%.3f", v)
    plot!(plt; title = "", xticks = (fx.(xv), lab.(xv, st)), yticks = (fy.(yv), lab.(yv, sty)),
          xlabel = xl, ylabel = yl, tickfontsize = 11, guidefontsize = 13)
    plt
end

const COLS = okabe_ito_colors()[2:end]        # colores de parameter_portrait (raíz k)
function root_legend!(plt; extra = true)
    for (k, nm) in enumerate(("r₁ = 1", "r₂ = (−1+√(1−4λ))/2", "r₃ = (−1−√(1−4λ))/2"))
        scatter!(plt, [NaN], [NaN]; color = COLS[k], markershape = :square,
                 markersize = 8, markerstrokewidth = 0, label = nm)
    end
    extra && scatter!(plt, [NaN], [NaN]; color = :black, markershape = :square,
                      markersize = 8, label = "bad")
    plot!(plt; legend = :bottomright, legendfontsize = 10, background_color_legend = RGBA(1, 1, 1, 0.85))
end

function save_plane(d, file; step = nothing, legend = true)
    plt = parameter_portrait(d; show_plot = false, figsize = (900, 900))
    nc, nr = length(d.re), length(d.im)
    nice_ticks!(plt, d.re[1], d.re[end], d.im[end], d.im[1], nc, nr; step = step,
                xl = "Re(λ)", yl = "Im(λ)")
    legend && root_legend!(plt)
    savefig(plt, joinpath(FIG, file)); println("  ", file)
end

# engrosar los parámetros malos (radio r píxeles) para que se vean al imprimir
function dilate_bad(d::ParameterPlaneData, r::Int)
    lab = copy(d.label); nr, nc = size(lab)
    for I in findall(==(-1), d.label), di in -r:r, dj in -r:r
        di^2 + dj^2 <= r^2 || continue
        K = I + CartesianIndex(di, dj)
        checkbounds(Bool, lab, K) && (lab[K] = -1)
    end
    ParameterPlaneData(d.re, d.im, lab, d.iterations, d.period)
end

function save_dyn(num, den, rts, file; win = 1.6, e = 9)
    plt = basin_portrait(num, den; xinterval = (-win, win), yinterval = (-win, win), iter = 400,
                         expprecision = e, stopping = :certified, show_plot = false,
                         figsize = (900, 900))
    n = length(-win:1/2^e:win)
    nice_ticks!(plt, -win, win, -win, win, n, n; step = 0.5, xl = "Re(w)", yl = "Im(w)")
    fx(v) = 1 + (v + win) / (2win) * (n - 1); fy(v) = 1 + (win - v) / (2win) * (n - 1)
    scatter!(plt, fx.(real.(rts)), fy.(imag.(rts)); color = :white, markersize = 7,
             markerstrokecolor = :black, markerstrokewidth = 1.5, label = "roots")
    scatter!(plt, [NaN], [NaN]; color = :black, markershape = :square, markersize = 8,
             label = "no convergence")
    plot!(plt; legend = :bottomright, legendfontsize = 10, background_color_legend = RGBA(1, 1, 1, 0.85))
    savefig(plt, joinpath(FIG, file)); println("  ", file)
end

println("Newton: planos")
d = parameter_plane(mkN, λ -> 0.0 + 0im, roots3; xinterval = (-2.0, 3.0), yinterval = (-2.5, 2.5),
                    expprecision = 8, maxiter = 400)
save_plane(d, "newton_plane_full.png"; step = 1.0)
λc = 0.31944846 + 1.63317024im
d = parameter_plane(mkN, λ -> 0.0 + 0im, roots3; xinterval = (real(λc) - 0.06, real(λc) + 0.06),
                    yinterval = (imag(λc) - 0.06, imag(λc) + 0.06), expprecision = 11, maxiter = 600)
save_plane(d, "newton_plane_zoom.png"; step = 0.03)

println("Halley: planos")
win = ((-3.0, 4.0), (-3.5, 3.5))
dp = parameter_plane(mkH, λ -> cH(λ, 1), roots3; xinterval = win[1], yinterval = win[2],
                     expprecision = 8, maxiter = 400)
dm = parameter_plane(mkH, λ -> cH(λ, -1), roots3; xinterval = win[1], yinterval = win[2],
                     expprecision = 8, maxiter = 400)
lab = copy(dp.label)
for I in eachindex(lab)
    (dp.label[I] == -1 || dm.label[I] == -1) && (lab[I] = -1)
end
dc = ParameterPlaneData(dp.re, dp.im, lab, dp.iterations, dp.period)
save_plane(dilate_bad(dc, 5), "halley_plane_wide.png"; step = 1.0)
d = parameter_plane(mkH, λ -> cH(λ, -1), roots3; xinterval = (1.8, 2.2), yinterval = (3.1, 3.5),
                    expprecision = 9, maxiter = 600)
save_plane(d, "halley_copy_D.png"; step = 0.1)

println("Planos dinámicos (cúbica normalizada, max|r| = 1)")
λR = 0.36110308 + 0.0im                  # representante de Newton con R = 1
save_dyn(mkN(λR)..., roots3(λR), "newton_dyn_centre.png")
λH = 0.77818575 + 0.24815986im           # Halley, clase III, representante con R = 1
save_dyn(mkH(λH)..., roots3(λH), "halley_dyn_centre.png")
println("Figuras en ", FIG)
