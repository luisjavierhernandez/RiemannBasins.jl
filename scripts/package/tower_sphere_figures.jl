# scripts/package/tower_sphere_figures.jl
#
# Pictures of certified cubical towers on the Riemann sphere (outreach and
# article 06): one figure per map, three panels with levels 4, 6 and 8.
#   tower_sphere_newton.png    Newton's method on z^3 - 1 (three basins, J through ∞)
#   tower_sphere_mcmullen.png  z^4 + 0.001/z^4 (Cantor set of circles; one colour
#                              per component of K_s, seen from below: the circles
#                              of J lie in the southern hemisphere)
# Output: docs/figures/towers/
# Run from the repository root with any Makie backend installed:
#   julia --project scripts/package/tower_sphere_figures.jl            (uses GLMakie)
#   RB_BACKEND=CairoMakie julia --project scripts/package/tower_sphere_figures.jl

const BACKEND = get(ENV, "RB_BACKEND", "GLMakie")
BACKEND == "CairoMakie" ? (@eval using CairoMakie) : (@eval using GLMakie)
using RiemannBasins

outdir = joinpath(@__DIR__, "..", "..", "docs", "figures", "towers")
mkpath(outdir)
LEVELS = [4, 6, 8]

println("Newton z^3 - 1")
T = cubical_tower(ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0]; levels = maximum(LEVELS))
tower_sphere_portrait(T; levels = LEVELS, show_plot = false,
                      savepath = joinpath(outdir, "tower_sphere_newton.png"))

println("McMullen z^4 + 0.001/z^4")
num = zeros(ComplexF64, 9); num[1] = 0.001; num[9] = 1
den = zeros(ComplexF64, 9); den[5] = 1
T = cubical_tower(num, den; levels = maximum(LEVELS))
tower_sphere_portrait(T; levels = LEVELS, components = true, elevation = -0.3π,
                      show_plot = false,
                      savepath = joinpath(outdir, "tower_sphere_mcmullen.png"))

println("wrote ", normpath(outdir))
