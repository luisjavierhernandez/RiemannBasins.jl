# scripts/06_julia_shape/julia_shape_basins.jl
#
# Article 06: basin portraits of the examples of the paper, one per
# topological type of Julia set (Table 1 and Section 7):
#   mcmullen_q4.png        z^4 + 0.001/z^4   Cantor set of circles
#   mcmullen_q4_zoom.png   the same, zoom on the two outer bands of circles
#   cantor_z2_half.png     z^2 + 1/2         Cantor set of points
#   basilica.png           z^2 - 1           connected, infinitely many Fatou
#                                            components (2-cycle)
#   newton_z3.png          Newton on z^3-1   connected, three basins
# Output: docs/articles/06_julia_shape/figures/basins/
# Run from the repository root:
#   julia --project scripts/06_julia_shape/julia_shape_basins.jl

using RiemannBasins

outdir = joinpath(@__DIR__, "..", "..", "docs", "articles", "06_julia_shape",
                  "figures", "basins")
mkpath(outdir)
common = (iter = 300, show_plot = false, expprecision = 10,
          figsize = (1000, 1000))

# z^4 + 0.001/z^4 = (z^8 + 0.001)/z^4
num_mc = zeros(ComplexF64, 9); num_mc[1] = 0.001; num_mc[9] = 1
den_mc = zeros(ComplexF64, 9); den_mc[5] = 1

println("McMullen z^4 + 0.001/z^4")
basin_portrait(num_mc, den_mc; xinterval = (-1.3, 1.3), yinterval = (-1.3, 1.3),
               colorstrategy = "positionplusiteration", common...,
               savepath = joinpath(outdir, "mcmullen_q4.png"))
basin_portrait(num_mc, den_mc; xinterval = (0.66, 1.04), yinterval = (-0.19, 0.19),
               colorstrategy = "positionplusiteration", common...,
               savepath = joinpath(outdir, "mcmullen_q4_zoom.png"))

println("Cantor set z^2 + 1/2")
basin_portrait(ComplexF64[0.5, 0, 1], ComplexF64[1];
               xinterval = (-1.3, 1.3), yinterval = (-1.3, 1.3),
               colorstrategy = "positionplusiteration", common...,
               savepath = joinpath(outdir, "cantor_z2_half.png"))

println("Basilica z^2 - 1 (2-cycle)")
basin_portrait_pcycle(ComplexF64[-1, 0, 1], ComplexF64[1], 2;
                      xinterval = (-1.8, 1.8), yinterval = (-1.8, 1.8),
                      colorstrategy = "positionplusiteration", common...,
                      savepath = joinpath(outdir, "basilica.png"))

println("Newton z^3 - 1")
basin_portrait(ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0];
               xinterval = (-1.5, 1.5), yinterval = (-1.5, 1.5),
               colorstrategy = "positionplusiteration", common...,
               savepath = joinpath(outdir, "newton_z3.png"))

println("wrote ", normpath(outdir))
