# scripts/06_julia_shape/julia_shape_tower_rasters.jl
#
# Article 06: pictures of the certified cubical tower K_s of the McMullen map
# z^4 + 0.001/z^4 in logarithmic coordinates (arg z, log|z|), where the
# Julia set (a Cantor set of circles) appears as horizontal lines.
#
# For each level in LEVELS, every pixel (θ, ρ) is mapped to the point
# z = exp(ρ + iθ) of the sphere and to the cell of level s that contains it;
# the pixel gets the index of the component of K_s that contains the cell
# (components sorted by decreasing size), or 0 if the cell is not in K_s.
#
# Output (RB_OUT, default docs/articles/06_julia_shape/data/):
#   tower_raster_s<s>.u8   width × height bytes, row-major from the top row
#   tower_raster.csv       level, width, height, θ and ρ ranges, components
# Run from the repository root:
#   julia --project -t auto scripts/06_julia_shape/julia_shape_tower_rasters.jl
# then: python3 scripts/06_julia_shape/julia_shape_tower_figure.py

using RiemannBasins
const RB = RiemannBasins

const OUT = get(ENV, "RB_OUT", joinpath(@__DIR__, "..", "..", "docs", "articles",
                                        "06_julia_shape", "data"))
mkpath(OUT)
const LEVELS = (6, 8, 11)
const W, H = 700, 1100                 # pixels in θ and in ρ
const THETA = (0.0, π / 2)             # f(iz) = f(z): a quarter turn is enough
const RHO = (-2.2, 0.35)               # log|z|

num = zeros(ComplexF64, 9); num[1] = 0.001; num[9] = 1
den = zeros(ComplexF64, 9); den[5] = 1

t = @elapsed T = cubical_tower(num, den; levels = maximum(LEVELS),
                               rcap = 0.05)   # certificate of v1.1 (published figure)
println("tower to level $(maximum(LEVELS)) in $(round(t, digits = 1)) s")

# point of the unit sphere → cell of level s (same faces as `_face_point`)
function cell_of(z::ComplexF64, s::Int)
    r2 = abs2(z)
    p = (2real(z) / (1 + r2), 2imag(z) / (1 + r2), (r2 - 1) / (1 + r2))
    a = argmax(abs.(p)); m = abs(p[a])
    face, u, v = if a == 3
        (p[3] > 0 ? 1 : 2, p[1] / m, p[2] / m)
    elseif a == 1
        (p[1] > 0 ? 3 : 4, p[2] / m, p[3] / m)
    else
        (p[2] > 0 ? 5 : 6, p[1] / m, p[3] / m)
    end
    n = 2^s
    i = clamp(floor(Int, (u + 1) / 2 * n), 0, n - 1)
    j = clamp(floor(Int, (v + 1) / 2 * n), 0, n - 1)
    return (Int32(face), Int32(i), Int32(j))
end

B = tower_betti(T)
rows = ["level,width,height,theta_min,theta_max,rho_min,rho_max,ncomp,beta1_raw,beta1_persistent"]
for s in LEVELS
    ℓ = findfirst(==(s), T.levels)
    K = T.cells[ℓ]
    lab, nc = RB._complex_components(K, s)
    sizes = zeros(Int, nc); foreach(l -> sizes[l] += 1, lab)
    rank = invperm(sortperm(sizes; rev = true))      # 1 = largest component
    idx = Dict{RB._CellKey,UInt8}(c => UInt8(min(rank[lab[q]], 255))
                                  for (q, c) in enumerate(K))
    img = zeros(UInt8, W, H)
    Threads.@threads for y in 1:H
        ρ = RHO[2] - (y - 0.5) / H * (RHO[2] - RHO[1])
        for x in 1:W
            θ = THETA[1] + (x - 0.5) / W * (THETA[2] - THETA[1])
            img[x, y] = get(idx, cell_of(exp(complex(ρ, θ)), s), 0x00)
        end
    end
    open(joinpath(OUT, "tower_raster_s$(s).u8"), "w") do io
        write(io, img)                 # column-major W × H = row-major H × W
    end
    p = s - 3
    C = p in T.levels ? tower_component_betti(T; level = s, persist = p) : nothing
    b1p = C === nothing ? -1 : sum(C.beta1_persistent)
    b1 = B.beta1[ℓ]
    push!(rows, "$s,$W,$H,$(THETA[1]),$(THETA[2]),$(RHO[1]),$(RHO[2]),$nc,$b1,$b1p")
    println("s = $s: $nc components, raw beta1 = $b1, persistent beta1 (sum) = $b1p")
end
open(io -> foreach(l -> println(io, l), rows), joinpath(OUT, "tower_raster.csv"), "w")
println("wrote ", normpath(OUT))
