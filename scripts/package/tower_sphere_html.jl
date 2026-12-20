# Interactive, rotatable pictures of certified cubical towers on the sphere,
# as self-contained HTML pages for talks (three.js embedded: no internet needed).
#
#   julia --project -t auto scripts/package/tower_sphere_html.jl
#
# three.js r128 is embedded from the folder in RB_THREE (default
# docs/figures/towers/three_r128), which must hold three.min.js and
# OrbitControls.js; get them once with
#   cd /tmp && npm pack three@0.128.0 && tar xzf three-0.128.0.tgz
#   mkdir -p <repo>/docs/figures/towers/three_r128
#   cp package/build/three.min.js package/examples/js/controls/OrbitControls.js <repo>/docs/figures/towers/three_r128/
# If the folder is missing, the pages load three.js from unpkg.com instead.
using RiemannBasins

const ROOT  = dirname(dirname(@__DIR__))
const OUT   = get(ENV, "RB_OUT", joinpath(ROOT, "docs", "figures", "towers"))
const THREE = get(ENV, "RB_THREE", joinpath(ROOT, "docs", "figures", "towers", "three_r128"))
const LANG  = Symbol(get(ENV, "RB_LANG", "es"))
mkpath(OUT)
three = isfile(joinpath(THREE, "three.min.js")) ? THREE : nothing
three === nothing && @warn "three.js not found in $THREE: the pages will need internet"

T = cubical_tower(ComplexF64[1, 0, 0, 2], ComplexF64[0, 0, 3, 0]; levels = 9)
p = tower_sphere_html(T; levels = 4:9, path = joinpath(OUT, "tower_sphere_newton.html"),
        title = "Newton z³ − 1", lang = LANG, three_dir = three)
println(p, "  ", round(filesize(p) / 1e6, digits = 1), " MB")

num = zeros(ComplexF64, 9); num[1] = 0.001; num[9] = 1
den = zeros(ComplexF64, 9); den[5] = 1
T = cubical_tower(num, den; levels = 10)
p = tower_sphere_html(T; levels = 5:10, path = joinpath(OUT, "tower_sphere_mcmullen.html"),
        title = "McMullen z⁴ + 0.001/z⁴", lang = LANG, three_dir = three)
println(p, "  ", round(filesize(p) / 1e6, digits = 1), " MB")
