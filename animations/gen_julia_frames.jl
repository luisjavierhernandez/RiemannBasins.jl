"""
gen_julia_frames.jl
===================
Genera 60 imágenes PNG del conjunto de Julia para f_c(z) = z²+c
a lo largo del recorrido por el conjunto de Mandelbrot,
usando procesos en paralelo (Distributed + pmap).

Uso (desde la carpeta raíz del repositorio):
    julia --project=animations -p 10 animations/gen_julia_frames.jl [--outdir=ruta]
Por defecto los PNG van a \$RB_MEDIA_DIR/julia_frames/ si la variable está
definida y, si no, a animations/julia_frames/.

Los PNG se guardan en OUT_DIR con nombres julia_000.png … julia_059.png.
El recorrido es idéntico al de mandelbrot_journey.py:
  cada waypoint tiene un tiempo de pausa (stay) y un tránsito al siguiente.
"""

using Distributed
using Printf

# ─── Waypoints: (c, stay_s, transit_s)  ──────────────────────────────────────
# Mismos valores que mandelbrot_journey.py
# Retorno: baja por la derecha de la cardioide hasta la cúspide c=1/4,
#          luego eje real hasta el origen.
const WP = [
    (0.0+0.0im,         3.5, 2.5),   # centro cardioide  p=1
    (-1.0+0.0im,        4.5, 2.0),   # burbuja           p=2
    (-1.311+0.0im,      3.5, 2.5),   # p=4
    (-1.755+0.0im,      4.5, 3.0),   # avión             p=3
    (-0.504+0.563im,    4.0, 2.0),   # p=5
    (-0.1226+0.7449im,  4.5, 2.5),   # conejo            p=3
    (0.25+0.5im,        0.0, 2.0),   # frontera der. θ=π/2  (sup. derecha cardioide)
    (0.37+0.2im,        0.0, 2.0),   # frontera der. θ=π/3  (flanco derecho)
    (0.25+0.0im,        0.5, 2.5),   # cúspide parabólica   c=1/4
    (0.0+0.0im,         3.0, 0.0),   # vuelta            p=1
]

# Construir segmentos igual que Python
struct Seg
    t0::Float64; t1::Float64
    c0::ComplexF64; c1::ComplexF64
end

function build_segments()
    segs = Seg[]
    t = 0.0
    for i in 1:length(WP)
        c, stay, trans = WP[i]
        push!(segs, Seg(t, t+stay, c, c))
        t += stay
        if trans > 0 && i < length(WP)
            c_next = WP[i+1][1]
            push!(segs, Seg(t, t+trans, c, c_next))
            t += trans
        end
    end
    return segs, t
end

const SEGS, T_TOTAL = build_segments()
const N_JULIA  = 60
const JULIA_HALF = 1.6

function c_path(t::Float64)
    t = clamp(t, 0.0, T_TOTAL)
    for s in SEGS
        if t <= s.t1 || s === SEGS[end]
            α = s.t1 > s.t0 ? (t - s.t0) / (s.t1 - s.t0) : 1.0
            α = clamp(α, 0.0, 1.0)
            return s.c0 + α * (s.c1 - s.c0)
        end
    end
    return SEGS[end].c1
end

# ─── Directorio de salida ─────────────────────────────────────────────────────
OUT_DIR = length(ARGS) > 0 && startswith(ARGS[1], "--outdir=") ?
          ARGS[1][length("--outdir=")+1:end] :
          joinpath(get(ENV, "RB_MEDIA_DIR", @__DIR__), "julia_frames")

mkpath(OUT_DIR)
nw = nworkers()
println("Recorrido total: $(round(T_TOTAL, digits=1))s")
println("Generando $(N_JULIA) Julia sets con $(nw) worker(s)...")
println("Salida: $(OUT_DIR)\n")

# Precalcular los c del recorrido
tasks = [(idx,
          c_path(T_TOTAL * idx / (N_JULIA - 1)),
          OUT_DIR)
         for idx in 0:(N_JULIA-1)]

# ─── Función de cada worker ───────────────────────────────────────────────────
@everywhere begin
    using RiemannBasins

    function generate_one(idx::Int, c::ComplexF64, out_dir::String, julia_half::Float64)
        num = ComplexF64[c, 0, 1]
        den = ComplexF64[1, 0, 0]
        fname    = "julia_" * lpad(idx, 3, '0') * ".png"
        out_path = joinpath(out_dir, fname)

        basin_portrait(num, den;
            xinterval     = (-julia_half, julia_half),
            yinterval     = (-julia_half, julia_half),
            iter          = 200,
            figsize       = (600, 600),
            colorstrategy = "positionplusiteration",
            show_plot     = false,
            savepath      = out_path)

        return (idx, real(c), imag(c), out_path)
    end
end

# ─── Lanzar en paralelo ───────────────────────────────────────────────────────
t0 = time()

results = pmap(tasks) do (idx, c, out_dir)
    generate_one(idx, c, out_dir, JULIA_HALF)
end

elapsed = time() - t0

# ─── Informe ──────────────────────────────────────────────────────────────────
sort!(results, by = r -> r[1])
for (idx, re, im, path) in results
    @printf("  [%02d/%02d]  c = %+.4f %+.4fi  →  %s\n",
            idx+1, N_JULIA, re, im, basename(path))
end

println("\n✓ $(N_JULIA) PNG en $(OUT_DIR)  ($(round(elapsed, digits=1))s con $(nw) worker(s))")
