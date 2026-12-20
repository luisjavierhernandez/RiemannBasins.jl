"""
gen_newton_video.jl
===================
«Un viaje musical por el plano de parámetros del método de Newton».

Recorre el plano de parámetros CGS de Newton para cúbicas,
p_λ(z) = (z − 1)(z² + z + λ), deteniéndose en los sitios estudiados en el
artículo 04 ("How often do Newton's and Halley's methods fail on a cubic?"):
la copia de periodo 2 (z³ − 2z + 2), el máximo de la probabilidad de fallo,
satélites, el representante real λ_R, una copia de periodo 3 y la cúbica
casi degenerada λ ≈ 1/4.

Panel izquierdo: plano de parámetros (color = raíz a la que converge el
punto crítico libre z = 0; negro = parámetro malo), con una cámara que hace
zoom en las copias.  Panel derecho: plano dinámico de la cúbica normalizada
(baricentro 0, raíz mayor de módulo 1): cuencas de las tres raíces, en negro
los puntos iniciales desde los que Newton falla.  P_fallo = área esférica
de la región negra / 4π, calculada con RiemannBasins.jl.

Paquetes: entorno de animations/ (una vez, desde la raíz del repositorio):
    julia animations/setup_env.jl
Herramientas: fluidsynth (brew install fluid-synth), ffmpeg (brew install ffmpeg).

Uso (desde la raíz del repositorio):
    julia --project=animations -t auto animations/gen_newton_video.jl [--preview]

    --preview  solo diapositivas e imágenes fijas de cada parada (sin vídeo).

Salida (disco externo):
    \$RB_MEDIA_DIR/newton_journey/   con RB_MEDIA_DIR por defecto
    /Volumes/Fotos/RiemannBasins_media
      newton_journey.mp4        vídeo final
      stills/parada_XX.png      fotograma de cada parada
      stills/slide_X.png        diapositivas
"""

using RiemannBasins
using Luxor
using Images, FileIO, ImageIO
using Colors
using Statistics
using Printf

const RB = RiemannBasins

# ══════════════════════════════════════════════════════════════════════════════
# 1. CONFIGURACIÓN
# ══════════════════════════════════════════════════════════════════════════════

const PREVIEW_ONLY = "--preview" in ARGS

const FPS         = 15
const WIDTH       = 1280
const HEIGHT      = 720
const BPM         = 50
const BEAT_S      = 60.0 / BPM
const SAMPLE_RATE = 44100

# Todo lo pesado va al disco externo.  Si no está montado, paramos en vez de
# llenar el disco interno sin avisar.
const MEDIA_ROOT = get(ENV, "RB_MEDIA_DIR", "/Volumes/Fotos/RiemannBasins_media")
isdir(MEDIA_ROOT) || error("No encuentro $MEDIA_ROOT. ¿Está conectado el disco Fotos? " *
                           "(o define RB_MEDIA_DIR con otra carpeta)")
const MEDIA_DIR  = mkpath(joinpath(MEDIA_ROOT, "newton_journey"))
const STILLS_DIR = mkpath(joinpath(MEDIA_DIR, "stills"))
const TMP_DIR    = mktempdir(mkpath(joinpath(MEDIA_DIR, "tmp")))   # se borra al salir
const TMP_WAV    = joinpath(TMP_DIR, "nj_music.wav")
const TMP_MID    = joinpath(TMP_DIR, "nj_music.mid")
const TMP_VID    = joinpath(TMP_DIR, "nj_silent.mp4")
const OUT_VID    = joinpath(MEDIA_DIR, "newton_journey.mp4")
# PNG transitorios de cada fotograma: en el disco interno (rápido, se borran)
const FRAME_TMP  = mktempdir()

function find_bin(name::String)
    w = Sys.which(name)
    !isnothing(w) && return w
    conda_prefix = get(ENV, "CONDA_PREFIX", "")
    for d in filter(!isempty, [joinpath(conda_prefix, "bin"), "/opt/homebrew/bin",
                               "/usr/local/bin", "/usr/bin", "/opt/local/bin"])
        p = joinpath(d, name)
        isfile(p) && return p
    end
    return name
end
const FLUIDSYNTH = find_bin("fluidsynth")
const FFMPEG_BIN = find_bin("ffmpeg")

function find_soundfont()
    cp_ = get(ENV, "CONDA_PREFIX", "")
    for c in ["/opt/homebrew/share/soundfonts/FluidR3_GM.sf2",
              "/opt/homebrew/share/soundfonts/TimGM6mb.sf2",
              "/opt/homebrew/share/sounds/sf2/FluidR3_GM.sf2",
              "/opt/homebrew/share/sounds/sf2/TimGM6mb.sf2",
              "/usr/local/share/soundfonts/FluidR3_GM.sf2",
              "/usr/local/share/soundfonts/TimGM6mb.sf2",
              "/usr/local/share/sounds/sf2/FluidR3_GM.sf2",
              "/usr/local/share/sounds/sf2/TimGM6mb.sf2",
              "/usr/share/sounds/sf2/TimGM6mb.sf2",
              "/usr/share/sounds/sf2/FluidR3_GM.sf2",
              joinpath(cp_, "share", "sounds", "sf2", "FluidR3_GM.sf2"),
              joinpath(cp_, "share", "soundfonts", "FluidR3_GM.sf2"),
              joinpath(homedir(), "FluidR3_GM.sf2")]
        isfile(c) && return c
    end
    return ""
end
const SOUNDFONT = find_soundfont()

# Formato numérico en castellano (coma decimal)
fmtc(x, d) = replace(Printf.format(Printf.Format("%.$(d)f"), x), "." => ",")
function fmt_lambda(λ)
    s = imag(λ) >= 0 ? "+" : "−"
    "λ = " * fmtc(real(λ), 4) * " " * s * " " * fmtc(abs(imag(λ)), 4) * " i"
end

# ══════════════════════════════════════════════════════════════════════════════
# 2. EL RECORRIDO (paradas y cámara)
# ══════════════════════════════════════════════════════════════════════════════

const λc   = 0.31944846 + 1.63317024im     # centro de periodo 2 (z³ − 2z + 2)
const λmax = 0.327448 + 1.629970im         # máximo 2D de P_fallo (art. 04, §5)
const λR   = 0.36110308 + 0.0im            # representante real del mismo centro
const COPY_C = 0.312 + 1.643im             # centro de la vista de la copia de λ_c
const OVERVIEW_C, OVERVIEW_HW = 0.62 + 0.90im, 1.40   # vista general del panel

# (λ, etiqueta, pausa_s, tránsito_s, centro de cámara, semiancho de cámara)
# La cámara del panel izquierdo muestra [Re c ± hw] × [Im c ± hw·PH/PW].
const WAYPOINTS = [
    (1.0 + 0.0im,       "λ = 1:  z³ − 1",                    4.0, 4.5, OVERVIEW_C, OVERVIEW_HW),
    (λc,                "centro de periodo 2:  z³ − 2z + 2", 6.0, 2.0, COPY_C,     0.09),
    (λmax,              "máximo del fallo",                  5.0, 1.5, COPY_C,     0.09),
    (0.28125 + 1.64844im, "satélite de periodo 4",           2.5, 1.5, COPY_C,     0.09),
    (0.30469 + 1.66406im, "borde de la componente: |μ| ≈ 0,97", 3.0, 4.0, COPY_C,  0.09),
    (λR,                "la misma cúbica, otra escala",      5.0, 4.0, λR,         0.012),
    (1.01562 + 0.95312im, "copia de periodo 3",              3.5, 4.0, 1.02 + 0.96im, 0.07),
    (0.26 + 0.0im,      "cerca de λ = 1/4:  raíz doble",     4.0, 0.0, OVERVIEW_C, OVERVIEW_HW),
]
const N_WP = length(WAYPOINTS)

struct Seg
    t0::Float64; t1::Float64
    λ0::ComplexF64; λ1::ComplexF64
    c0::ComplexF64; c1::ComplexF64
    hw0::Float64; hw1::Float64
    label::String; phase::Symbol; wp::Int
end

function build_segments()
    segs = Seg[]; t = 0.0
    for i in 1:N_WP
        λ, lbl, stay, trans, cc, hw = WAYPOINTS[i]
        push!(segs, Seg(t, t + stay, λ, λ, cc, cc, hw, hw, lbl, :stay, i)); t += stay
        if trans > 0 && i < N_WP
            λn, _, _, _, ccn, hwn = WAYPOINTS[i + 1]
            push!(segs, Seg(t, t + trans, λ, λn, cc, ccn, hw, hwn, "", :transit, i)); t += trans
        end
    end
    return segs, t
end
const SEGS, ANIM_DUR = build_segments()

smoothstep(a) = a * a * (3 - 2a)

# Estado en el instante t de la animación: λ, centro y semiancho de cámara,
# etiqueta, fase y parada.  En los tránsitos la cámara se aleja y vuelve a
# acercarse (interpolación cuadrática del logaritmo del semiancho) cuando el
# salto es mayor que la ventana.
function state_at(t::Float64)
    t = clamp(t, 0.0, ANIM_DUR)
    for s in SEGS
        if t <= s.t1 || s === SEGS[end]
            dt = s.t1 - s.t0
            a  = dt > 1e-12 ? clamp((t - s.t0) / dt, 0.0, 1.0) : 1.0
            u  = smoothstep(a)
            λ  = s.λ0 + u * (s.λ1 - s.λ0)
            cc = s.c0 + u * (s.c1 - s.c0)
            L0, L1 = log(s.hw0), log(s.hw1)
            Lpk = log(max(s.hw0, s.hw1, 0.7 * abs(s.c1 - s.c0)))
            if Lpk > max(L0, L1) + 0.01
                Lm = 2Lpk - (L0 + L1) / 2
                L  = (1 - u)^2 * L0 + 2u * (1 - u) * Lm + u^2 * L1
            else
                L = L0 + u * (L1 - L0)
            end
            return λ, cc, exp(L), s.label, s.phase, s.wp
        end
    end
    s = SEGS[end]
    return s.λ1, s.c1, s.hw1, s.label, :stay, s.wp
end

const INTRO_DUR    = 17.0
const OUTRO_DUR    = 6.0
const TOTAL_DUR    = INTRO_DUR + ANIM_DUR + OUTRO_DUR
const TOTAL_FRAMES = round(Int, TOTAL_DUR * FPS)
const INTRO_FRAMES = round(Int, INTRO_DUR * FPS)
const ANIM_FRAMES  = round(Int, ANIM_DUR * FPS)

const N_PATH = 600
const PATH_T = collect(LinRange(0, ANIM_DUR, N_PATH))
const PATH_λ = [state_at(t)[1] for t in PATH_T]

@printf("Duración: intro %.0f s, recorrido %.1f s, cierre %.0f s, total %.1f s (%d fotogramas)\n",
        INTRO_DUR, ANIM_DUR, OUTRO_DUR, TOTAL_DUR, TOTAL_FRAMES)
@printf("Hilos: %d\n", Threads.nthreads())

# ══════════════════════════════════════════════════════════════════════════════
# 3. DINÁMICA DE NEWTON PARA p_λ
# ══════════════════════════════════════════════════════════════════════════════

# Raíces con etiqueta estable: 1 (la raíz fija), A y B.  A es la de mayor
# parte imaginaria (si son reales, la de mayor parte real).  El corte de esta
# elección es el eje real λ < 1/4, que el recorrido no cruza.
function roots_lab(λ)
    s  = sqrt(complex(1 - 4λ))
    r2 = (-1 + s) / 2; r3 = (-1 - s) / 2
    if abs(imag(r2) - imag(r3)) > 1e-12
        rA, rB = imag(r2) > imag(r3) ? (r2, r3) : (r3, r2)
    else
        rA, rB = real(r2) > real(r3) ? (r2, r3) : (r3, r2)
    end
    return (1.0 + 0.0im, rA, rB)
end

newton_cgs(z, λ) = (2z^3 + λ) / (3z^2 + λ - 1)

# Colores de las raíces (Okabe–Ito: naranja, azul cielo, verde azulado)
const ROOT_RGB = ((0.90, 0.62, 0.00), (0.34, 0.71, 0.91), (0.00, 0.62, 0.45))
const ROOT_NAME = ("naranja", "azul", "verde")
shade(n) = 0.30 + 0.70 * exp(-n / 18)

function colour_of(k, n)
    k == 0 && return RGB{N0f8}(0, 0, 0)
    f = shade(n); r, g, b = ROOT_RGB[k]
    RGB{N0f8}(r * f, g * f, b * f)
end

# Parámetros malos: color según el periodo del ciclo extraño, más claro cerca
# del centro de la componente (|μ| pequeño) y más oscuro hacia el borde.
const PERIOD_RGB = Dict(2 => (0.85, 0.12, 0.18), 3 => (0.58, 0.28, 0.88), 4 => (0.88, 0.88, 0.88))
const PERIOD_OTHER = (0.55, 0.55, 0.55)
function bad_colour(λ)
    f(z) = newton_cgs(z, λ)
    z = 0.0 + 0.0im
    for _ in 1:300; z = f(z); end
    isfinite(z) || return RGB{N0f8}(0, 0, 0)
    for p in 1:12
        zz = z; μ = 1.0 + 0.0im
        for _ in 1:p
            μ *= 6zz * (zz^3 + (λ - 1)zz - λ) / (3zz^2 + λ - 1)^2
            zz = f(zz)
        end
        if abs(zz - z) < 1e-6
            r, g, b = get(PERIOD_RGB, p, PERIOD_OTHER)
            sh = 0.25 + 0.75 * (1 - clamp(abs(μ), 0.0, 1.0))
            return RGB{N0f8}(r * sh, g * sh, b * sh)
        end
    end
    return RGB{N0f8}(0, 0, 0)
end

# Clasificación de una órbita: índice de raíz (1, 2, 3) o 0, e iteraciones
@inline function classify_orbit(z, f, roots, maxit, tol2)
    for n in 1:maxit
        z = f(z)
        isfinite(z) || return 0, n
        @inbounds for k in 1:3
            abs2(z - roots[k]) < tol2 && return k, n
        end
    end
    return 0, maxit
end

# ── Panel de parámetros ──
function param_image(cc::ComplexF64, hw::Float64, W::Int, H::Int)
    hh  = hw * H / W
    img = Matrix{RGB{N0f8}}(undef, H, W)
    Threads.@threads for iy in 1:H
        y = imag(cc) + hh * (1 - 2 * (iy - 0.5) / H)
        for ix in 1:W
            λ = complex(real(cc) + hw * (2 * (ix - 0.5) / W - 1), y)
            rts = roots_lab(λ)
            if abs(rts[2] - rts[3]) < 1e-7 || abs(rts[1] - rts[2]) < 1e-7 || abs(rts[1] - rts[3]) < 1e-7
                img[iy, ix] = RGB{N0f8}(0.25, 0.25, 0.25); continue
            end
            k, n = classify_orbit(0.0 + 0.0im, z -> newton_cgs(z, λ), rts, 120, 1e-10)
            img[iy, ix] = k > 0 ? colour_of(k, n) : bad_colour(λ)
        end
    end
    return img
end

# ── Panel dinámico: cúbica normalizada q(w) = p_λ(Rw)/R³, ventana [-1.6,1.6]² ──
const DYN_EXT = 1.6
function dyn_image(λ::ComplexF64, N::Int)
    rts = roots_lab(λ); R = maximum(abs, rts)
    a = (λ - 1) / R^2; b = -λ / R^3
    nr = (rts[1] / R, rts[2] / R, rts[3] / R)
    f(w) = (2w^3 - b) / (3w^2 + a)
    img = Matrix{RGB{N0f8}}(undef, N, N)
    Threads.@threads for iy in 1:N
        y = DYN_EXT * (1 - 2 * (iy - 0.5) / N)
        for ix in 1:N
            w = complex(DYN_EXT * (2 * (ix - 0.5) / N - 1), y)
            k, n = classify_orbit(w, f, nr, 90, 1e-10)
            img[iy, ix] = colour_of(k, n)
        end
    end
    return img, nr, R
end

# ── Órbita del punto crítico libre (coordenadas CGS) ──
struct CritInfo
    kind::Symbol          # :root, :cycle, :julia (z = 0 cae en ∞) o :unknown
    root::Int             # raíz alcanzada (si :root)
    nconv::Int            # iteraciones hasta la raíz
    period::Int           # periodo del ciclo extraño (si :cycle)
    mult::ComplexF64      # multiplicador del ciclo
    cycle::Vector{ComplexF64}
end

function crit_info(λ)
    rts = roots_lab(λ)
    f(z) = newton_cgs(z, λ)
    k, n = classify_orbit(0.0 + 0.0im, f, rts, 600, 1e-18)
    k > 0 && return CritInfo(:root, k, n, 0, 0im, ComplexF64[])
    # p'(0) = λ − 1 = 0: N(0) = ∞, punto fijo repulsor, luego z = 0 ∈ J (λ = 1)
    abs(λ - 1) < 1e-12 && return CritInfo(:julia, 0, 0, 0, 0im, ComplexF64[])
    z = 0.0 + 0.0im
    for _ in 1:4000; z = f(z); end      # |μ| cerca de 1: convergencia lenta
    isfinite(z) || return CritInfo(:unknown, 0, 0, 0, 0im, ComplexF64[])
    for p in 1:16
        zz = z; pts = ComplexF64[]
        for _ in 1:p; push!(pts, zz); zz = f(zz); end
        if abs(zz - z) < 1e-7
            μ = prod(w -> 6w * (w^3 + (λ - 1)w - λ) / (3w^2 + λ - 1)^2, pts)
            return CritInfo(:cycle, 0, 0, p, μ, pts)
        end
    end
    return CritInfo(:unknown, 0, 0, 0, 0im, ComplexF64[])
end

# ── P_fallo de la cúbica normalizada (RiemannBasins.jl) ──
function pfail(λ; n = 6)
    rts = roots_lab(λ); R = maximum(abs, rts)
    a = (λ - 1) / R^2; b = -λ / R^3
    num = ComplexF64[-b, 0, 0, 2]; den = ComplexF64[a, 0, 3, 0]
    get(basin_measure(num, den; subdivision = n, iter = 400, stopping = :certified), 0, 0.0) / (4π)
end

# ══════════════════════════════════════════════════════════════════════════════
# 4. PRECÁLCULO: P_fallo a lo largo del recorrido y en las paradas
# ══════════════════════════════════════════════════════════════════════════════

const N_SAMP = 240
const SAMP_T = collect(LinRange(0, ANIM_DUR, N_SAMP))
const SAMP_λ = [state_at(t)[1] for t in SAMP_T]
println("P_fallo a lo largo del recorrido (", N_SAMP, " muestras, n = 6) ..."); flush(stdout)
const SAMP_PF   = zeros(N_SAMP)
const SAMP_INFO = Vector{CritInfo}(undef, N_SAMP)
let t = @elapsed Threads.@threads for i in 1:N_SAMP
        SAMP_INFO[i] = crit_info(SAMP_λ[i])
        SAMP_PF[i]   = SAMP_INFO[i].kind in (:root, :julia) ? 0.0 : pfail(SAMP_λ[i]; n = 6)
    end
    @printf("  %.0f s\n", t)
end
println("P_fallo en las paradas (n = 8) ..."); flush(stdout)
const WP_PF = zeros(N_WP)
Threads.@threads for i in 1:N_WP
    WP_PF[i] = pfail(WAYPOINTS[i][1]; n = 8)
end
for i in 1:N_WP
    @printf("  %d. %-36s %s  P_fallo = %s %%\n", i, WAYPOINTS[i][2],
            fmt_lambda(WAYPOINTS[i][1]), fmtc(100WP_PF[i], 3))
end
const PF_MAX = max(maximum(SAMP_PF), maximum(WP_PF), 1e-6)

sample_index(t) = clamp(round(Int, t / ANIM_DUR * (N_SAMP - 1)) + 1, 1, N_SAMP)

# ══════════════════════════════════════════════════════════════════════════════
# 5. MÚSICA (A dórico, como el vídeo del Mandelbrot)
# ══════════════════════════════════════════════════════════════════════════════
#   punto crítico → raíz 1, A, B : La, Do, Mi (acorde de La menor); notas más
#                                   largas cuanto más tarda en converger
#   punto crítico → ciclo extraño : periodo → octava, arg(μ) → grado dórico,
#                                   |μ| → duración (como el Mandelbrot);
#                                   acorde disminuido en las cuerdas + bombo
#   P_fallo                       : volumen de un pedal grave de violonchelo
#   cada parada                   : campana

const A_DORIAN = [0, 2, 3, 5, 7, 9, 10]
const NOTE_ES  = ["Do","Do#","Re","Re#","Mi","Fa","Fa#","Sol","Sol#","La","La#","Si"]
midi_name(n::Int) = "$(NOTE_ES[(n % 12) + 1])$(n ÷ 12 - 1)"
period_base(p) = get(Dict(1 => 57, 2 => 69, 3 => 81, 4 => 64, 5 => 72), min(p, 5), 57)
arg_to_dorian(base, ang) = base + A_DORIAN[(floor(Int, (ang + π) / (2π) * 7) % 7) + 1]
const ROOT_NOTE  = (69, 72, 76)                       # La4, Do5, Mi5
const ROOT_CHORD = ([45, 52, 57], [48, 55, 60], [52, 59, 64])   # Am, C, Em
dim_chord(p) = (b = 45 + 2 * ((p - 2) % 5); [b, b + 3, b + 6])  # disminuido

function piano_note(ci::CritInfo)
    if ci.kind === :root
        return ROOT_NOTE[ci.root]
    elseif ci.kind === :cycle
        return clamp(arg_to_dorian(period_base(ci.period), angle(ci.mult)), 36, 100)
    end
    return 57
end

println("Generando MIDI ..."); flush(stdout)
const TICKS_PER_BEAT = 480
const TEMPO_US = round(Int, 60_000_000 / BPM)
raw_events = Tuple{Float64, Vector{UInt8}}[]
note_on!(t, ch, n, v) = push!(raw_events, (t, UInt8[0x90 | ch, n & 0x7F, v & 0x7F]))
note_off!(t, ch, n)   = push!(raw_events, (t, UInt8[0x80 | ch, n & 0x7F, 0x40]))

let
    # programas: 2 pad (88), 3 campanas (14), 4 violonchelo (42)
    push!(raw_events, (0.0, UInt8[0xC2, 88]))
    push!(raw_events, (0.0, UInt8[0xC3, 14]))
    push!(raw_events, (0.0, UInt8[0xC4, 42]))
    push!(raw_events, (0.0, UInt8[0xB2, 7, 55]))
    # pad de la introducción (La menor)
    for (t_on, n, v) in ((0.3, 57, 32), (0.6, 64, 25), (0.9, 69, 20))
        note_on!(t_on, 2, n, v); note_off!(INTRO_DUR - 0.3, 2, n)
    end
    # pedal grave durante el recorrido; su volumen sigue a P_fallo
    note_on!(INTRO_DUR, 4, 33, 70); note_on!(INTRO_DUR, 4, 40, 55)
    note_off!(INTRO_DUR + ANIM_DUR + 1.5, 4, 33); note_off!(INTRO_DUR + ANIM_DUR + 1.5, 4, 40)

    prev = (:none, 0); strings = Int[]; piano_next = INTRO_DUR
    dt = ANIM_DUR / (N_SAMP - 1)
    beat_step = max(1, round(Int, BEAT_S / dt))
    for i in 1:N_SAMP
        tabs = SAMP_T[i] + INTRO_DUR
        ci = SAMP_INFO[i]; pf = SAMP_PF[i]
        push!(raw_events, (tabs, UInt8[0xB4, 7, 8 + round(Int, 112 * clamp(pf / PF_MAX, 0, 1))]))
        if (i - 1) % beat_step == 0
            note_on!(tabs, 9, 42, 26); note_off!(tabs + 0.05, 9, 42)
        end
        st = ci.kind === :root ? (:root, ci.root) : (ci.kind, ci.period)
        if st != prev
            if st[1] === :cycle || prev[1] === :cycle
                note_on!(tabs, 9, 36, 88); note_off!(tabs + 0.09, 9, 36)
            end
            foreach(n -> note_off!(tabs, 1, n), strings)
            strings = st[1] === :root  ? ROOT_CHORD[st[2]] :
                      st[1] === :cycle ? dim_chord(max(ci.period, 2)) : ROOT_CHORD[1]
            foreach(n -> note_on!(tabs + 0.30, 1, n, 40), strings)
            prev = st
        end
        if tabs >= piano_next
            note = piano_note(ci)
            if ci.kind !== :cycle
                m = ci.kind === :root ? min(ci.nconv, 30) : 10
                dur = 0.25 + 0.035m; vel = clamp(70 - m, 40, 70)
                gap = BEAT_S * (0.5 + 0.025m)
            else
                lm = clamp(abs(ci.mult), 0.0, 1.0)
                dur = 0.22 + 1.5lm^1.5; vel = clamp(42 + round(Int, 44 * (1 - lm)), 35, 88)
                gap = BEAT_S * (0.52 + 0.92lm)
            end
            note_on!(tabs, 0, note, vel); note_off!(tabs + dur, 0, note)
            piano_next = tabs + gap
        end
    end
    foreach(n -> note_off!(INTRO_DUR + ANIM_DUR, 1, n), strings)
    # campana al llegar a cada parada
    for s in SEGS
        s.phase === :stay || continue
        t = INTRO_DUR + s.t0
        note_on!(t, 3, 81, 46); note_off!(t + 2.0, 3, 81)
    end
    # acorde final durante el cierre
    for (n, v) in ((45, 40), (52, 32), (57, 28), (64, 22))
        note_on!(INTRO_DUR + ANIM_DUR + 0.3, 2, n, v); note_off!(TOTAL_DUR - 0.2, 2, n)
    end
end

function vlq(n::Int)
    bytes = UInt8[n & 0x7F]; n >>= 7
    while n > 0; pushfirst!(bytes, UInt8((n & 0x7F) | 0x80)); n >>= 7; end
    bytes
end
write_be16(io, v) = (write(io, UInt8((v >> 8) & 0xFF)); write(io, UInt8(v & 0xFF)))
write_be32(io, v) = for sh in (24, 16, 8, 0); write(io, UInt8((v >> sh) & 0xFF)); end

function write_midi_file(path, events, tpb, tempo_us)
    sort!(events, by = e -> e[1])
    trk = IOBuffer()
    write(trk, vlq(0)...); write(trk, 0xFF, 0x51, 0x03)
    write(trk, UInt8((tempo_us >> 16) & 0xFF), UInt8((tempo_us >> 8) & 0xFF), UInt8(tempo_us & 0xFF))
    for (ch, prog) in ((0, 0), (1, 48))
        write(trk, vlq(0)...); write(trk, UInt8(0xC0 | ch), UInt8(prog))
    end
    prev = 0
    for (t, bytes) in events
        tick = round(Int, t * tpb * BPM / 60)
        write(trk, vlq(tick - prev)...); write(trk, bytes...); prev = tick
    end
    write(trk, vlq(0)...); write(trk, 0xFF, 0x2F, 0x00)
    data = take!(trk)
    open(path, "w") do f
        write(f, "MThd"); write_be32(f, 6); write_be16(f, 0); write_be16(f, 1); write_be16(f, tpb)
        write(f, "MTrk"); write_be32(f, length(data)); write(f, data)
    end
end
write_midi_file(TMP_MID, raw_events, TICKS_PER_BEAT, TEMPO_US)
println("  $(length(raw_events)) eventos MIDI."); flush(stdout)

HAS_AUDIO = false
if !PREVIEW_ONLY
    if isempty(SOUNDFONT)
        @warn "Soundfont no encontrado: vídeo sin audio."
    else
        println("Sintetizando audio con fluidsynth ..."); flush(stdout)
        run(ignorestatus(`$FLUIDSYNTH -ni $SOUNDFONT $TMP_MID -F $TMP_WAV -r $SAMPLE_RATE`))
        global HAS_AUDIO = isfile(TMP_WAV) && filesize(TMP_WAV) > 1000
        HAS_AUDIO || @warn "fluidsynth no creó el WAV: vídeo sin audio."
    end
end

# ══════════════════════════════════════════════════════════════════════════════
# 6. DIBUJO (Luxor)
# ══════════════════════════════════════════════════════════════════════════════

const BG_COLOR   = (6 / 255, 6 / 255, 15 / 255)
const BORDER_COL = (40 / 255, 55 / 255, 80 / 255)
const PX0, PY0, PW, PH = 10, 48, 690, 493        # panel de parámetros
const DX0, DY0, DW     = 718, 48, 548            # panel dinámico (cuadrado)
const INFO_Y = 606
toLux(x, y) = Point(x - WIDTH / 2, y - HEIGHT / 2)

# Matriz de colores → superficie de Luxor (vía PNG transitorio, como el vídeo
# del Mandelbrot)
const _png_counter = Threads.Atomic{Int}(0)
function to_surface(img)
    path = joinpath(FRAME_TMP, "p$(Threads.atomic_add!(_png_counter, 1)).png")
    save(path, img)
    s = readpng(path)
    rm(path; force = true)
    return s
end

function place_matrix(img, x0, y0, w, h)
    surf = to_surface(img)
    H, W = size(img)
    gsave(); translate(toLux(x0, y0)); scale(w / W, h / H)
    placeimage(surf, O, 1.0); grestore()
end

# Coordenadas λ → píxel del panel de parámetros para una cámara dada
function λ_to_px(λ, cc, hw; x0 = PX0, y0 = PY0, w = PW, h = PH)
    hh = hw * h / w
    (x0 + (real(λ) - real(cc) + hw) / (2hw) * w,
     y0 + (imag(cc) + hh - imag(λ)) / (2hh) * h)
end

txt(s, x, y; size = 14, bold = false, col = (1, 1, 1), halign = :left) = begin
    fontsize(size); fontface(bold ? "Arial-BoldMT" : "ArialMT"); sethue(col...)
    text(s, toLux(x, y); halign = halign, valign = :top)
end

# Vista general (para el mapa del recorrido y el minimapa)
const OVR_C, OVR_HW = 0.70 + 0.85im, 1.95
println("Vista general del plano de parámetros ..."); flush(stdout)
const OVR_IMG  = param_image(OVR_C, OVR_HW, 1120, 600)
const MINI_W, MINI_H = 170, 91
const MINI_IMG = param_image(OVR_C, OVR_HW, MINI_W, MINI_H)

function draw_stop_markers(cc, hw; x0, y0, w, h, numbers = true)
    for (i, wp) in enumerate(WAYPOINTS)
        x, y = λ_to_px(wp[1], cc, hw; x0 = x0, y0 = y0, w = w, h = h)
        (x0 <= x <= x0 + w && y0 <= y <= y0 + h) || continue
        sethue(1.0, 0.85, 0.20); circle(toLux(x, y), 7, :fill)
        sethue(0, 0, 0); setline(1.5); circle(toLux(x, y), 7, :stroke)
        numbers && txt(string(i), x + 10, y - 18; size = 13, bold = true, col = (1.0, 0.88, 0.56))
    end
end

# ── Diapositivas ──
function slide_title()
    Drawing(WIDTH, HEIGHT, :image); origin(); background(BG_COLOR...)
    txt("Un viaje musical", WIDTH / 2, HEIGHT * 0.20; size = 42, bold = true, halign = :center)
    txt("por el plano de parámetros del método de Newton", WIDTH / 2, HEIGHT * 0.32;
        size = 28, col = (0.67, 0.80, 1.0), halign = :center)
    txt("N(z) = z − p(z) / p'(z),        p(z) = (z − 1)(z² + z + λ)", WIDTH / 2, HEIGHT * 0.47;
        size = 24, col = (1.0, 0.80, 0.53), halign = :center)
    txt("¿Desde qué puntos iniciales falla el método?", WIDTH / 2, HEIGHT * 0.60;
        size = 20, col = (0.53, 0.87, 0.67), halign = :center)
    txt("Cuencas calculadas con  RiemannBasins.jl  —  L. J. Hernández Paricio · Universidad de La Rioja",
        WIDTH / 2, HEIGHT * 0.93; size = 11, col = (0.40, 0.47, 0.60), halign = :center)
    m = image_as_matrix(); finish(); m
end

function slide_what()
    Drawing(WIDTH, HEIGHT, :image); origin(); background(BG_COLOR...)
    txt("Qué vamos a ver", WIDTH / 2, 40; size = 28, bold = true, halign = :center)
    txt("Izquierda: el plano de parámetros λ", 80, 120; size = 20, bold = true, col = (0.67, 0.87, 1.0))
    txt("El color indica la raíz a la que converge el punto crítico libre z = 0.", 80, 155; size = 16)
    txt("Parámetro malo: z = 0 queda atrapado en un ciclo extraño. Color según el periodo:", 80, 182; size = 16)
    txt("rojo 2, morado 3, gris claro 4, gris 5 o más; más claro cerca del centro de la componente.", 80, 209; size = 16)
    txt("Derecha: la cúbica normalizada", 80, 262; size = 20, bold = true, col = (0.67, 0.87, 1.0))
    txt("Baricentro de las raíces en 0 y raíz mayor de módulo 1.", 80, 297; size = 16)
    txt("Cada color es la cuenca de una raíz; en negro, los puntos iniciales desde los que Newton falla.",
        80, 324; size = 16)
    txt("P_fallo = (área esférica de la región negra) / 4π", WIDTH / 2, 400;
        size = 24, col = (1.0, 0.80, 0.53), halign = :center)
    for k in 1:3
        x = 380 + (k - 1) * 200
        sethue(ROOT_RGB[k]...); rect(toLux(x, 480), 40, 40, :fill)
        txt("raíz " * ("1", "A", "B")[k], x + 50, 490; size = 16, col = ROOT_RGB[k])
    end
    sethue(0, 0, 0); rect(toLux(380, 550), 40, 40, :fill)
    sethue(0.5, 0.5, 0.5); setline(1); rect(toLux(380, 550), 40, 40, :stroke)
    txt("fallo", 430, 560; size = 16, col = (0.8, 0.8, 0.8))
    m = image_as_matrix(); finish(); m
end

function slide_music()
    Drawing(WIDTH, HEIGHT, :image); origin(); background(BG_COLOR...)
    txt("De la dinámica a la música", WIDTH / 2, 50; size = 28, bold = true, halign = :center)
    rows = [("z = 0 converge a la raíz 1, A o B", "→  La, Do o Mi (acorde de La menor)"),
            ("cuanto más tarda en converger", "→  notas más largas y lentas"),
            ("z = 0 atrapado en un ciclo extraño", "→  acorde disminuido y golpe de bombo"),
            ("periodo y multiplicador del ciclo", "→  octava, grado en La dórico y duración"),
            ("P_fallo", "→  volumen del pedal grave de violonchelo"),
            ("llegada a cada parada", "→  campana")]
    for (i, (l, r)) in enumerate(rows)
        y = 140 + (i - 1) * 70
        txt(l, 70, y; size = 18, col = (1.0, 0.80, 0.53))
        txt(r, 640, y; size = 18, col = (0.67, 0.87, 1.0))
    end
    txt("La escala y los instrumentos son los del viaje por el conjunto de Mandelbrot.",
        WIDTH / 2, 600; size = 14, col = (0.53, 0.87, 0.53), halign = :center)
    m = image_as_matrix(); finish(); m
end

function slide_route()
    Drawing(WIDTH, HEIGHT, :image); origin(); background(BG_COLOR...)
    mx0, my0, mw, mh = 80, 70, 1120, 600
    place_matrix(OVR_IMG, mx0, my0, mw, mh)
    sethue(BORDER_COL...); setline(1.5); rect(toLux(mx0, my0), mw, mh, :stroke)
    pts = [toLux(λ_to_px(λ, OVR_C, OVR_HW; x0 = mx0, y0 = my0, w = mw, h = mh)...) for λ in PATH_λ]
    sethue(1, 1, 1); setopacity(0.6); setline(1.5); poly(pts, :stroke); setopacity(1)
    draw_stop_markers(OVR_C, OVR_HW; x0 = mx0, y0 = my0, w = mw, h = mh)
    txt("El recorrido por el plano de parámetros", WIDTH / 2, 22; size = 20, bold = true, halign = :center)
    for (i, wp) in enumerate(WAYPOINTS)
        txt("$i. " * wp[2], mx0 + 12, my0 + 10 + (i - 1) * 20; size = 13, col = (1, 1, 1))
    end
    m = image_as_matrix(); finish(); m
end

function slide_summary()
    Drawing(WIDTH, HEIGHT, :image); origin(); background(BG_COLOR...)
    txt("Resumen del viaje", WIDTH / 2, 50; size = 28, bold = true, halign = :center)
    txt("parada", 120, 120; size = 16, bold = true, col = (0.67, 0.87, 1.0))
    txt("λ", 620, 120; size = 16, bold = true, col = (0.67, 0.87, 1.0))
    txt("P_fallo", 1000, 120; size = 16, bold = true, col = (0.67, 0.87, 1.0))
    for (i, wp) in enumerate(WAYPOINTS)
        y = 160 + (i - 1) * 46
        txt("$i. " * wp[2], 120, y; size = 16)
        txt(replace(fmt_lambda(wp[1]), "λ = " => ""), 620, y; size = 16, col = (0.85, 0.85, 0.85))
        txt(fmtc(100WP_PF[i], 3) * " %", 1000, y; size = 16, col = (1.0, 0.80, 0.53))
    end
    txt("Máximo para Newton ≈ 1,09 %  ·  para Halley ≈ 0,18 %", WIDTH / 2, 560;
        size = 20, col = (0.53, 0.87, 0.67), halign = :center)
    txt("Álvarez-Aparicio, Gutiérrez-Jiménez, Hernández-Paricio, Rivas-Rodríguez · Universidad de La Rioja",
        WIDTH / 2, 630; size = 12, col = (0.47, 0.53, 0.67), halign = :center)
    txt("RiemannBasins.jl · doi:10.5281/zenodo.24771940", WIDTH / 2, 655;
        size = 12, col = (0.47, 0.53, 0.67), halign = :center)
    m = image_as_matrix(); finish(); m
end

# ── Fotograma del recorrido ──
function make_anim_frame(t::Float64)
    λ, cc, hw, lbl, phase, wp = state_at(t)
    pimg = param_image(cc, hw, PW, PH)
    dimg, nr, R = dyn_image(λ, DW)
    i = sample_index(t)
    ci = phase === :stay ? crit_info(λ) : SAMP_INFO[i]
    pf = phase === :stay ? WP_PF[wp] : SAMP_PF[i]

    Drawing(WIDTH, HEIGHT, :image); origin(); background(BG_COLOR...)

    # Panel de parámetros
    place_matrix(pimg, PX0, PY0, PW, PH)
    gsave()
    rect(toLux(PX0, PY0), PW, PH, :clip)
    n = round(Int, t / ANIM_DUR * (N_PATH - 1)) + 1
    if n >= 2
        pts = [toLux(λ_to_px(z, cc, hw)...) for z in PATH_λ[1:n]]
        sethue(0.95, 0.95, 0.80); setopacity(0.75); setline(2); poly(pts, :stroke); setopacity(1)
    end
    draw_stop_markers(cc, hw; x0 = PX0, y0 = PY0, w = PW, h = PH, numbers = false)
    x, y = λ_to_px(λ, cc, hw)
    sethue(1, 1, 1); circle(toLux(x, y), 7, :fill)
    sethue(0, 0, 0); setline(2); circle(toLux(x, y), 7, :stroke)
    clipreset(); grestore()
    if hw < 1.0      # minimapa con la ventana actual
        mx, my = PX0 + PW - MINI_W - 8, PY0 + PH - MINI_H - 8
        place_matrix(MINI_IMG, mx, my, MINI_W, MINI_H)
        sethue(1, 1, 1); setline(1); rect(toLux(mx, my), MINI_W, MINI_H, :stroke)
        bx, by = λ_to_px(cc, OVR_C, OVR_HW; x0 = mx, y0 = my, w = MINI_W, h = MINI_H)
        sethue(1.0, 0.24, 0.20); setline(1.5)
        rect(toLux(bx - 4, by - 3), 8, 6, :stroke)
    end
    txt("Plano de parámetros λ   (ventana ± " * fmtc(hw, hw < 0.1 ? 3 : 2) * ")",
        PX0 + 6, PY0 + 4; size = 13, col = (0.85, 0.90, 1.0))
    if !isempty(lbl)
        txt(string(wp) * ". " * lbl, PX0 + 6, PY0 + 24; size = 16, bold = true, col = (1.0, 0.88, 0.45))
    end
    sethue(BORDER_COL...); setline(1); rect(toLux(PX0, PY0), PW, PH, :stroke)

    # Panel dinámico
    place_matrix(dimg, DX0, DY0, DW, DW)
    w2px(w) = (DX0 + (real(w) + DYN_EXT) / (2DYN_EXT) * DW,
               DY0 + (DYN_EXT - imag(w)) / (2DYN_EXT) * DW)
    for r in nr
        sethue(1, 1, 1); circle(toLux(w2px(r)...), 4, :fill)
    end
    sethue(1, 1, 1); setline(1.5); circle(toLux(w2px(0im)...), 6, :stroke)   # punto crítico
    if ci.kind === :cycle
        for z in ci.cycle
            sethue(1.0, 0.24, 0.20); circle(toLux(w2px(z / R)...), 5, :fill)
        end
    end
    txt("Cúbica normalizada:  cuencas de las raíces y fallo (negro)", DX0 + 6, DY0 + 4;
        size = 13, col = (0.85, 0.90, 1.0))
    sethue(BORDER_COL...); setline(1); rect(toLux(DX0, DY0), DW, DW, :stroke)

    # Barra inferior
    sethue(10 / 255, 10 / 255, 22 / 255); rect(toLux(0, INFO_Y), WIDTH, HEIGHT - INFO_Y, :fill)
    sethue(BORDER_COL...); setline(1); line(toLux(0, INFO_Y), toLux(WIDTH, INFO_Y), :stroke)
    pfs = (phase === :stay ? "P_fallo = " * fmtc(100pf, 3) : "P_fallo ≈ " * fmtc(100pf, 2)) * " %"
    txt(fmt_lambda(λ) * "        " * pfs, 16, INFO_Y + 8; size = 21, bold = true, col = (0.67, 0.80, 1.0))
    note = piano_note(ci)
    desc = ci.kind === :root ?
        "z = 0  →  raíz " * ("1", "A", "B")[ci.root] * " (" * ROOT_NAME[ci.root] * "), " * string(ci.nconv) * " iteraciones" :
        ci.kind === :cycle ?
        "z = 0 atrapado en un ciclo extraño de periodo " * string(ci.period) * ",  |μ| = " * fmtc(abs(ci.mult), 2) :
        ci.kind === :julia ?
        "z = 0  →  ∞ (repulsor): el punto crítico está en el conjunto de Julia, sin fallo" :
        "órbita de z = 0 sin clasificar"
    txt("♪  " * midi_name(note) * "     " * desc, 16, INFO_Y + 40; size = 17, col = (1.0, 0.84, 0.35))

    # Evolución de P_fallo a lo largo del viaje
    gx, gy, gw, gh = 900, INFO_Y + 12, 360, 70
    sethue(0.25, 0.30, 0.42); setline(1); rect(toLux(gx, gy), gw, gh, :stroke)
    gp(j) = toLux(gx + (j - 1) / (N_SAMP - 1) * gw, gy + gh - SAMP_PF[j] / PF_MAX * (gh - 6))
    sethue(0.35, 0.40, 0.55); setline(1); poly([gp(j) for j in 1:N_SAMP], :stroke)
    sethue(1.0, 0.80, 0.53); setline(2); poly([gp(j) for j in 1:i], :stroke)
    sethue(1, 1, 1); circle(gp(i), 3.5, :fill)
    txt("P_fallo durante el viaje", gx + 4, gy + 2; size = 10, col = (0.55, 0.62, 0.78))

    m = image_as_matrix(); finish(); m
end

function mat_to_rgb24(mat)
    h, w = size(mat); buf = Vector{UInt8}(undef, h * w * 3)
    @inbounds for y in 1:h, x in 1:w
        v = mat[y, x].color; k = 3 * ((y - 1) * w + (x - 1))
        buf[k + 1] = (v >> 16) % UInt8; buf[k + 2] = (v >> 8) % UInt8; buf[k + 3] = v % UInt8
    end
    buf
end

function save_mat(mat, path)
    h, w = size(mat); img = Array{RGB{N0f8}}(undef, h, w)
    for y in 1:h, x in 1:w
        v = mat[y, x].color
        img[y, x] = RGB{N0f8}(reinterpret(N0f8, (v >> 16) % UInt8),
                              reinterpret(N0f8, (v >> 8) % UInt8), reinterpret(N0f8, v % UInt8))
    end
    save(path, img)
end

# ══════════════════════════════════════════════════════════════════════════════
# 7. DIAPOSITIVAS E IMÁGENES FIJAS
# ══════════════════════════════════════════════════════════════════════════════

println("Diapositivas ..."); flush(stdout)
const SLIDES = [slide_title(), slide_what(), slide_music(), slide_route()]
const SLIDE_S = [4.0, 5.0, 4.0, 4.0]          # suman INTRO_DUR
const SUMMARY = slide_summary()
for (k, m) in enumerate(SLIDES); save_mat(m, joinpath(STILLS_DIR, "slide_$k.png")); end
save_mat(SUMMARY, joinpath(STILLS_DIR, "slide_resumen.png"))

println("Imágenes fijas de las paradas ..."); flush(stdout)
for s in SEGS
    s.phase === :stay || continue
    save_mat(make_anim_frame((s.t0 + s.t1) / 2),
             joinpath(STILLS_DIR, @sprintf("parada_%02d.png", s.wp)))
end
println("  En ", STILLS_DIR); flush(stdout)

if PREVIEW_ONLY
    println("Preview listo (sin vídeo)."); exit(0)
end

# ══════════════════════════════════════════════════════════════════════════════
# 8. VÍDEO
# ══════════════════════════════════════════════════════════════════════════════

println("Renderizando vídeo ..."); flush(stdout)
ffmpeg_cmd = `$FFMPEG_BIN -y -f rawvideo -vcodec rawvideo -s $(WIDTH)x$(HEIGHT) -pix_fmt rgb24
              -r $FPS -i pipe:0 -c:v libx264 -preset fast -crf 18 -pix_fmt yuv420p -f mp4 $(TMP_VID)`
proc = open(ffmpeg_cmd, "w")
t0 = time()
slide_end = cumsum(round.(Int, SLIDE_S .* FPS))
for fi in 0:(TOTAL_FRAMES - 1)
    mat = if fi < INTRO_FRAMES
        SLIDES[something(findfirst(>(fi), slide_end), length(SLIDES))]
    elseif fi < INTRO_FRAMES + ANIM_FRAMES
        make_anim_frame((fi - INTRO_FRAMES) / FPS)
    else
        SUMMARY
    end
    write(proc, mat_to_rgb24(mat))
    if fi % (FPS * 5) == 0
        el = time() - t0; r = (fi + 1) / max(el, 0.01)
        @printf("  fotograma %4d/%d  (%.1f fps, quedan %.0f s)\n", fi + 1, TOTAL_FRAMES, r,
                (TOTAL_FRAMES - fi - 1) / r); flush(stdout)
    end
end
close(proc)
isfile(TMP_VID) && filesize(TMP_VID) > 1000 || error("ffmpeg no generó el vídeo")

if HAS_AUDIO
    println("Combinando audio y vídeo ..."); flush(stdout)
    run(ignorestatus(`$FFMPEG_BIN -y -i $TMP_VID -i $TMP_WAV -map 0:v:0 -map 1:a:0
                      -c:v copy -c:a aac -b:a 192k -shortest -movflags +faststart $OUT_VID`))
else
    run(ignorestatus(`$FFMPEG_BIN -y -i $TMP_VID -c copy -movflags +faststart $OUT_VID`))
end
isfile(OUT_VID) || cp(TMP_VID, OUT_VID; force = true)
@printf("\n✓ Vídeo: %s  (%.1f MB, %.1f s, %d fotogramas, %.0f s de cálculo)\n",
        OUT_VID, filesize(OUT_VID) / 1e6, TOTAL_DUR, TOTAL_FRAMES, time() - t0)
