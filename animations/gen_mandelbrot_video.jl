"""
gen_mandelbrot_video.jl
=======================
Versión completa en Julia del vídeo «Un viaje musical por el conjunto de Mandelbrot».
Replica mandelbrot_journey.py sin dependencias de Python.

Paquetes necesarios: entorno propio en animations/ (instalar una sola vez,
desde la carpeta raíz del repositorio):
    julia animations/setup_env.jl

Herramientas del sistema necesarias:
    • fluidsynth  — síntesis MIDI → WAV  (brew install fluid-synth)
    • ffmpeg      — codificación MP4      (brew install ffmpeg)

Uso (desde la carpeta raíz del repositorio):
    julia --project=animations animations/gen_mandelbrot_video.jl [--preview]

Salida:
    mandelbrot_journey_julia.mp4   (en \$RB_MEDIA_DIR si está definida;
                                    si no, junto al script)
"""

using Luxor
using Images, FileIO, ImageIO
using Colors
using Statistics
using Printf

# ══════════════════════════════════════════════════════════════════════════════
# 1. CONFIGURACIÓN
# ══════════════════════════════════════════════════════════════════════════════

const PREVIEW_ONLY = "--preview" in ARGS

const FPS         = 15
const WIDTH       = 1280
const HEIGHT      = 720
const BPM         = 50
const BEAT_S      = 60.0 / BPM         # 1.2 s / beat
const SAMPLE_RATE = 44100

# Rutas.  Todo lo pesado (fotogramas, temporales, vídeo final) va a
# RB_MEDIA_DIR si está definida (p. ej. un disco externo):
#     export RB_MEDIA_DIR=/Volumes/Fotos/RiemannBasins_media
# y, si no, junto al script.
const MEDIA_DIR   = mkpath(get(ENV, "RB_MEDIA_DIR", @__DIR__))
const JULIA_FRAMES_DIR = joinpath(MEDIA_DIR, "julia_frames")
const TMP_DIR     = mktempdir(mkpath(joinpath(MEDIA_DIR, "tmp")))  # limpiado al salir
const TMP_WAV     = joinpath(TMP_DIR, "mj_music.wav")
const TMP_MID     = joinpath(TMP_DIR, "mj_music.mid")
const TMP_VID     = joinpath(TMP_DIR, "mj_silent.mp4")
const OUT_VID     = joinpath(MEDIA_DIR, "mandelbrot_journey_julia.mp4")

# Buscar fluidsynth en rutas habituales de macOS
function find_bin(name::String)
    # Primero buscar con Sys.which (respeta PATH del proceso)
    w = Sys.which(name)
    !isnothing(w) && return w
    # Luego buscar en rutas habituales de macOS
    conda_prefix = get(ENV, "CONDA_PREFIX", "")
    dirs = filter(!isempty, [
        joinpath(conda_prefix, "bin"),
        "/opt/homebrew/bin", "/usr/local/bin", "/usr/bin",
        "/opt/local/bin",   # MacPorts
    ])
    for d in dirs
        p = joinpath(d, name)
        isfile(p) && return p
    end
    return name   # último recurso: asumir en PATH
end
const FLUIDSYNTH = find_bin("fluidsynth")
const FFMPEG_BIN  = find_bin("ffmpeg")

# Soundfont: buscar el primero que exista
function find_soundfont()
    candidates = [
        # Homebrew en Apple Silicon (M1/M2/M3)
        "/opt/homebrew/share/soundfonts/FluidR3_GM.sf2",
        "/opt/homebrew/share/soundfonts/TimGM6mb.sf2",
        "/opt/homebrew/share/sounds/sf2/FluidR3_GM.sf2",
        "/opt/homebrew/share/sounds/sf2/TimGM6mb.sf2",
        # Homebrew en Intel Mac
        "/usr/local/share/soundfonts/FluidR3_GM.sf2",
        "/usr/local/share/soundfonts/TimGM6mb.sf2",
        "/usr/local/share/sounds/sf2/FluidR3_GM.sf2",
        "/usr/local/share/sounds/sf2/TimGM6mb.sf2",
        # Linux
        "/usr/share/sounds/sf2/TimGM6mb.sf2",
        "/usr/share/sounds/sf2/FluidR3_GM.sf2",
        "/usr/share/soundfonts/FluidR3_GM.sf2",
        # Conda environments
        joinpath(get(ENV, "CONDA_PREFIX", ""), "share", "sounds", "sf2", "FluidR3_GM.sf2"),
        joinpath(get(ENV, "CONDA_PREFIX", ""), "share", "sounds", "sf2", "TimGM6mb.sf2"),
        joinpath(get(ENV, "CONDA_PREFIX", ""), "share", "soundfonts", "FluidR3_GM.sf2"),
        # Home directory
        joinpath(homedir(), "FluidR3_GM.sf2"),
        joinpath(homedir(), ".fluidsynth", "FluidR3_GM.sf2"),
    ]
    for c in candidates
        isfile(c) && return c
    end
    return ""
end
const SOUNDFONT = find_soundfont()

# ══════════════════════════════════════════════════════════════════════════════
# 2. RECORRIDO POR EL CONJUNTO DE MANDELBROT
# ══════════════════════════════════════════════════════════════════════════════

const WAYPOINTS = [
    # (c,                   etiqueta,              stay_s, transit_s)
    (0.0+0.0im,            "p=1  (centro)",         3.5,   2.5),
    (-1.0+0.0im,           "p=2  (burbuja)",        4.5,   2.0),
    (-1.311+0.0im,         "p=4",                   3.5,   2.5),
    (-1.755+0.0im,         "p=3  (avion)",          4.5,   3.0),
    (-0.504+0.563im,       "p=5",                   4.0,   2.0),
    (-0.1226+0.7449im,     "p=3  (conejo)",         4.5,   2.5),
    (0.25+0.5im,           "frontera der.",         0.0,   2.0),  # θ=π/2
    (0.37+0.2im,           "frontera der.",         0.0,   2.0),  # θ=π/3
    (0.25+0.0im,           "c=1/4 (cuspide)",       0.5,   2.5),  # cúspide parabólica
    (0.0+0.0im,            "p=1  (vuelta)",         3.0,   0.0),
]

struct Seg
    t0::Float64; t1::Float64
    c0::ComplexF64; c1::ComplexF64
    label::String; phase::Symbol
end

function build_segments()
    segs = Seg[]; t = 0.0
    for i in eachindex(WAYPOINTS)
        c, lbl, stay, trans = WAYPOINTS[i]
        push!(segs, Seg(t, t+stay, c, c, lbl, :stay)); t += stay
        if trans > 0 && i < length(WAYPOINTS)
            cn = WAYPOINTS[i+1][1]
            push!(segs, Seg(t, t+trans, c, cn, "", :transit)); t += trans
        end
    end
    return segs, t
end

const SEGS, ANIM_DUR = build_segments()

function c_at_anim(t_a::Float64)
    t_a = clamp(t_a, 0.0, ANIM_DUR)
    for s in SEGS
        if t_a <= s.t1 || s === SEGS[end]
            dt = s.t1 - s.t0
            α  = dt > 1e-12 ? clamp((t_a - s.t0) / dt, 0.0, 1.0) : 1.0
            return s.c0 + α*(s.c1 - s.c0), s.label, s.phase
        end
    end
    return SEGS[end].c1, SEGS[end].label, :stay
end

const INTRO_DUR    = 16.0
const TOTAL_DUR    = INTRO_DUR + ANIM_DUR
const TOTAL_FRAMES = round(Int, TOTAL_DUR * FPS)
const INTRO_FRAMES = round(Int, INTRO_DUR * FPS)
const ANIM_FRAMES  = TOTAL_FRAMES - INTRO_FRAMES

# Recorrido precalculado (para dibujarlo)
const N_PATH  = 500
const PATH_T  = collect(LinRange(0, ANIM_DUR, N_PATH))
const PATH_C  = [c_at_anim(t)[1] for t in PATH_T]

@printf("Duracion: intro=%.0fs  animacion=%.1fs  total=%.1fs\n",
        INTRO_DUR, ANIM_DUR, TOTAL_DUR)
@printf("Frames: %d  (%d fps)\n", TOTAL_FRAMES, FPS)

# ══════════════════════════════════════════════════════════════════════════════
# 3. CONJUNTO DE MANDELBROT
# ══════════════════════════════════════════════════════════════════════════════

const MAND_EXT = (-2.5, 1.0, -1.25, 1.25)   # re_min, re_max, im_min, im_max
const MAND_NX  = 700
const MAND_NY  = 500

println("Calculando Mandelbrot ..."); flush(stdout)
let
    re_v = collect(LinRange(MAND_EXT[1], MAND_EXT[2], MAND_NX))
    im_v = collect(LinRange(MAND_EXT[3], MAND_EXT[4], MAND_NY))
    global MAND_M        = zeros(Float32, MAND_NY, MAND_NX)  # escape times
    global MAND_INTERIOR = fill(true, MAND_NY, MAND_NX)
    for iy in 1:MAND_NY, ix in 1:MAND_NX
        c = complex(re_v[ix], im_v[iy])
        z = 0.0 + 0.0im
        escaped = false
        for i in 1:150
            z = z*z + c
            if abs2(z) > 4.0
                # smooth iteration count
                MAND_M[iy, ix] = Float32(i + 1 - log2(max(log2(abs(z)+1e-10), 1e-10)))
                MAND_INTERIOR[iy, ix] = false
                escaped = true
                break
            end
        end
    end
    println("  Mandelbrot: $(MAND_NX)×$(MAND_NY)"); flush(stdout)
end

# Colormap Blues_r: punto escapa→azul oscuro, muchas iteraciones→blanco
function blues_r(t::Float32)::NTuple{3,Float32}
    t = clamp(t, 0f0, 1f0)
    if t < 0.5f0
        s = t / 0.5f0
        return (0.031f0 + s*(0.329f0-0.031f0),
                0.271f0 + s*(0.682f0-0.271f0),
                0.580f0 + s*(0.839f0-0.580f0))
    else
        s = (t - 0.5f0) / 0.5f0
        return (0.329f0 + s*(0.969f0-0.329f0),
                0.682f0 + s*(0.984f0-0.682f0),
                0.839f0 + s*(1.0f0 -0.839f0))
    end
end

# Convertir a imagen RGB y guardar como PNG temporal
let
    img = Array{RGB{N0f8}}(undef, MAND_NY, MAND_NX)
    for iy in 1:MAND_NY, ix in 1:MAND_NX
        my = MAND_NY + 1 - iy   # flip vertical: fila 1 = Im=1.25 arriba
        if MAND_INTERIOR[my, ix]
            img[iy, ix] = RGB{N0f8}(0.03f0, 0.03f0, 0.09f0)
        else
            t = clamp((MAND_M[my, ix] - 1f0) / 27f0, 0f0, 1f0)
            r, g, b = blues_r(t)
            img[iy, ix] = RGB{N0f8}(r, g, b)
        end
    end
    mand_path = joinpath(TMP_DIR, "mandelbrot.png")
    save(mand_path, img)
    global MAND_SURF = readpng(mand_path)
    println("  PNG Mandelbrot guardado."); flush(stdout)
end

# Convertir c → pixel del panel Mandelbrot (esquina sup-izq = MX0, MY0)
const MX0, MY0 = 10, 48
const MW,  MH  = 690, 493

function c_to_px(c::ComplexF64)
    re_min, re_max, im_min, im_max = MAND_EXT
    px = MX0 + (real(c) - re_min) / (re_max - re_min) * MW
    py = MY0 + MH - (imag(c) - im_min) / (im_max - im_min) * MH
    return (clamp(px, MX0, MX0+MW), clamp(py, MY0, MY0+MH))
end

const PATH_PX = [c_to_px(c) for c in PATH_C]

# ══════════════════════════════════════════════════════════════════════════════
# 4. CARGAR FRAMES JULIA (RiemannBasins.jl)
# ══════════════════════════════════════════════════════════════════════════════

const N_JULIA  = 60
const JX0, JY0 = 718, 48
const JW,  JH  = 548, 548

println("Cargando $N_JULIA conjuntos de Julia (RiemannBasins.jl) ..."); flush(stdout)
const JULIA_SURFS = Vector{Any}(undef, N_JULIA)
for jj in 0:(N_JULIA-1)
    fpath = joinpath(JULIA_FRAMES_DIR, @sprintf("julia_%03d.png", jj))
    isfile(fpath) || error("No encontrado: $fpath")
    JULIA_SURFS[jj+1] = readpng(fpath)
end
# Dimensiones nativas del PNG de Julia (600×600)
const JULIA_SRC_W = 600.0
const JULIA_SRC_H = 600.0
println("  Listos."); flush(stdout)

function julia_at(t_anim::Float64)
    idx_f = t_anim / ANIM_DUR * (N_JULIA - 1)
    i0    = max(1, min(N_JULIA-1, floor(Int, idx_f) + 1))
    alpha = Float64(idx_f - (i0-1))
    return i0, alpha
end

# ══════════════════════════════════════════════════════════════════════════════
# 5. PARÁMETROS MUSICALES
# ══════════════════════════════════════════════════════════════════════════════

const A_DORIAN = [0, 2, 3, 5, 7, 9, 10]
const NOTE_ES  = ["Do","Do#","Re","Re#","Mi","Fa","Fa#","Sol","Sol#","La","La#","Si"]

midi_name(n::Int) = "$(NOTE_ES[(n%12)+1])$(n÷12-1)"

function period_base(p::Int)
    return get(Dict(1=>57, 2=>69, 3=>81, 4=>64, 5=>72), min(p,5), 57)
end

function arg_to_dorian(base::Int, ang::Float64)
    deg = floor(Int, (ang + π) / (2π) * 7) % 7
    return base + A_DORIAN[max(1, deg+1)]
end

const CHORD = Dict(
    1 => [45,52,57],   # Am
    2 => [48,55,60],   # C
    3 => [50,57,62],   # Dm
    4 => [52,57,64],   # Em
    5 => [55,62,67],   # Gm
)

function find_period_multiplier(c::ComplexF64; warmup=300, max_p=8, tol=1e-5)
    z = 0.0 + 0.0im
    for _ in 1:warmup
        z = z*z + c
        abs(z) > 1e6 && return nothing, nothing
    end
    z0 = z
    for p in 1:max_p
        zz, d = z0, 1.0+0.0im
        for _ in 1:p
            d  = 2*zz*d
            zz = zz*zz + c
        end
        abs(zz - z0) < tol && return p, d
    end
    return 0, 0.0+0.0im
end

# Precomputar recorrido musical
const N_SAMP  = 220
const SAMP_T  = collect(LinRange(0, ANIM_DUR, N_SAMP))
println("Calculando parametros dinamicos ..."); flush(stdout)

SAMP_P   = Vector{Int}(undef, N_SAMP)
SAMP_LAM = Vector{Float64}(undef, N_SAMP)
SAMP_ANG = Vector{Float64}(undef, N_SAMP)

for i in 1:N_SAMP
    cs, _, _ = c_at_anim(SAMP_T[i])
    p, lam = find_period_multiplier(cs)
    if isnothing(p) || p == 0
        p, lam = 1, 0.5+0.0im
    end
    SAMP_P[i]   = p
    SAMP_LAM[i] = abs(lam)
    SAMP_ANG[i] = angle(lam)
end

function music_at(t_anim::Float64)
    idx = clamp(round(Int, t_anim / ANIM_DUR * (N_SAMP-1) + 0.5), 1, N_SAMP)
    return SAMP_P[idx], SAMP_LAM[idx], SAMP_ANG[idx]
end

# ══════════════════════════════════════════════════════════════════════════════
# 6. GENERAR ARCHIVO MIDI (escritor binario propio, sin MIDI.jl)
# ══════════════════════════════════════════════════════════════════════════════

println("Generando eventos MIDI ..."); flush(stdout)

# Eventos: (tiempo_absoluto_s, bytes_midi)
const TICKS_PER_BEAT = 480
const TEMPO_US = round(Int, 60_000_000 / BPM)   # microseg por beat

raw_events = Tuple{Float64, Vector{UInt8}}[]    # (t_abs_s, bytes)

function push_note_on!(t, ch, note, vel)
    push!(raw_events, (t, UInt8[0x90|ch, note&0x7F, vel&0x7F]))
end
function push_note_off!(t, ch, note)
    push!(raw_events, (t, UInt8[0x80|ch, note&0x7F, 0x40]))
end

let
    prev_p        = -1
    string_active = Int[]
    piano_next    = INTRO_DUR
    dt_samp       = ANIM_DUR / (N_SAMP - 1)

    for idx in 1:N_SAMP
        ta   = SAMP_T[idx]
        tabs = ta + INTRO_DUR
        pv   = SAMP_P[idx]
        lm   = SAMP_LAM[idx]
        ang  = SAMP_ANG[idx]

        # Hi-hat (ch 9, nota 42) cada beat
        beats_step = max(1, round(Int, BEAT_S / dt_samp))
        if (idx-1) % beats_step == 0
            hv = 25 + round(Int, 8*(1-lm))
            push_note_on!(tabs,       9, 42, hv)
            push_note_off!(tabs+0.05, 9, 42)
        end

        # Cambio de periodo → kick + nuevo acorde de cuerda
        if pv != prev_p
            push_note_on!(tabs,       9, 36, 88)
            push_note_off!(tabs+0.09, 9, 36)
            for n in string_active
                push_note_off!(tabs, 1, n)
            end
            string_active = get(CHORD, min(pv,5), CHORD[1])
            for n in string_active
                push_note_on!(tabs+0.35, 1, n, 40)
            end
            prev_p = pv
        end

        # Piano (ch 0)
        if tabs >= piano_next
            base  = period_base(pv)
            note  = clamp(arg_to_dorian(base, ang), 36, 100)
            dur   = 0.22 + 1.5*lm^1.5
            vel   = clamp(42 + round(Int, 44*(1-lm)), 35, 88)
            push_note_on!(tabs,      0, note, vel)
            push_note_off!(tabs+dur, 0, note)
            if lm < 0.28 && pv >= 2
                push_note_on!(tabs+0.07,  0, min(note+12,100), max(vel-28,20))
                push_note_off!(tabs+0.32, 0, min(note+12,100))
            end
            piano_next = tabs + BEAT_S*(0.52 + 0.92*lm)
        end
    end

    # ── Pad ambiental durante las diapositivas (canal 2, Pad 1 New Age) ──
    # Programa 88 (New Age Pad) en canal 2
    push!(raw_events, (0.05, UInt8[0xC2, 88]))   # program change ch2
    push!(raw_events, (0.10, UInt8[0xB2, 7, 55])) # volume=55 (suave)
    push!(raw_events, (0.10, UInt8[0xB2, 10, 64])) # pan=centro
    # Acorde La menor (A3=57, E4=64, A4=69) — suave drone de fondo
    for (t_on, note, vel, t_dur) in [
        (0.30, 57, 32, INTRO_DUR - 0.6),   # A3
        (0.60, 64, 25, INTRO_DUR - 1.0),   # E4
        (0.90, 69, 20, INTRO_DUR - 1.4),   # A4 (octava alta, muy suave)
    ]
        push_note_on!(t_on,          2, note, vel)
        push_note_off!(t_on + t_dur, 2, note)
    end

        # Apagar cuerdas al final
    for n in string_active
        push!(raw_events, (TOTAL_DUR-0.3, UInt8[0x80|1, n&0x7F, 0x40]))
    end
end

println("  $(length(raw_events)) eventos MIDI generados."); flush(stdout)

# ── Escritor MIDI binario ─────────────────────────────────────────────────────
function vlq(n::Int)::Vector{UInt8}
    n < 0 && error("vlq negativo")
    bytes = UInt8[n & 0x7F]
    n >>= 7
    while n > 0
        pushfirst!(bytes, UInt8((n & 0x7F) | 0x80))
        n >>= 7
    end
    return bytes
end

function write_be16(io, v); write(io, UInt8((v>>8)&0xFF)); write(io, UInt8(v&0xFF)); end
function write_be32(io, v)
    for sh in (24,16,8,0); write(io, UInt8((v>>sh)&0xFF)); end
end

function write_midi_file(path, events, tpb, tempo_us)
    sort!(events, by = e -> e[1])

    # Convertir tiempos en segundos → ticks
    ticks_ev = [(round(Int, t * tpb * BPM / 60), bytes) for (t,bytes) in events]

    # Bytes del track
    trk = IOBuffer()

    # 1) Meta-evento: Set Tempo
    write(trk, vlq(0)...)       # delta = 0
    write(trk, 0xFF, 0x51, 0x03)
    write(trk, UInt8((tempo_us>>16)&0xFF))
    write(trk, UInt8((tempo_us>> 8)&0xFF))
    write(trk, UInt8( tempo_us     &0xFF))

    # 2) Program Change: ch0 = piano (prog 0), ch1 = strings (prog 48)
    for (ch, prog) in [(0, 0), (1, 48)]
        write(trk, vlq(0)...)
        write(trk, UInt8(0xC0 | ch), UInt8(prog))
    end

    # 3) Notas
    prev_tick = 0
    for (tick, bytes) in ticks_ev
        dt = tick - prev_tick
        write(trk, vlq(dt)...)
        write(trk, bytes...)
        prev_tick = tick
    end

    # End-of-track
    write(trk, vlq(0)...); write(trk, 0xFF, 0x2F, 0x00)

    trk_data = take!(trk)

    # Escribir archivo
    open(path, "w") do f
        # Header chunk
        write(f, "MThd")
        write_be32(f, 6)   # length
        write_be16(f, 0)   # format 0 (single track)
        write_be16(f, 1)   # 1 track
        write_be16(f, tpb)
        # Track chunk
        write(f, "MTrk")
        write_be32(f, length(trk_data))
        write(f, trk_data)
    end
end

write_midi_file(TMP_MID, raw_events, TICKS_PER_BEAT, TEMPO_US)
println("  MIDI guardado: $TMP_MID"); flush(stdout)

# ══════════════════════════════════════════════════════════════════════════════
# 7. SINTETIZAR AUDIO (fluidsynth CLI)
# ══════════════════════════════════════════════════════════════════════════════

if !PREVIEW_ONLY
    if isempty(SOUNDFONT)
        @warn "Soundfont no encontrado. Saltando audio."
        HAS_AUDIO = false
    elseif !isfile(FLUIDSYNTH) && isempty(Sys.which("fluidsynth"))
        @warn "fluidsynth no encontrado. Saltando audio."
        HAS_AUDIO = false
    else
        println("Sintetizando audio con fluidsynth ..."); flush(stdout)
        fs_bin = isfile(FLUIDSYNTH) ? FLUIDSYNTH : "fluidsynth"
        result = run(ignorestatus(`$fs_bin -ni $SOUNDFONT $TMP_MID -F $TMP_WAV -r $SAMPLE_RATE`))
        if isfile(TMP_WAV) && filesize(TMP_WAV) > 1000
            println("  Audio guardado: $TMP_WAV"); flush(stdout)
            HAS_AUDIO = true
        else
            @warn "fluidsynth no pudo crear el WAV. Continuando sin audio."
            HAS_AUDIO = false
        end
    end
else
    HAS_AUDIO = false
end

# ══════════════════════════════════════════════════════════════════════════════
# 8. FUNCIONES DE DIBUJO (Luxor)
# ══════════════════════════════════════════════════════════════════════════════

const INFO_Y    = 606
const BG_COLOR  = (6/255, 6/255, 15/255)
const BORDER_COL = (40/255, 55/255, 80/255)

# Punto → coordenadas Luxor (origen en centro, transformado a top-left)
# Usamos translate al inicio de cada frame para poner (0,0) en top-left.
# Todas las funciones de dibujo usan coordenadas de pixel (top-left).
toLux(x, y) = Point(x - WIDTH/2, y - HEIGHT/2)
toLux(x)    = x - WIDTH/2

function draw_text_tl(txt, x, y; size=14, bold=false, color=(1,1,1), align=:left)
    fontsize(size)
    fontface(bold ? "Arial-BoldMT" : "ArialMT")
    sethue(color...)
    textplace = align == :center ? toLux(x, y) : toLux(x, y)
    text(txt, textplace; halign=align, valign=:top)
end

# ── Slide 1: título ───────────────────────────────────────────────────────────
function render_slide1()
    Drawing(WIDTH, HEIGHT, :image)
    origin()
    background(BG_COLOR...)

    # Título
    fontsize(42); fontface("Arial-BoldMT"); sethue(1,1,1)
    text("Un viaje musical", Point(WIDTH/2-WIDTH/2, HEIGHT*0.28-HEIGHT/2); halign=:center)

    fontsize(30); fontface("ArialMT"); sethue(0.67, 0.80, 1.0)
    text("por el conjunto de Mandelbrot",
         Point(WIDTH/2-WIDTH/2, HEIGHT*0.42-HEIGHT/2); halign=:center)

    fontsize(28); fontface("ArialMT"); sethue(1.0, 0.80, 0.53)
    text("fₓ(z) = z² + c",
         Point(WIDTH/2-WIDTH/2, HEIGHT*0.56-HEIGHT/2); halign=:center)

    fontsize(18); fontface("ArialMT"); sethue(0.53, 0.87, 0.67)
    text("Iterando el punto critico  z₀ = 0",
         Point(WIDTH/2-WIDTH/2, HEIGHT*0.68-HEIGHT/2); halign=:center)

    fontsize(14); fontface("ArialMT"); sethue(0.67, 0.67, 0.80)
    text("Mapeando dinamica compleja → musica",
         Point(WIDTH/2-WIDTH/2, HEIGHT*0.79-HEIGHT/2); halign=:center)

    fontsize(10); fontface("ArialMT"); sethue(0.33, 0.40, 0.53)
    text("Conjuntos de Julia calculados con  RiemannBasins.jl  —  " *
         "L.J. Hernandez Paricio · Universidad de La Rioja",
         Point(WIDTH/2-WIDTH/2, HEIGHT*0.945-HEIGHT/2); halign=:center)

    mat = image_as_matrix()
    finish()
    return mat
end

# ── Slide 2: mapping matemático → musical ────────────────────────────────────
function render_slide2()
    Drawing(WIDTH, HEIGHT, :image)
    origin()
    background(BG_COLOR...)

    fontsize(26); fontface("Arial-BoldMT"); sethue(1,1,1)
    text("Mapping dinamico → musical",
         Point(WIDTH/2-WIDTH/2, HEIGHT*0.08-HEIGHT/2); halign=:center)

    rows = [
        (0.22, "p  (periodo del ciclo atractor)",             "→  octava del piano"),
        (0.35, "arg(λ)  (angulo del multiplicador)",      "→  grado en escala  A Dorian"),
        (0.48, "|λ| ≈ 0  (superatractor)",           "→  nota corta y brillante"),
        (0.61, "|λ| ≈ 1  (ciclo neutro/parabolico)",  "→  nota larga y ligada"),
        (0.74, "Cambio de p",                                  "→  nuevo acorde de cuerda  +  percusion"),
    ]
    for (yfrac, left, right) in rows
        ypos = HEIGHT*yfrac - HEIGHT/2
        fontsize(15); fontface("ArialMT")
        sethue(1.0, 0.80, 0.53)
        text(left,  Point(WIDTH*0.05 - WIDTH/2, ypos); halign=:left)
        sethue(0.67, 0.87, 1.0)
        text(right, Point(WIDTH*0.58 - WIDTH/2, ypos); halign=:left)
    end

    fontsize(13); fontface("ArialMT"); sethue(0.53, 0.87, 0.53)
    text("La musica comienza con el recorrido  ↓",
         Point(WIDTH/2-WIDTH/2, HEIGHT*0.88-HEIGHT/2); halign=:center)

    mat = image_as_matrix()
    finish()
    return mat
end

# ── Slide 3: mapa del recorrido ───────────────────────────────────────────────
function render_slide3()
    Drawing(WIDTH, HEIGHT, :image)
    origin()
    background(BG_COLOR...)

    # Área del mapa del Mandelbrot (con margen)
    mx0, my0, mw, mh = 80.0, 70.0, 1120.0, 600.0
    # Escalar MAND_SURF al área
    sx3 = mw / MAND_NX;  sy3 = mh / MAND_NY
    gsave()
    translate(toLux(mx0, my0))
    scale(sx3, sy3)
    placeimage(MAND_SURF, O, 1.0)
    grestore()

    # Marco
    sethue(BORDER_COL...); setline(1.5)
    rect(toLux(mx0, my0), mw, mh, :stroke)

    # Función de coordenada c → pixel en el área del slide3
    function c3px(c)
        re_min, re_max, im_min, im_max = MAND_EXT
        px = mx0 + (real(c) - re_min) / (re_max - re_min) * mw
        py = my0 + mh - (imag(c) - im_min) / (im_max - im_min) * mh
        return toLux(px, py)
    end

    # Recorrido completo
    path_pts = [c3px(c) for c in PATH_C]
    sethue(1,1,1); setopacity(0.5); setline(1.5)
    poly(path_pts, :stroke); setopacity(1.0)

    # Waypoints
    for (cw, lbl, _, _) in WAYPOINTS
        pt = c3px(cw)
        sethue(1.0, 0.24, 0.20); circle(pt, 10, :fill)
        sethue(1,1,1); setline(1.5); circle(pt, 10, :stroke)
        short = split(lbl, "  ")[1]
        dx = real(cw) > -2 ? 13 : -55
        dy = abs(imag(cw)) < 1.1 ? 8 : -18
        fontsize(10); fontface("Arial-BoldMT"); sethue(1.0, 0.88, 0.56)
        text(short, pt + Point(dx, dy))
    end

    # Título
    fontsize(17); fontface("Arial-BoldMT"); sethue(1,1,1)
    text("El recorrido por el conjunto de Mandelbrot",
         Point(WIDTH/2-WIDTH/2, HEIGHT*0.03-HEIGHT/2); halign=:center)

    mat = image_as_matrix()
    finish()
    return mat
end

# ── Slide 4: escala A Dorian e instrumentos ──────────────────────────────────
function render_slide4()
    Drawing(WIDTH, HEIGHT, :image)
    origin()
    background(BG_COLOR...)

    # Título
    fontsize(26); fontface("Arial-BoldMT"); sethue(1,1,1)
    text("La música del conjunto de Mandelbrot",
         Point(0, HEIGHT*0.06-HEIGHT/2); halign=:center)

    # ── Escala A Dorian ──────────────────────────────────────────────────
    fontsize(18); fontface("Arial-BoldMT"); sethue(0.67, 0.87, 1.0)
    text("Escala A Dorian  (arg(λ) → grado)",
         Point(0, HEIGHT*0.17-HEIGHT/2); halign=:center)

    notes   = ["La", "Si", "Do", "Re", "Mi", "Fa#", "Sol"]
    degrees = ["1°", "2°", "3°", "4°", "5°", "6°",  "7°"]
    colors7 = [(1.0,0.80,0.53),(0.80,1.0,0.53),(0.53,1.0,0.80),
               (0.53,0.80,1.0),(0.80,0.53,1.0),(1.0,0.53,0.80),(1.0,0.80,0.53)]
    xs7 = [-0.42, -0.28, -0.14, 0.00, 0.14, 0.28, 0.42]
    for (i, (note, deg, col, xf)) in enumerate(zip(notes, degrees, colors7, xs7))
        cx = xf * WIDTH
        cy = HEIGHT*0.265 - HEIGHT/2
        # caja de color de fondo
        sethue(col[1]*0.18, col[2]*0.18, col[3]*0.18)
        rect(Point(cx-36, cy-26), 72, 56, :fill)
        sethue(col...); setline(1.5)
        rect(Point(cx-36, cy-26), 72, 56, :stroke)
        # nota
        fontsize(17); fontface("Arial-BoldMT"); sethue(col...)
        text(note,  Point(cx, cy);       halign=:center)
        fontsize(11); fontface("ArialMT"); sethue(0.70, 0.78, 0.95)
        text(deg,   Point(cx, cy+22);    halign=:center)
    end

    # Separador
    sethue(0.22, 0.28, 0.42); setline(1)
    line(Point(-WIDTH/2+60, HEIGHT*0.42-HEIGHT/2),
         Point( WIDTH/2-60, HEIGHT*0.42-HEIGHT/2), :stroke)

    # ── Mapping resumido ─────────────────────────────────────────────────
    fontsize(15); fontface("Arial-BoldMT"); sethue(0.67, 0.87, 1.0)
    text("Regla de mapeo  →  notas",
         Point(0, HEIGHT*0.47-HEIGHT/2); halign=:center)

    map_rows = [
        ("p  (periodo del ciclo)",   "→  octava del piano",         (1.0, 0.80, 0.53)),
        ("arg(λ)  (ángulo λ)",       "→  grado de la escala",       (0.67, 0.87, 1.0)),
        ("|λ| ≈ 0  (superatractor)", "→  nota corta y brillante",   (0.53, 1.0, 0.80)),
        ("|λ| ≈ 1  (parabólico)",    "→  nota larga y ligada",      (1.0, 0.53, 0.80)),
    ]
    for (i, (left, right, col)) in enumerate(map_rows)
        yf = 0.535 + (i-1)*0.075
        yp = HEIGHT*yf - HEIGHT/2
        sethue(col...);  fontsize(13); fontface("ArialMT")
        text(left,  Point(-WIDTH/2+80,  yp); halign=:left)
        sethue(0.67, 0.87, 1.0)
        text(right, Point(WIDTH*0.08,   yp); halign=:left)
    end

    # Separador
    sethue(0.22, 0.28, 0.42); setline(1)
    line(Point(-WIDTH/2+60, HEIGHT*0.835-HEIGHT/2),
         Point( WIDTH/2-60, HEIGHT*0.835-HEIGHT/2), :stroke)

    # ── Instrumentos ──────────────────────────────────────────────────────
    instrs = [
        ("Piano",       "todos los puntos c del recorrido",           (1.0, 0.85, 0.50)),
        ("Cuerdas",     "entra cuando el periodo  p ≥ 2",             (0.60, 1.0, 0.70)),
        ("Percusión",   "golpe en cada cambio dinámico  (p → p')",    (1.0, 0.60, 0.60)),
    ]
    xs3 = [-0.33, 0.0, 0.33]
    for (i, (name, desc, col)) in enumerate(instrs)
        cx = xs3[i] * WIDTH
        cy = HEIGHT*0.88 - HEIGHT/2
        sethue(col...); fontsize(14); fontface("Arial-BoldMT")
        text("♩ "*name, Point(cx, cy-10); halign=:center)
        fontsize(10);  fontface("ArialMT"); sethue(0.70, 0.78, 0.95)
        text(desc,     Point(cx, cy+10); halign=:center)
    end

    fontsize(10); fontface("ArialMT"); sethue(0.33, 0.40, 0.53)
    text("Conjuntos de Julia calculados con  RiemannBasins.jl  —  " *
         "L.J. Hernandez Paricio · Universidad de La Rioja",
         Point(0, HEIGHT*0.965-HEIGHT/2); halign=:center)

    mat = image_as_matrix()
    finish()
    return mat
end

# ── Frame de animación ────────────────────────────────────────────────────────
function make_anim_frame(t_anim::Float64)
    Drawing(WIDTH, HEIGHT, :image)
    origin()
    background(BG_COLOR...)

    # ── Panel Mandelbrot (escalar MAND_SURF a MW×MH) ──────────────────────────
    sx = MW / MAND_NX;  sy = MH / MAND_NY
    gsave()
    translate(toLux(MX0, MY0))
    scale(sx, sy)
    placeimage(MAND_SURF, O, 1.0)
    grestore()

    # Recorrido hasta t_anim
    n_path = round(Int, t_anim / ANIM_DUR * (N_PATH-1))
    if n_path >= 2
        pts = [toLux(px, py) for (px, py) in PATH_PX[1:n_path+1]]
        sethue(0.82, 0.82, 0.65); setopacity(0.75); setline(2)
        poly(pts, :stroke); setopacity(1.0)
    end

    # Punto actual
    c_now, lbl, phase = c_at_anim(t_anim)
    px0, py0 = c_to_px(c_now)
    sethue(1.0, 0.235, 0.235)
    circle(toLux(px0, py0), 7, :fill)
    sethue(1,1,1); setline(2)
    circle(toLux(px0, py0), 7, :stroke)

    # Etiqueta del componente
    if !isempty(lbl)
        lx = clamp(px0+10, MX0+5, MX0+MW-120)
        ly = max(MY0+2, py0-22)
        fontsize(13); fontface("ArialMT"); sethue(1.0, 0.843, 0.392)
        text(lbl, toLux(lx, ly); valign=:top)
    end

    # Título panel Mandelbrot
    fontsize(13); fontface("ArialMT"); sethue(0.588, 0.726, 0.843)
    text("Conjunto de Mandelbrot", toLux(MX0+4, MY0+3); valign=:top)

    # Borde panel Mandelbrot
    sethue(BORDER_COL...); setline(1)
    rect(toLux(MX0, MY0), MW, MH, :stroke)

    # ── Panel Julia ───────────────────────────────────────────────────────────
    i0, alpha = julia_at(t_anim)
    sx_j = JW / JULIA_SRC_W;  sy_j = JH / JULIA_SRC_H
    gsave()
    translate(toLux(JX0, JY0))
    scale(sx_j, sy_j)
    placeimage(JULIA_SURFS[i0], O, 1.0)
    if i0 < N_JULIA && alpha > 0.04
        placeimage(JULIA_SURFS[i0+1], O, alpha)
    end
    grestore()

    p_v, lm, ang = music_at(t_anim)
    cj = c_at_anim(t_anim)[1]
    im_sign = imag(cj) >= 0 ? "+" : "-"
    julia_title = @sprintf("Julia:  c = %.3f %s %.3fi", real(cj), im_sign, abs(imag(cj)))
    fontsize(13); fontface("ArialMT"); sethue(0.588, 0.726, 0.843)
    text(julia_title, toLux(JX0+5, JY0+3); valign=:top)
    sethue(BORDER_COL...); setline(1)
    rect(toLux(JX0, JY0), JW, JH, :stroke)

    # ── Barra inferior ────────────────────────────────────────────────────────
    sethue(10/255, 10/255, 22/255)
    rect(toLux(0, INFO_Y), WIDTH, HEIGHT-INFO_Y, :fill)
    sethue(BORDER_COL...); setline(1)
    line(toLux(0, INFO_Y), toLux(WIDTH, INFO_Y), :stroke)

    base    = period_base(p_v)
    note_m  = clamp(arg_to_dorian(base, ang), 36, 100)
    info1   = @sprintf("p = %d    |λ| = %.2f    arg(λ) = %d°", p_v, lm, round(Int, rad2deg(ang)))
    info2   = "♪  $(midi_name(note_m))" * (isempty(lbl) ? "" : "    |    $lbl")

    fontsize(21); fontface("Arial-BoldMT"); sethue(0.667, 0.804, 1.0)
    text(info1, toLux(16, INFO_Y+6); valign=:top)
    sethue(1.0, 0.843, 0.353)
    text(info2, toLux(16, INFO_Y+34); valign=:top)

    fontsize(13); fontface("ArialMT"); sethue(0.353, 0.431, 0.588)
    text("Escala  A Dorian: La Si Do Re Mi Fa# Sol",
         toLux(WIDTH-298, INFO_Y+8); valign=:top)
    base_s = @sprintf("p=%d → base %s    |f_c^p'(z*)| = %.3f", p_v, midi_name(base), lm)
    text(base_s, toLux(WIDTH-298, INFO_Y+28); valign=:top)
    sethue(0.216, 0.294, 0.431)
    text("Julia sets: RiemannBasins.jl",
         toLux(WIDTH-298, INFO_Y+52); valign=:top)
    text("L.J. Hernandez Paricio · Univ. de La Rioja",
         toLux(WIDTH-298, INFO_Y+68); valign=:top)

    mat = image_as_matrix()
    finish()
    return mat
end

# ── Convertir Matrix{ARGB32} → bytes RGB24 para ffmpeg ───────────────────────
function mat_to_rgb24(mat::AbstractMatrix{ARGB32})
    h, w = size(mat)
    buf  = Vector{UInt8}(undef, h * w * 3)
    @inbounds for idx in 0:(h*w-1)
        y  = idx ÷ w + 1
        x  = idx % w + 1
        c  = mat[y, x]
        v  = c.color  # UInt32 en formato 0xAARRGGBB
        buf[3*idx+1] = (v >> 16) % UInt8
        buf[3*idx+2] = (v >> 8)  % UInt8
        buf[3*idx+3] =  v        % UInt8
    end
    return buf
end

# ══════════════════════════════════════════════════════════════════════════════
# 9. PREVIEW (si se pasa --preview)
# ══════════════════════════════════════════════════════════════════════════════

if PREVIEW_ONLY
    println("Generando frames de preview ..."); flush(stdout)
    for (name, fn) in [
        ("slide1", () -> render_slide1()),
        ("slide2", () -> render_slide2()),
        ("slide3", () -> render_slide3()),
        ("slide4", () -> render_slide4()),
        ("anim_start",   () -> make_anim_frame(0.0)),
        ("anim_mid",     () -> make_anim_frame(ANIM_DUR*0.4)),
        ("anim_late",    () -> make_anim_frame(ANIM_DUR*0.72)),
    ]
        mat  = fn()
        path = joinpath(MEDIA_DIR, "preview_$(name).png")
        # Guardar como PNG via Images.jl
        h, w = size(mat)
        img  = Array{RGB{N0f8}}(undef, h, w)
        for y in 1:h, x in 1:w
            v = mat[y,x].color
            img[y,x] = RGB{N0f8}(
                reinterpret(N0f8, (v>>16)%UInt8),
                reinterpret(N0f8, (v>>8)%UInt8),
                reinterpret(N0f8, v%UInt8))
        end
        save(path, img)
        println("  Guardado: $path"); flush(stdout)
    end
    println("Preview listo."); flush(stdout)
    exit(0)
end

# ══════════════════════════════════════════════════════════════════════════════
# 10. RENDERIZAR VÍDEO (frames → pipe ffmpeg)
# ══════════════════════════════════════════════════════════════════════════════

# Pre-renderizar diapositivas (como Matrix{ARGB32})
println("Renderizando diapositivas ..."); flush(stdout)
slide1_mat = render_slide1()
slide2_mat = render_slide2()
slide3_mat = render_slide3()
slide4_mat = render_slide4()

n1 = round(Int, INTRO_FRAMES * 0.1875)   # ~3 s slide 1
n2 = round(Int, INTRO_FRAMES * 0.1875)   # ~3 s slide 2
n3 = round(Int, INTRO_FRAMES * 0.1875)   # ~3 s slide 3
n4 = INTRO_FRAMES - n1 - n2 - n3        # ~7 s slide 4

println("  Listas."); flush(stdout)

println("Renderizando video ..."); flush(stdout)
ffmpeg_cmd = `$FFMPEG_BIN -y
    -f rawvideo -vcodec rawvideo
    -s $(WIDTH)x$(HEIGHT) -pix_fmt rgb24
    -r $FPS -i pipe:0
    -c:v libx264 -preset fast -crf 20
    -pix_fmt yuv420p -f mp4
    $(TMP_VID).part`

proc  = open(ffmpeg_cmd, "w")
t0    = time()

for fi in 0:(TOTAL_FRAMES-1)
    if fi < INTRO_FRAMES
        # Seleccionar slide
        mat = fi < n1 ? slide1_mat :
              fi < n1+n2 ? slide2_mat :
              fi < n1+n2+n3 ? slide3_mat : slide4_mat
        # Fade-in en los primeros 10 frames
        if fi < 10 && false   # (desactivado por simplicidad)
        end
    else
        t_anim = (fi - INTRO_FRAMES) / FPS
        mat    = make_anim_frame(t_anim)
    end

    write(proc, mat_to_rgb24(mat))

    if fi % (FPS*5) == 0
        el  = time() - t0
        fps_act = (fi+1) / max(el, 0.01)
        eta = (TOTAL_FRAMES-fi-1) / fps_act
        @printf("  Frame %4d/%d  (%.1f fps, ETA %.0fs)\n",
                fi+1, TOTAL_FRAMES, fps_act, eta)
        flush(stdout)
    end
end

close(proc)

if !isfile("$(TMP_VID).part") || filesize("$(TMP_VID).part") < 1000
    error("ffmpeg video falló. ¿Está ffmpeg instalado? (brew install ffmpeg)")
end
mv("$(TMP_VID).part", "$(TMP_VID).raw"; force=true)
# Aplicar faststart en pase separado (más fiable que con entrada pipe)
println("  Aplicando faststart ..."); flush(stdout)
run(ignorestatus(`$FFMPEG_BIN -y -i $(TMP_VID).raw -c copy -movflags +faststart $TMP_VID`))
if !isfile(TMP_VID) || filesize(TMP_VID) < 1000
    # Si faststart falla, usar el raw directamente
    mv("$(TMP_VID).raw", TMP_VID; force=true)
    println("  (faststart saltado, usando mp4 directo)")
end
println("  Video silencioso: $TMP_VID"); flush(stdout)

# ══════════════════════════════════════════════════════════════════════════════
# 11. COMBINAR AUDIO + VÍDEO
# ══════════════════════════════════════════════════════════════════════════════

if HAS_AUDIO
    println("Combinando audio y video ..."); flush(stdout)
    result = run(ignorestatus(`$FFMPEG_BIN -y
        -i $TMP_VID -i $TMP_WAV
        -map 0:v:0 -map 1:a:0
        -c:v copy -c:a aac -b:a 192k
        -shortest -movflags +faststart
        $OUT_VID`))
else
    # Sin audio: copiar el video silencioso
    println("(Sin audio) Copiando video ..."); flush(stdout)
    cp(TMP_VID, OUT_VID; force=true)
end

elapsed = time() - t0
sz_mb   = filesize(OUT_VID) / 1e6
@printf("\n✓ Video guardado: %s  (%.1f MB)\n", OUT_VID, sz_mb)
@printf("  Duracion: %.1fs  |  %d frames  |  %d conjuntos Julia\n",
        TOTAL_DUR, TOTAL_FRAMES, N_JULIA)
@printf("  Tiempo total: %.0fs\n", elapsed)
println()

# Resumen del mapping dinámico
println("Resumen parametros dinamicos:")
for per in sort(unique(SAMP_P))
    mask  = SAMP_P .== per
    frac  = sum(mask) / N_SAMP
    lm_m  = mean(SAMP_LAM[mask])
    @printf("  p=%d: %2.0f%%  |λ̄|=%.3f\n", per, 100*frac, lm_m)
end
