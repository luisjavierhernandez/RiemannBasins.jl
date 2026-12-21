# ──────────────────────────────────────────────────────────────────────────────
# §21  Certified cubical towers  (articles 05 and 06)
# ──────────────────────────────────────────────────────────────────────────────
#
# The cubic subdivision of S² (§15) is refined adaptively: a cell of level s is
# *certified* for an attracting fixed point a of g (g = f, or g = f^p for
# p-cycles) when every sample of the cell, together with a neighbourhood of
# chordal radius ρ₀ (so that the samples' neighbourhoods cover the cell), is
# mapped by some iterate of g inside the trapping disc of a (§7b) with a margin
# equal to `margin` × (spherical derivative of the iterate) × ρ₀.  Certified
# cells lie in the Fatou set (up to the first-order derivative estimate and
# the sampling of the trapping discs: this is a numerical certificate, not an
# interval-arithmetic proof).  The cells that are not certified at level s
# form a closed cubical complex K_s; their children are examined at level
# s+1, so K_{s0} ⊃ K_{s0+1} ⊃ …  When the Fatou set is the union of the
# basins of attracting cycles, ∩ K_s = J(f).
#
# Metric data (article 05): N_s = #cells of K_s, A_s = area(K_s), certified
# lower/upper bounds for the area of each basin.
# Topological data (article 06): β₀ and β₁ of K_s, complement components
# (Fatou side), and the persistence (ranks of the maps induced by K_m ⊂ K_n).
#
# Integer model of the cube surface at level s, n = 2^s: a cell (face, i, j)
# has centre with in-face coordinates U = 2i+1−n, V = 2j+1−n and the normal
# coordinate ±n; its vertices are the centre ±1 in the in-face coordinates.
# Faces as in `_cubic_sphere_points`: 1 (+z), 2 (−z), 3 (+x), 4 (−x),
# 5 (+y), 6 (−y).

const _CellKey = NTuple{3,Int32}                  # (face, i, j)
const _IVec    = NTuple{3,Int64}                  # integer point of the cube

const _FACE_AXIS = (3, 3, 1, 1, 2, 2)             # normal axis of each face
const _FACE_SIGN = (1, -1, 1, -1, 1, -1)
const _FACE_UV   = ((1, 2), (1, 2), (2, 3), (2, 3), (1, 3), (1, 3))

@inline function _face_point(face::Integer, u::Real, v::Real)
    face == 1 && return ( u,  v,  1.0)
    face == 2 && return ( u,  v, -1.0)
    face == 3 && return ( 1.0,  u,  v)
    face == 4 && return (-1.0,  u,  v)
    face == 5 && return ( u,  1.0,  v)
    return ( u, -1.0,  v)
end

@inline function _place(face::Integer, U::Int64, V::Int64, N::Int64)::_IVec
    a = _FACE_AXIS[face]; s = _FACE_SIGN[face] * N
    a == 3 && return (U, V, s)
    a == 1 && return (s, U, V)
    return (U, s, V)
end

_cell_centre(c::_CellKey, n::Int64) =
    _place(c[1], 2Int64(c[2]) + 1 - n, 2Int64(c[3]) + 1 - n, n)

function _cell_from_centre(P::_IVec, n::Int64)::_CellKey
    for face in 1:6
        a = _FACE_AXIS[face]
        if P[a] == _FACE_SIGN[face] * n
            iu, iv = _FACE_UV[face]
            return (Int32(face), Int32((P[iu] + n - 1) ÷ 2), Int32((P[iv] + n - 1) ÷ 2))
        end
    end
    error("not a cell centre")
end

function _cell_vertices(c::_CellKey, n::Int64)
    P = _cell_centre(c, n); iu, iv = _FACE_UV[c[1]]
    vs = _IVec[]
    for du in (-1, 1), dv in (-1, 1)
        Q = collect(P); Q[iu] += du; Q[iv] += dv
        push!(vs, (Q[1], Q[2], Q[3]))
    end
    return vs                         # order: (−,−), (−,+), (+,−), (+,+)
end

# The four edge neighbours of a cell at the same level (across cube edges too).
function _cell_neighbours(c::_CellKey, n::Int64)
    P = _cell_centre(c, n); a = _FACE_AXIS[c[1]]; iu, iv = _FACE_UV[c[1]]
    out = _CellKey[]
    for (b, δ) in ((iu, -1), (iu, 1), (iv, -1), (iv, 1))
        M = collect(P); M[b] += δ                        # edge midpoint
        if abs(M[b]) == n                                # on a cube edge
            Q = copy(M); Q[a] -= sign(P[a])              # step into the other face
        else
            Q = 2 .* M .- collect(P)
        end
        push!(out, _cell_from_centre((Q[1], Q[2], Q[3]), n))
    end
    return out
end

_cell_edges(c::_CellKey, n::Int64) = begin
    v = _cell_vertices(c, n)
    [minmax(v[1], v[2]), minmax(v[3], v[4]), minmax(v[1], v[3]), minmax(v[2], v[4])]
end

function _cell_area(c::_CellKey, s::Int)
    step = 2.0 / 2^s
    u1 = -1.0 + c[2] * step; v1 = -1.0 + c[3] * step
    return _rect_solid_angle(u1, u1 + step, v1, v1 + step)
end

_cell_children(c::_CellKey) = begin
    f, i, j = c[1], Int32(2) * c[2], Int32(2) * c[3]
    ((f, i, j), (f, i + Int32(1), j), (f, i, j + Int32(1)), (f, i + Int32(1), j + Int32(1)))
end

_cell_ancestor(c::_CellKey, k::Int) = (c[1], c[2] >> k, c[3] >> k)

function _unit(p)
    r = sqrt(p[1]^2 + p[2]^2 + p[3]^2)
    return (p[1] / r, p[2] / r, p[3] / r)
end

# Homogeneous sample points of a cell: an m×m grid including the corners.
function _cell_samples(c::_CellKey, s::Int, m::Int)
    step = 2.0 / 2^s
    u1 = -1.0 + c[2] * step; v1 = -1.0 + c[3] * step
    pts = Tuple{ComplexF64,ComplexF64}[]
    for a in 0:m-1, b in 0:m-1
        u = u1 + step * a / (m - 1); v = v1 + step * b / (m - 1)
        push!(pts, _sphere_to_homogeneous(_unit(_face_point(c[1], u, v))))
    end
    return pts
end

# Trap containing the homogeneous point with chordal margin ρ (0 if none).
function _in_trap_margin(traps::Vector{TrapDisc}, pt, ρ::Float64)
    z, t = pt
    for (k, tr) in enumerate(traps)
        tr.radius > 0 || continue
        if tr.first_chart
            abs(t) > 1e-300 || continue
            u = z / t
        else
            abs(z) > 1e-300 || continue
            u = t / z
        end
        # chordal radius ρ around u is contained in the chart disc of radius
        # ρ (1 + R²)/2 when both points lie in |u| ≤ R
        R = abs(tr.centre) + tr.radius
        abs(u - tr.centre) + ρ * (1 + R^2) / 2 < tr.radius && return k
    end
    return 0
end

# Upper estimate of the spherical derivative of g on the chordal ball B(x, r):
# maximum of g^# at x and at four points of the boundary circle (in the chart
# of x; a chordal radius r is a chart radius ≈ r (1 + |u|²)/2).
function _sph_deriv_sup(cn, cd, d, x, r::Float64)
    z, t = x
    M = _sph_deriv_hom(cn, cd, d, z, t)
    r <= 0 && return M
    if abs(t) >= abs(z)
        u = z / t; δ = r * (1 + abs2(u)) / 2
        for ω in (1.0 + 0im, 1.0im, -1.0 + 0im, -1.0im)
            M = max(M, _sph_deriv_hom(cn, cd, d, u + δ * ω, complex(1.0)))
        end
    else
        w = t / z; δ = r * (1 + abs2(w)) / 2
        for ω in (1.0 + 0im, 1.0im, -1.0 + 0im, -1.0im)
            M = max(M, _sph_deriv_hom(cn, cd, d, complex(1.0), w + δ * ω))
        end
    end
    return M
end

# Classify one cell.  Returns (k_cert, mixed): k_cert > 0 if the cell is
# certified for attractor k; mixed = true if two samples are known to lie in
# different basins (then the cell meets J).
#
# For each sample x with neighbourhood B(x, ρ₀) the radius of the image ball is
# propagated as r_{j+1} = r_j · sup_{B(x_j, r_j)} g^# (estimated by
# `_sph_deriv_sup`).  The linear propagation is only trusted while
# r_j ≤ `rcap`; the sample is certified for attractor k when x_n enters the
# trapping disc k with margin `margin` · r_n.
function _classify_cell(c::_CellKey, s::Int, traps, cn, cd, d, hpair;
                        m::Int, maxiter::Int, margin::Float64, rcap::Float64)
    pts = _cell_samples(c, s, m)
    ρ0  = (2.0 / 2^s) / ((m - 1) * sqrt(2))       # covering radius (Lemma 2.3)
    k_cert = -1; k_plain_seen = 0; mixed = false; certified = true
    for p in pts
        x = _homogeneous_normalize(p); r = ρ0
        kc = 0; kp = 0; trusted = true
        for _ in 0:maxiter
            kp == 0 && (kp = _in_trap(traps, x))
            trusted && (kc = _in_trap_margin(traps, x, margin * r))
            (kc > 0 || (!trusted && kp > 0)) && break
            if trusted
                r *= _sph_deriv_sup(cn, cd, d, x, r)
                (r > rcap || !isfinite(r)) && (trusted = false)
            end
            x = _homogeneous_normalize(_rational_function(hpair, x))
            abs(x[1]) + abs(x[2]) < 1e-300 && break
        end
        if kp > 0
            if k_plain_seen == 0
                k_plain_seen = kp
            elseif kp != k_plain_seen
                mixed = true
            end
        end
        if kc == 0
            certified = false
        elseif k_cert == -1
            k_cert = kc
        elseif kc != k_cert
            certified = false
        end
        (!certified && mixed) && break
    end
    return (certified && k_cert > 0 ? k_cert : 0, mixed)
end

"""
    CubicalTower

Result of [`cubical_tower`](@ref).  Fields:

- `num`, `den`, `period` — the map f and the period p (the tower is built for
  g = f^p, whose Julia set is J(f));
- `attractors` — attracting fixed points of g (homogeneous), with `traps`;
- `levels` — the levels s₀, …, s_max;
- `cells[ℓ]` — the cells `(face, i, j)` of K_s for `s = levels[ℓ]`;
- `mixed[ℓ]` — `true` for cells with samples in two different basins
  (certainly meeting J);
- `certified_area[ℓ, k]` — total area of the cells certified for attractor
  `k` up to level `levels[ℓ]` (a lower bound for the area of its basin);
- `leaves` — certified cells as `(level, cell, k)`, in order of certification;
- `certificate` — `:numerical` or `:rigorous` (see [`cubical_tower`](@ref));
- `parabolic` — verified parabolic petals (rigorous certificate only).  Each
  parabolic point with m attracting directions adds m entries to `attractors`
  (the point, repeated) and m columns to `certified_area`, one per petal,
  after those of the trapping discs.
"""
struct CubicalTower
    num            :: Vector{ComplexF64}
    den            :: Vector{ComplexF64}
    period         :: Int
    attractors     :: Vector{Tuple{ComplexF64,ComplexF64}}
    traps          :: Vector{TrapDisc}
    levels         :: Vector{Int}
    cells          :: Vector{Vector{_CellKey}}
    mixed          :: Vector{BitVector}
    certified_area :: Matrix{Float64}
    leaves         :: Vector{Tuple{Int,_CellKey,Int}}
    certificate    :: Symbol
    parabolic      :: Vector{Any}
    siegel         :: Vector{Any}
    hermans        :: Vector{Any}
end

# Hooks of the rigorous certificate, implemented in the IntervalArithmetic
# extension (ext/RiemannBasinsIntervalExt.jl).
function _rigorous_setup(args...)
    error("certificate = :rigorous needs IntervalArithmetic.jl: run `using IntervalArithmetic` first")
end
function _rigorous_classify end
function _rigorous_cell_area end
function _rigorous_parabolic(args...)
    error("parabolic points need certificate = :rigorous and IntervalArithmetic.jl: run `using IntervalArithmetic` first")
end
function _rigorous_siegel(args...)
    error("Siegel disc certificate needs certificate = :rigorous and IntervalArithmetic.jl: run `using IntervalArithmetic` first")
end
function _rigorous_herman(args...)
    error("Herman ring certificate needs certificate = :rigorous and IntervalArithmetic.jl: run `using IntervalArithmetic` first")
end

"""
    cubical_tower(num, den; levels=8, s0=2, period=1, samples=3,
                  maxiter=200, margin=2.0, rcap=0.5,
                  certificate=:numerical, subcells=4, parabolic=nothing, siegel=nothing, herman=nothing) -> CubicalTower

Certified cubical tower K_{s0} ⊃ … ⊃ K_{s_max} (`s_max = levels`) approximating
the Julia set of `f = num/den` from outside.  The attractors are the attracting
fixed points of `g = f^period` (∞ included); every cell all of whose
`samples × samples` sample points (corners included), with a neighbourhood
covering the cell, enter a trapping disc of the same attractor within
`maxiter` iterations of g, with margin `margin × r_n`, is certified and not
refined.  Here r_n is the radius of the image of the sample's neighbourhood,
propagated with an upper estimate of the spherical derivative on the current
ball; the propagation is trusted only while r_n ≤ `rcap`.  `K_s` consists of the remaining cells.

Default `rcap = 0.5` (version 1.2).  Version 1.1 used `rcap = 0.05`, which
left K_s up to three times thicker than the cells that meet J; pass
`rcap = 0.05` to reproduce results obtained with it.  Larger values do not
change the tower once r_n is limited by the size of the trapping discs.

**Rigorous certificate.**  With `certificate = :rigorous` (after
`using IntervalArithmetic`) the classification is a computer-assisted proof.
Every set is enclosed by a disc in one of the two charts u = z/t, w = t/z; the
image of a disc under f is enclosed with interval arithmetic (Taylor
coefficients at the centre, centred form), and g = f^p is followed by applying
f p times, so the coefficients of g are never rounded.  Around each attracting
fixed point of g a disc T with g(T) ⊂ int T is verified (Schwarz–Pick: every
orbit that enters T converges to the fixed point).  Each cell is split into
`subcells × subcells` squares enclosed exactly; it is certified when all of
them are mapped into the same trap within `maxiter` iterations of g, with
radii at most `rcap` (chart units).  Then every certified cell lies in the
basin of its attractor and J(f) ⊂ K_s; `certified_area` holds lower bounds of
the basin areas (solid angles evaluated with intervals, sums rounded down),
while `mixed` (cells meeting J, used for `N_mixed`) still comes from the
numerical test with `samples` and `margin`.  The statements are about the map with
the given (floating-point) coefficients.  For Newton's method on z³ − 1 at
level 8 this costs about 3 times the numerical certificate, with about 13 %
more cells in K_s.

**Parabolic points.**  With `certificate = :rigorous`, `parabolic` lists fixed
points z₀ of g = f^p (finite, given exactly, e.g. `[1//2]`) with g′(z₀) = 1.
The coefficients of f and z₀ must be exactly representable in Float64 (binary
fractions such as `0.25`, integers, or `Rational`s with power-of-two
denominators).  g(z₀) = z₀ and g′(z₀) = 1 are checked in exact rational
arithmetic; writing g(z₀ + u) = z₀ + u + a u^(m+1) + O(u^(m+2)), a region
{Re w > W₀} in the coordinate w = −1/(m a u^m) (m petals) is verified to be
mapped into itself with Re w increasing by at least 1/2 per step (bound of the
remainder from exact Taylor coefficients, with intervals).  Cells mapped into
a petal lie in the parabolic basin of z₀ and are certified; each petal has its
own column in `certified_area`.  Example: the cauliflower
`cubical_tower([0.25, 0, 1], [1, 0, 0]; certificate = :rigorous, parabolic = [0.5])`.

Hypothesis for `∩ K_s = J(f)`: the Fatou set is the union of the basins of
attracting cycles of period dividing `period` (no parabolic basins, Siegel
discs [unless `siegel` is provided], or Herman rings [unless `herman` is provided]).
The certificate is numerical (first-order derivative bound, sampled trapping discs).

See [`tower_summary`](@ref), [`tower_betti`](@ref), [`tower_persistence`](@ref).
"""
function cubical_tower(num::AbstractVector, den::AbstractVector;
                       levels::Int = 8, s0::Int = 2, period::Int = 1,
                       samples::Int = 3, maxiter::Int = 200,
                       margin::Float64 = 2.0, rcap::Float64 = 0.5,
                       certificate::Symbol = :numerical, subcells::Int = 4,
                       parabolic = nothing, siegel = nothing, herman = nothing)
    s0 >= 0 && levels >= s0 || throw(ArgumentError("need 0 ≤ s0 ≤ levels"))
    certificate in (:numerical, :rigorous) ||
        throw(ArgumentError("certificate must be :numerical or :rigorous"))
    subcells >= 1 || throw(ArgumentError("subcells must be ≥ 1"))
    samples >= 2 || throw(ArgumentError("samples must be ≥ 2"))
    cn0, cd0, _ = _pad_pair(ComplexF64.(num), ComplexF64.(den))
    cn, cd = period == 1 ? (cn0, cd0) : _rational_iterate(cn0, cd0, period)
    cn, cd, d = _pad_pair(cn, cd)
    hpair = _pair_of_functions(cn, cd)
    _, infixed, finitelist = fixed_points(cn, cd)
    cand = Tuple{ComplexF64,ComplexF64}[finitelist...]
    infixed && push!(cand, (complex(1.0), complex(0.0)))
    alltraps = _trapping_discs(cn, cd, cand)
    keep  = [tr.radius > 0 for tr in alltraps]
    atts  = cand[keep]; traps = alltraps[keep]
    rig = certificate === :rigorous
    par  = parabolic === nothing ? Any[] : collect(parabolic)
    sieg = siegel    === nothing ? Any[] : collect(siegel)
    herm = herman    === nothing ? Any[] : collect(herman)
    !isempty(par) && !rig &&
        throw(ArgumentError("parabolic points need certificate = :rigorous"))
    !isempty(sieg) && !rig &&
        throw(ArgumentError("Siegel disc certificate needs certificate = :rigorous"))
    !isempty(herm) && !rig &&
        throw(ArgumentError("Herman ring certificate needs certificate = :rigorous"))
    isempty(traps) && isempty(par) && isempty(sieg) &&
        throw(ArgumentError("g = f^$period has no attracting fixed point"))
    R = nothing
    ntraps  = traps                      # numerical traps (for `mixed`)
    petals  = Any[]; siegels = Any[]; hermans = Any[]
    if rig
        R = _rigorous_setup(cn0, cd0, period, atts)
        atts = atts[R.keep]; traps = R.traps
        if !isempty(par)
            PP = _rigorous_parabolic(num, den, period, par)
            petals = PP.petals; atts = vcat(atts, PP.atts)
        end
        if !isempty(sieg)
            SS = _rigorous_siegel(R.data.m, period, sieg)
            siegels = SS.siegels; atts = vcat(atts, SS.atts)
        end
        if !isempty(herm)
            HH = _rigorous_herman(R.data, period, herm)
            hermans = HH.hermans; atts = vcat(atts, HH.atts)
        end
    end
    ncol = length(atts)                  # trapping discs, then petals, then Siegel discs

    lv = collect(s0:levels)
    cells = Vector{Vector{_CellKey}}(); mixedv = Vector{BitVector}()
    carea = zeros(length(lv), ncol)
    leaves = Tuple{Int,_CellKey,Int}[]
    n0 = 2^s0
    current = [(Int32(f), Int32(i), Int32(j)) for f in 1:6 for j in 0:n0-1 for i in 0:n0-1]
    acc = zeros(ncol)
    for (ℓ, s) in enumerate(lv)
        res = Vector{Tuple{Int,Bool}}(undef, length(current))
        Threads.@threads for q in eachindex(current)
            if rig
                kr = _rigorous_classify(R.data, current[q], s; subcells = subcells,
                                       maxiter = maxiter, rcap = rcap,
                                       petals = petals, siegels = siegels,
                                       hermans = hermans)
                # `mixed` (cells meeting J) still comes from the numerical test
                res[q] = kr > 0 ? (kr, false) :
                    (0, _classify_cell(current[q], s, ntraps, cn, cd, d, hpair;
                                       m = samples, maxiter = maxiter, margin = margin,
                                       rcap = rcap)[2])
            else
                res[q] = _classify_cell(current[q], s, traps, cn, cd, d, hpair;
                                        m = samples, maxiter = maxiter, margin = margin,
                                        rcap = rcap)
            end
        end
        K = _CellKey[]; M = BitVector()
        for (q, c) in enumerate(current)
            k, mx = res[q]
            if k > 0
                # rigorous: lower bound of the solid angle, sum rounded down
                acc[k] = rig ? prevfloat(acc[k] + _rigorous_cell_area(c, s)) :
                               acc[k] + _cell_area(c, s)
                push!(leaves, (s, c, k))
            else
                push!(K, c); push!(M, mx)
            end
        end
        carea[ℓ, :] .= acc
        push!(cells, K); push!(mixedv, M)
        s < levels && (current = [ch for c in K for ch in _cell_children(c)])
    end
    return CubicalTower(cn0, cd0, period, atts, traps, lv, cells, mixedv, carea, leaves,
                        certificate, petals, siegels, hermans)
end

"""
    tower_summary(T::CubicalTower) -> NamedTuple

Metric data of the tower, one entry per level:
`levels`, `N` (cells of K_s), `N_mixed` (cells certainly meeting J),
`area` (A_s = area of K_s), `alpha` (estimates log₂(A_s/A_{s+1}) of the
uncertainty exponent, `NaN` for the last level), `dim` (estimates
log₂(N_{s+1}/N_s) of the box dimension), `dim_mixed` (the same from the cells
certainly meeting J, N_mixed ≤ N_s(J) ≤ N, usually much more stable), and `basin_lower`, `basin_upper`
(matrices level × attractor of certified bounds for the basin areas).
"""
function tower_summary(T::CubicalTower)
    L = length(T.levels)
    N = [length(c) for c in T.cells]
    Nm = [count(m) for m in T.mixed]
    A = [sum((_cell_area(c, s) for c in T.cells[ℓ]); init = 0.0)
         for (ℓ, s) in enumerate(T.levels)]
    α = [ℓ < L && A[ℓ+1] > 0 ? log2(A[ℓ] / A[ℓ+1]) : NaN for ℓ in 1:L]
    dimest = [ℓ < L && N[ℓ] > 0 ? log2(N[ℓ+1] / N[ℓ]) : NaN for ℓ in 1:L]
    dimmix = [ℓ < L && Nm[ℓ] > 0 && Nm[ℓ+1] > 0 ? log2(Nm[ℓ+1] / Nm[ℓ]) : NaN for ℓ in 1:L]
    lower = T.certified_area
    total = sum(lower; dims = 2)
    upper = similar(lower)
    for k in axes(lower, 2)
        upper[:, k] .= 4π .- (total .- lower[:, k])
        # rigorous towers: round the upper bounds up (a few ulps suffice)
        T.certificate === :rigorous && (upper[:, k] .= nextfloat.(upper[:, k], 64))
    end
    return (levels = T.levels, N = N, N_mixed = Nm, area = A, alpha = α,
            dim = dimest, dim_mixed = dimmix, basin_lower = lower, basin_upper = upper)
end

# ---- union–find ---------------------------------------------------------------
function _uf_find!(p::Vector{Int}, x::Int)
    while p[x] != x
        p[x] = p[p[x]]; x = p[x]
    end
    return x
end
function _uf_union!(p::Vector{Int}, a::Int, b::Int)
    ra = _uf_find!(p, a); rb = _uf_find!(p, b)
    ra != rb && (p[ra] = rb)
    return nothing
end

# Component labels (1..β₀) of the closed complex formed by `cells` at level s.
function _complex_components(cells::Vector{_CellKey}, s::Int)
    n = Int64(2)^s
    p = collect(1:length(cells))
    owner = Dict{_IVec,Int}()
    for (q, c) in enumerate(cells), v in _cell_vertices(c, n)
        r = get(owner, v, 0)
        r == 0 ? (owner[v] = q) : _uf_union!(p, q, r)
    end
    roots = [_uf_find!(p, q) for q in eachindex(cells)]
    ids = Dict{Int,Int}(); lab = similar(roots)
    for q in eachindex(roots)
        lab[q] = get!(ids, roots[q], length(ids) + 1)
    end
    return lab, length(ids)
end

"""
    tower_betti(T::CubicalTower) -> NamedTuple

Betti numbers of each K_s (field coefficients): `beta0` (components, by
union–find over shared vertices), `beta1` from the Euler characteristic
χ = V − E + F, `beta1_dual` = (components of S² ∖ K_s) − 1 by Alexander
duality (computed from the certified cells; must agree with `beta1`), and
`fatou_components` = components of S² ∖ K_s.
"""
function tower_betti(T::CubicalTower)
    b0 = Int[]; b1 = Int[]; chi = Int[]
    for (ℓ, s) in enumerate(T.levels)
        K = T.cells[ℓ]; n = Int64(2)^s
        if isempty(K)
            push!(b0, 0); push!(b1, 0); push!(chi, 0); continue
        end
        _, c0 = _complex_components(K, s)
        V = Set{_IVec}(); E = Set{Tuple{_IVec,_IVec}}()
        for c in K
            union!(V, _cell_vertices(c, n)); union!(E, _cell_edges(c, n))
        end
        χ = length(V) - length(E) + length(K)
        β2 = length(K) == 6 * 4^s ? 1 : 0
        push!(b0, c0); push!(chi, χ); push!(b1, c0 + β2 - χ)
    end
    comps = _fatou_components(T)
    b1d = [isempty(T.cells[ℓ]) ? 0 : max(comps[ℓ] - 1, 0) for ℓ in eachindex(T.levels)]
    return (levels = T.levels, beta0 = b0, beta1 = b1, euler = chi,
            beta1_dual = b1d, fatou_components = comps)
end

# Incremental union–find over the certified leaves (cells of different sizes),
# joined across shared edges.  `snapshots[ℓ]` = number of components of
# S² ∖ K_s after processing level `levels[ℓ]`; with `reps = true` also returns,
# per level, the root (at the end of that level) of every leaf certified so far.
function _fatou_uf(T::CubicalTower)
    leafid = Dict{Tuple{Int,_CellKey},Int}()
    p = Int[]
    s0 = first(T.levels)
    per_level = Vector{UnitRange{Int}}()
    snapshots = Int[]
    ncomp = 0
    q = 0
    for (ℓ, s) in enumerate(T.levels)
        first_q = q + 1
        while q < length(T.leaves) && T.leaves[q+1][1] == s
            q += 1
            push!(p, q); ncomp += 1
            leafid[(s, T.leaves[q][2])] = q
        end
        n = Int64(2)^s
        for r in first_q:q
            c = T.leaves[r][2]
            for nb in _cell_neighbours(c, n)
                for k in 0:(s - s0)
                    id = get(leafid, (s - k, _cell_ancestor(nb, k)), 0)
                    if id != 0
                        ra = _uf_find!(p, r); rb = _uf_find!(p, id)
                        if ra != rb
                            p[ra] = rb; ncomp -= 1
                        end
                        break
                    end
                end
            end
        end
        push!(per_level, first_q:q); push!(snapshots, ncomp)
    end
    return p, per_level, snapshots
end

_fatou_components(T::CubicalTower) = _fatou_uf(T)[3]

"""
    tower_persistence(T::CubicalTower) -> NamedTuple

Ranks of the maps induced by the inclusions K_m ⊂ K_n (n ≤ m, indices into
`T.levels`):

- `rank0[n, m]` = rank of H₀(K_m) → H₀(K_n) (components of K_n that meet K_m);
- `rank1[n, m]` = rank of Ȟ¹(K_n) → Ȟ¹(K_m), computed by Alexander duality as
  (components of S² ∖ K_m that contain a component of S² ∖ K_n) − 1.

For n fixed and m → ∞ these are the ranks of the images that define the
Čech invariants of J (pro-groups / persistence of the tower).
"""
function tower_persistence(T::CubicalTower)
    L = length(T.levels)
    labs = [(_complex_components(T.cells[ℓ], T.levels[ℓ])) for ℓ in 1:L]
    rank0 = zeros(Int, L, L)
    for n in 1:L, m in n:L
        isempty(T.cells[m]) && continue
        k = T.levels[m] - T.levels[n]
        idx = Dict(c => q for (q, c) in enumerate(T.cells[n]))
        seen = Set{Int}()
        for c in T.cells[m]
            push!(seen, labs[n][1][idx[_cell_ancestor(c, k)]])
        end
        rank0[n, m] = length(seen)
    end
    # H¹ via complements: replay the union–find, recording representatives.
    rank1 = zeros(Int, L, L)
    reps = Vector{Vector{Int}}(undef, L)       # one leaf per component at level n
    p_final, per_level, _ = _fatou_uf(T)
    # roots at the end of each level: replay incrementally
    leafid = Dict{Tuple{Int,_CellKey},Int}(); p = Int[]; s0 = first(T.levels)
    roots_at = Vector{Vector{Int}}(undef, L)
    for (ℓ, s) in enumerate(T.levels)
        rng = per_level[ℓ]; n = Int64(2)^s
        for r in rng
            push!(p, r); leafid[(s, T.leaves[r][2])] = r
        end
        for r in rng, nb in _cell_neighbours(T.leaves[r][2], n)
            for k in 0:(s - s0)
                id = get(leafid, (s - k, _cell_ancestor(nb, k)), 0)
                id != 0 && (_uf_union!(p, r, id); break)
            end
        end
        roots_at[ℓ] = [_uf_find!(p, r) for r in eachindex(p)]
        # one representative leaf per component at this level
        firstleaf = Dict{Int,Int}()
        for r in eachindex(p)
            get!(firstleaf, roots_at[ℓ][r], r)
        end
        reps[ℓ] = collect(values(firstleaf))
    end
    for n in 1:L, m in n:L
        (isempty(T.cells[n]) || isempty(T.cells[m]) || isempty(reps[n])) && continue
        img = Set(roots_at[m][r] for r in reps[n])
        rank1[n, m] = max(length(img) - 1, 0)
    end
    return (levels = T.levels, rank0 = rank0, rank1 = rank1)
end

export CubicalTower, cubical_tower, tower_summary, tower_betti, tower_persistence


# ──────────────────────────────────────────────────────────────────────────────
# §21b  Uncertainty fraction by random pairs on the sphere (article 05, A2)
# ──────────────────────────────────────────────────────────────────────────────
#
# Grebogi–McDonald–Ott–Yorke: a pair of initial conditions at distance ε is
# "uncertain" when its two points end in different basins.  On S² we draw the
# first point x uniformly for the spherical (Haar) measure, a unit tangent
# direction uniformly at random, and the second point x' on the great circle
# through x in that direction at chordal distance ε.  The fraction f(ε) of
# uncertain pairs scales like ε^α, with α the uncertainty exponent.

# Small self-contained generator (SplitMix64) so that the sampled pairs do not
# depend on the version of Julia's default RNG and no dependency is added.
mutable struct _SplitMix
    s::UInt64
end
function _next!(g::_SplitMix)
    g.s += 0x9e3779b97f4a7c15
    z = g.s
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end
_unif(g::_SplitMix) = ((_next!(g) >> 11) + 0.5) * 2.0^-53        # (0, 1)
function _gauss3(g::_SplitMix)                                    # Box–Muller
    a = sqrt(-2log(_unif(g))); b = sqrt(-2log(_unif(g)))
    θ1 = 2π * _unif(g); θ2 = 2π * _unif(g)
    return (a * cos(θ1), a * sin(θ1), b * cos(θ2))
end

# Point of S² at chordal distance ε from x along a random great circle.
function _random_pair(rng::_SplitMix, ε::Float64)
    v = collect(_gauss3(rng)); x = v ./ sqrt(sum(abs2, v))
    w = collect(_gauss3(rng)); w .-= (w' * x) .* x; t = w ./ sqrt(sum(abs2, w))
    θ = 2 * asin(clamp(ε / 2, 0.0, 1.0))
    y = cos(θ) .* x .+ sin(θ) .* t
    return (x[1], x[2], x[3]), (y[1], y[2], y[3])
end

"""
    uncertainty_fraction(num, den; eps = [2.0^-k for k in 3:12], npairs = 20_000,
                         seed = 1, iter = 300, aproxprecision = 8,
                         iterprecision = 8, stopping = :certified, fit = nothing)
                         -> NamedTuple

Fraction of ε-uncertain pairs of the basins of `f = num/den` on the Riemann
sphere (Grebogi, McDonald, Ott and Yorke).  For each ε in `eps`, `npairs`
pairs (x, x′) are drawn with x uniform on S² (spherical measure) and x′ at
chordal distance ε from x in a uniformly random direction; a pair is
uncertain when x and x′ are classified into different basins (attracting
fixed points of `f`, ∞ included; non-converged points count as a class of
their own).  The classification is that of [`basin_sphere_data`](@ref)
(`stopping = :certified` uses trapping discs).

Returns `(eps, fraction, uncertain, npairs, alpha, alpha_se)`, where `alpha` is
the least-squares slope of log f(ε) against log ε over the indices `fit`
(default: all ε with at least 30 uncertain pairs) and `alpha_se` its standard
error.  For maps whose Fatou set is the union of at least two basins,
f(ε) ≤ U_J(ε) (article 05, Section 3), so `alpha` estimates 2 − dim_B J.
"""
function uncertainty_fraction(num::AbstractVector, den::AbstractVector;
                              eps::AbstractVector{<:Real} = [2.0^-k for k in 3:12],
                              npairs::Int = 20_000, seed::Integer = 1,
                              iter::Int = 300, aproxprecision::Int = 8,
                              iterprecision::Int = 8,
                              stopping::Symbol = :certified,
                              fit = nothing)
    cnum = ComplexF64.(num); cden = ComplexF64.(den)
    hpair = _pair_of_functions(cnum, cden)
    _, _, finitelist = fixed_points(cnum, cden, aproxprecision)
    fp_list = Vector{Tuple{Complex{Float64},Complex{Float64}}}(finitelist)
    push!(fp_list, (complex(1.0), complex(0.0)))
    traps = _traps_for(stopping, cnum, cden, fp_list)
    classify(p) = max(0, _position_iteration(fp_list, aproxprecision, iterprecision,
                                             _sphere_to_homogeneous(p), hpair, iter;
                                             traps = traps)[1])
    ne = length(eps)
    unc = zeros(Int, ne)
    for (k, ε) in enumerate(eps)
        # fixed-size chunks, each with its own seed: results do not depend on
        # the number of threads
        chunks = collect(Iterators.partition(1:npairs, 4096))
        counts = zeros(Int, length(chunks))
        Threads.@threads for c in eachindex(chunks)
            rng = _SplitMix(UInt64(hash((seed, k, c))))
            n = 0
            for _ in chunks[c]
                x, y = _random_pair(rng, Float64(ε))
                n += classify(x) != classify(y)
            end
            counts[c] = n
        end
        unc[k] = sum(counts)
    end
    frac = unc ./ npairs
    idx = fit === nothing ? findall(>=(30), unc) : collect(fit)
    α, se = NaN, NaN
    if length(idx) >= 3
        X = log.(Float64.(eps[idx])); Y = log.(frac[idx])
        A = [ones(length(X)) X]
        β = A \ Y
        r = Y .- A * β
        σ2 = sum(abs2, r) / (length(X) - 2)
        se = sqrt(σ2 / sum(abs2, X .- sum(X) / length(X)))
        α = β[2]
    end
    return (eps = collect(Float64.(eps)), fraction = frac, uncertain = unc,
            npairs = npairs, alpha = α, alpha_se = se)
end

export uncertainty_fraction

# ──────────────────────────────────────────────────────────────────────────────
# §21c  First Betti number of each component of K_s, with a persistence filter
#       (article 06)
# ──────────────────────────────────────────────────────────────────────────────
#
# For a component C of K_s, Alexander duality on S² gives
#     β₁(C) = (number of components of S² ∖ C) − 1.
# S² ∖ C is the union of the certified (Fatou) leaves and of the other
# components of K_s; its components are computed on the small graph whose
# nodes are the Fatou components of S² ∖ K_s and the components of K_s, with
# an edge when a cell of K_s shares an edge with a certified leaf.
#
# Persistence filter: a component of S² ∖ C is counted as *persistent* when it
# contains a leaf certified at level ≤ `persist`.  Holes that are not
# persistent are small Fatou patches certified late, which merge or disappear
# when the tower is refined.

"""
    tower_component_betti(T::CubicalTower; level = last(T.levels),
                          persist = level - 3) -> NamedTuple

First Betti number of each connected component of `K_level`, by Alexander
duality, with a persistence filter.  For each component C:

- `beta1[i]`: β₁(C) = (components of S² ∖ C) − 1;
- `beta1_persistent[i]`: the same count restricted to the components of
  S² ∖ C that contain a cell certified as Fatou at level ≤ `persist`, minus 1.

Components are sorted by decreasing number of cells (`cells`).  For a
Cantor set of circles (McMullen maps z^q + λ/z^p) every resolved component
has `beta1_persistent == 1`; for a connected Julia set with k persistent
Fatou components it is k − 1.  `persist` must be a level of the tower; the
filter is meaningful when `persist` is a few levels below `level`.
"""
function tower_component_betti(T::CubicalTower; level::Int = last(T.levels),
                               persist::Int = level - 3)
    ℓ = findfirst(==(level), T.levels)
    ℓ === nothing && throw(ArgumentError("level $level is not in the tower"))
    persist in T.levels || throw(ArgumentError("persist = $persist is not a level of the tower"))
    persist <= level || throw(ArgumentError("persist must be ≤ level"))
    s = level; n = Int64(2)^s; s0 = first(T.levels)
    K = T.cells[ℓ]
    isempty(K) && return (level = s, persist = persist, ncomp = 0, cells = Int[],
                          beta1 = Int[], beta1_persistent = Int[])
    lab, nc = _complex_components(K, s)
    kidx = Dict{_CellKey,Int}(c => q for (q, c) in enumerate(K))

    # Fatou components of S² ∖ K_s: union–find over the leaves up to level s
    nleaf = 0
    while nleaf < length(T.leaves) && T.leaves[nleaf+1][1] <= s
        nleaf += 1
    end
    p = collect(1:nleaf)
    leafid = Dict{Tuple{Int,_CellKey},Int}()
    for r in 1:nleaf
        leafid[(T.leaves[r][1], T.leaves[r][2])] = r
    end
    findleaf(c) = begin
        for k in 0:(s - s0)
            id = get(leafid, (s - k, _cell_ancestor(c, k)), 0)
            id != 0 && return id
        end
        0
    end
    for r in 1:nleaf
        sr = T.leaves[r][1]; nr = Int64(2)^sr
        for nb in _cell_neighbours(T.leaves[r][2], nr)
            for k in 0:(sr - s0)
                id = get(leafid, (sr - k, _cell_ancestor(nb, k)), 0)
                id != 0 && (_uf_union!(p, r, id); break)
            end
        end
    end
    fid = Dict{Int,Int}()
    froot(r) = get!(fid, _uf_find!(p, r), length(fid) + 1)
    for r in 1:nleaf
        froot(r)
    end
    nf = length(fid)
    pers = falses(nf)
    for r in 1:nleaf
        T.leaves[r][1] <= persist && (pers[froot(r)] = true)
    end

    # Edges Fatou component — component of K_s
    edges = Set{Tuple{Int,Int}}()
    for (q, c) in enumerate(K), nb in _cell_neighbours(c, n)
        haskey(kidx, nb) && continue
        r = findleaf(nb)
        r == 0 && continue
        push!(edges, (froot(r), lab[q]))
    end

    sizes = zeros(Int, nc)
    for q in eachindex(lab)
        sizes[lab[q]] += 1
    end
    b1 = zeros(Int, nc); b1p = zeros(Int, nc)
    for C in 1:nc
        g = collect(1:(nf + nc))            # nodes: Fatou 1..nf, K-components nf+1..
        for (f, c) in edges
            c == C && continue
            _uf_union!(g, f, nf + c)
        end
        rts = Set{Int}()
        for v in 1:(nf + nc)
            v == nf + C && continue
            push!(rts, _uf_find!(g, v))
        end
        prt = Set{Int}(_uf_find!(g, f) for f in 1:nf if pers[f])
        b1[C] = length(rts) - 1
        b1p[C] = max(length(prt) - 1, 0)
    end
    ord = sortperm(sizes; rev = true)
    return (level = s, persist = persist, ncomp = nc, cells = sizes[ord],
            beta1 = b1[ord], beta1_persistent = b1p[ord])
end

export tower_component_betti

# ──────────────────────────────────────────────────────────────────────────────
# §21d  Pictures of the tower on the sphere (rendered by the Makie extension)
# ──────────────────────────────────────────────────────────────────────────────

# Corners on the unit sphere of the sub-squares of a cell of level `l`, each
# side divided into 2^r parts (r chosen so that large cells follow the sphere).
function _cell_quads!(out::Vector{NTuple{4,NTuple{3,Float64}}}, c::_CellKey, l::Int, r::Int)
    step = 2.0 / 2^l; q = 2^r; h = step / q
    u0 = -1.0 + c[2] * step; v0 = -1.0 + c[3] * step
    P(u, v) = _unit(_face_point(c[1], u, v))
    for a in 0:q-1, b in 0:q-1
        u = u0 + a * h; v = v0 + b * h
        push!(out, (P(u, v), P(u + h, v), P(u + h, v + h), P(u, v + h)))
    end
    return out
end

"""
    _tower_quads(T, s; refine_to = 6) -> (quads, kind, label, cellid)

Geometry of the picture of level `s` of the tower `T`: the certified leaves
of level ≤ s (`kind = 1`, `label` = attractor) and the cells of K_s
(`kind = 0`, `label` = rank of their component, 1 = largest), as quadrilaterals
on the unit sphere.  Cells coarser than level `refine_to` are split into
sub-squares so that they follow the sphere; `cellid[q]` numbers the cell to
which quadrilateral `q` belongs (for drawing cell boundaries).
"""
function _tower_quads(T::CubicalTower, s::Int; refine_to::Int = 6)
    ℓ = findfirst(==(s), T.levels)
    ℓ === nothing && throw(ArgumentError("level $s is not in the tower"))
    quads = NTuple{4,NTuple{3,Float64}}[]; kind = Int8[]; label = Int[]; cellid = Int[]
    id = 0
    for (lv, c, k) in T.leaves
        lv <= s || continue
        id += 1; n0 = length(quads)
        _cell_quads!(quads, c, lv, max(0, refine_to - lv))
        for _ in n0+1:length(quads); push!(kind, 1); push!(label, k); push!(cellid, id); end
    end
    K = T.cells[ℓ]
    lab, nc = _complex_components(K, s)
    sizes = zeros(Int, nc); foreach(l -> sizes[l] += 1, lab)
    rank = invperm(sortperm(sizes; rev = true))
    for (q, c) in enumerate(K)
        id += 1; n0 = length(quads)
        _cell_quads!(quads, c, s, max(0, refine_to - s))
        for _ in n0+1:length(quads); push!(kind, 0); push!(label, rank[lab[q]]); push!(cellid, id); end
    end
    return quads, kind, label, cellid
end

"""
    tower_sphere_portrait(T::CubicalTower; levels = [last(T.levels)],
                          components = false, edges = true,
                          azimuth = 0.3π, elevation = 0.12π,
                          refine_to = 6, show_plot = true, savepath = "",
                          px_per_unit = 2, panel_size = 420, titles = true)

Picture of the certified cubical tower on the Riemann sphere, one panel per
level in `levels`: each certified leaf of level ≤ s in a light colour of its
basin, the cells of K_s in a dark colour (or one colour per component with
`components = true`), and, with `edges = true`, the boundaries of all cells.
Large certified cells far from J and tiny cells close to it show the
adaptivity of the tower.  Only the hemisphere facing the viewer, given by
`azimuth` and `elevation` (radians, as in `Makie.Axis3`), is drawn.

Requires a Makie backend: `using CairoMakie` for static PNG/PDF/SVG files
(no window or OpenGL needed) or `using GLMakie` for an interactive window.
Returns the `Makie.Figure`; `savepath` saves it.
"""
function tower_sphere_portrait(args...; kwargs...)
    error("""
tower_sphere_portrait requires a Makie backend.
Add  `using CairoMakie`  (static figures) or  `using GLMakie`  (interactive)
before calling this function.
""")
end

export tower_sphere_portrait

# ──────────────────────────────────────────────────────────────────────────────
# §21e  Utilities for towers: rasters in a chart, soundness test, growth
# ──────────────────────────────────────────────────────────────────────────────

# Cell of level s that contains the point x of the unit sphere (same face
# conventions as `_face_point`).
function _cell_of_point(p::NTuple{3,Float64}, s::Int)::_CellKey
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

_point_of_affine(z::ComplexF64) = begin
    r2 = abs2(z)
    (2real(z) / (1 + r2), 2imag(z) / (1 + r2), (r2 - 1) / (1 + r2))
end

"""
    tower_raster(T::CubicalTower, s = last(T.levels); chart = :affine,
                 xlims = nothing, ylims = nothing, width = 600, height = 600)
        -> NamedTuple (component, basin, xlims, ylims, ncomp)

Raster picture of level `s` of the tower in a chart of the sphere.  With
`chart = :affine` the pixel (x, y) is the point z = x + iy; with
`chart = :log` it is z = exp(y + ix), i.e. x = arg z and y = log|z| (the
natural chart for maps commuting with rotations, such as McMullen maps, whose
Julia circles become horizontal lines).  Default limits: `[-2, 2]²` for
`:affine`, `x ∈ [0, 2π]`, `y ∈ [-3, 3]` for `:log`.

`component[r, c]` is the rank of the component of K_s containing the pixel
(1 = largest, capped at 255) or 0 if the pixel lies in a certified leaf, and
`basin[r, c]` the attractor of that leaf (0 inside K_s).  Row 1 is the top of
the picture (largest y).  The matrices are `height × width`.
"""
function tower_raster(T::CubicalTower, s::Int = last(T.levels); chart::Symbol = :affine,
                      xlims = nothing, ylims = nothing, width::Int = 600, height::Int = 600)
    ℓ = findfirst(==(s), T.levels)
    ℓ === nothing && throw(ArgumentError("level $s is not in the tower"))
    chart in (:affine, :log) || throw(ArgumentError("chart must be :affine or :log"))
    xl = xlims === nothing ? (chart === :affine ? (-2.0, 2.0) : (0.0, 2π)) : Float64.(xlims)
    yl = ylims === nothing ? (chart === :affine ? (-2.0, 2.0) : (-3.0, 3.0)) : Float64.(ylims)
    K = T.cells[ℓ]
    lab, nc = _complex_components(K, s)
    sizes = zeros(Int, nc); foreach(l -> sizes[l] += 1, lab)
    rank = invperm(sortperm(sizes; rev = true))
    comp = Dict{_CellKey,UInt8}(c => UInt8(min(rank[lab[q]], 255)) for (q, c) in enumerate(K))
    leaf = Dict{Tuple{Int,_CellKey},Int}()
    for (lv, c, k) in T.leaves
        lv <= s && (leaf[(lv, c)] = k)
    end
    s0 = first(T.levels)
    C = zeros(UInt8, height, width); B = zeros(UInt8, height, width)
    Threads.@threads for r in 1:height
        y = yl[2] - (r - 0.5) / height * (yl[2] - yl[1])
        for c in 1:width
            x = xl[1] + (c - 0.5) / width * (xl[2] - xl[1])
            z = chart === :affine ? complex(x, y) : exp(complex(y, x))
            cell = _cell_of_point(_point_of_affine(z), s)
            k = get(comp, cell, 0x00)
            if k > 0
                C[r, c] = k
            else
                for d in 0:(s - s0)
                    b = get(leaf, (s - d, _cell_ancestor(cell, d)), 0)
                    b > 0 && (B[r, c] = UInt8(min(b, 255)); break)
                end
            end
        end
    end
    return (component = C, basin = B, xlims = xl, ylims = yl, ncomp = nc)
end

"""
    tower_soundness(T::CubicalTower; npts = 100_000, seed = 1, maxiter = 3000)
        -> NamedTuple (wrong, undecided, npts)

Empirical test of the numerical certificate: `npts` random points are drawn
in the certified leaves (a leaf uniformly at random, then a point uniformly
in its face coordinates) and iterated without any certificate until they
enter a trapping disc.  `wrong` counts the points that end in a basin other
than the one certified for their leaf; `undecided` those that do not reach a
trap within `maxiter` iterations.  A sound tower has `wrong == 0`.  Leaves
near J are small and numerous, so the test concentrates where errors would
occur.
"""
function tower_soundness(T::CubicalTower; npts::Int = 100_000, seed::Integer = 1,
                         maxiter::Int = 3000)
    cn, cd = T.period == 1 ? (T.num, T.den) : _rational_iterate(T.num, T.den, T.period)
    cn, cd, _ = _pad_pair(cn, cd); hpair = _pair_of_functions(cn, cd)
    L = T.leaves; isempty(L) && return (wrong = 0, undecided = 0, npts = 0)
    bad = Threads.Atomic{Int}(0); unk = Threads.Atomic{Int}(0)
    Threads.@threads for q in 1:npts
        h = hash((seed, q))
        s, c, k = L[(h % length(L)) + 1]; step = 2.0 / 2^s
        u = -1 + (c[2] + ((h >> 20) % 10007) / 10007) * step
        v = -1 + (c[3] + ((h >> 40) % 10009) / 10009) * step
        x = _homogeneous_normalize(_sphere_to_homogeneous(_unit(_face_point(c[1], u, v))))
        kk = 0
        ntr = length(T.traps)
        for _ in 1:maxiter
            kk = _in_trap(T.traps, x); kk > 0 && break
            if k > ntr                   # petal leaf: approach to the parabolic point
                z0 = T.attractors[k][1]
                abs(x[2]) > 1e-300 && abs(x[1] / x[2] - z0) < 1e-2 && (kk = k; break)
            end
            x = _homogeneous_normalize(_rational_function(hpair, x))
        end
        kk == 0 ? Threads.atomic_add!(unk, 1) : (kk != k && Threads.atomic_add!(bad, 1))
    end
    return (wrong = bad[], undecided = unk[], npts = npts)
end

"""
    tower_growth(T::CubicalTower; from = first(T.levels) + 3)
        -> NamedTuple (levels, N, N_mixed, beta0, slope_N, slope_N_mixed,
                       slope_beta0, local_N, local_beta0)

Growth exponents of the tower: least-squares slopes, over the levels
`s ≥ from`, of log₂ N_s (cells of K_s), log₂ N^mix_s (cells certainly
meeting J) and log₂ β₀(K_s), with the local slopes between consecutive
levels.  For hyperbolic maps the first two estimate dim_B J; for a Cantor set
of circles of z^n + λ/z^n, `slope_beta0` estimates log 2 / log n (article 06).
"""
function tower_growth(T::CubicalTower; from::Int = first(T.levels) + 3)
    S = tower_summary(T); B = tower_betti(T)
    lv = collect(S.levels)
    fitslope(y) = begin
        idx = findall(k -> lv[k] >= from && y[k] > 0, eachindex(lv))
        length(idx) < 2 && return NaN
        A = [ones(length(idx)) lv[idx]]
        (A \ log2.(Float64.(y[idx])))[2]
    end
    loc(y) = [y[k] > 0 && y[k+1] > 0 ? log2(y[k+1] / y[k]) : NaN for k in 1:length(y)-1]
    return (levels = lv, N = S.N, N_mixed = S.N_mixed, beta0 = B.beta0,
            slope_N = fitslope(S.N), slope_N_mixed = fitslope(S.N_mixed),
            slope_beta0 = fitslope(B.beta0),
            local_N = loc(S.N), local_beta0 = loc(B.beta0))
end

export tower_raster, tower_soundness, tower_growth

# ──────────────────────────────────────────────────────────────────────────────
# §21f  Interactive picture of the tower on the sphere (self-contained HTML)
# ──────────────────────────────────────────────────────────────────────────────

# Cells as UInt16 records (face, level, i, j, label), little endian, base64.
function _cells_b64(recs::Vector{NTuple{5,Int}})
    v = Vector{UInt16}(undef, 5 * length(recs))
    for (q, r) in enumerate(recs), k in 1:5
        v[5 * (q - 1) + k] = UInt16(r[k])
    end
    return Base64.base64encode(reinterpret(UInt8, v))
end

_rgb_js(c) = "[" * join(round.((red(c), green(c), blue(c)), digits = 4), ",") * "]"

"""
    tower_sphere_html(T::CubicalTower; levels = max(first(T.levels), last(T.levels) - 5):last(T.levels),
                      path = "tower_sphere.html", title = "Certified cubical tower",
                      refine_to = 6, lang = :en, three_dir = nothing) -> String

Writes a self-contained HTML page (Three.js, loaded from unpkg.com) with the
tower on the sphere, to be rotated and zoomed with the mouse in any browser —
no Julia needed, e.g. for talks.  A slider selects the level s among
`levels`: the certified leaves of level ≤ s are drawn in light colours of
their basins and the cells of K_s in a dark colour; check boxes switch on the
colours of the components of K_s and the cell boundaries.  The cells are
stored as integers and the geometry is built in the browser, so the file
stays small (about 10 bytes per cell).  `lang = :es` gives Spanish labels.

By default three.js r128 is loaded from unpkg.com, so the page needs internet.
For a room without network pass `three_dir`, a folder holding `three.min.js`
and `OrbitControls.js` of three.js r128 (from `npm pack three@0.128.0`:
`package/build/three.min.js`, `package/examples/js/controls/OrbitControls.js`);
both are then embedded in the page (about 630 kB more).
Returns `path`.
"""
function tower_sphere_html(T::CubicalTower;
        levels = max(first(T.levels), last(T.levels) - 5):last(T.levels),
        path::AbstractString = "tower_sphere.html",
        title::AbstractString = "Certified cubical tower",
        refine_to::Int = 6, lang::Symbol = :en, three_dir = nothing)
    levels = sort!(collect(Int, levels))
    all(in(T.levels), levels) || throw(ArgumentError("levels must be levels of the tower"))
    smax = last(levels)
    leaves = NTuple{5,Int}[(Int(c[1]), lv, Int(c[2]), Int(c[3]), k)
                           for (lv, c, k) in T.leaves if lv <= smax]
    sort!(leaves; by = r -> r[2])                    # by level, for prefix drawing
    kb64 = String[]; nK = Int[]; ncomp = Int[]
    for s in levels
        ℓ = findfirst(==(s), T.levels); K = T.cells[ℓ]
        lab, nc = _complex_components(K, s)
        sizes = zeros(Int, nc); foreach(l -> sizes[l] += 1, lab)
        rank = invperm(sortperm(sizes; rev = true))
        push!(kb64, _cells_b64([(Int(c[1]), s, Int(c[2]), Int(c[3]), min(rank[lab[q]], 65535))
                                for (q, c) in enumerate(K)]))
        push!(nK, length(K)); push!(ncomp, nc)
    end
    okabe = okabe_ito_colors()
    pal = [c for c in okabe if !(red(c) < 0.05 && green(c) < 0.05 && blue(c) < 0.05)]
    light(c) = RGB(0.55 + 0.45red(c), 0.55 + 0.45green(c), 0.55 + 0.45blue(c))
    basin = [light(pal[mod1(k, length(pal))]) for k in 1:max(1, length(T.attractors))]
    comp  = [RGB(0.7red(c), 0.7green(c), 0.7blue(c)) for c in
             (pal[mod1(k + length(T.attractors), length(pal))] for k in 1:length(pal))]
    es = lang === :es
    L = (level = es ? "nivel" : "level",
         cells = es ? "celdas de K" : "cells of K",
         comps = es ? "componentes" : "components",
         showc = es ? "colorear componentes" : "colour components",
         edges = es ? "aristas" : "cell edges",
         help  = es ? "arrastrar: girar · rueda: zoom" : "drag: rotate · wheel: zoom",
         nothree = es ? "No se pudo cargar three.js (¿sin internet?). Genera la página con three_dir = ... para incrustarlo." :
                        "three.js could not be loaded (no internet?). Write the page with three_dir = ... to embed it.")
    if three_dir === nothing
        three_tags = """<script src="https://unpkg.com/three@0.128.0/build/three.min.js"></script>
<script src="https://unpkg.com/three@0.128.0/examples/js/controls/OrbitControls.js"></script>"""
    else
        f1 = joinpath(three_dir, "three.min.js"); f2 = joinpath(three_dir, "OrbitControls.js")
        (isfile(f1) && isfile(f2)) || throw(ArgumentError("three_dir must contain three.min.js and OrbitControls.js (three.js r128)"))
        three_tags = "<script>\n" * read(f1, String) * "\n</script>\n<script>\n" * read(f2, String) * "\n</script>"
    end

    js_levels = "[" * join(levels, ",") * "]"
    js_K = "[" * join(("\"" * b * "\"" for b in kb64), ",") * "]"
    html = """
<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>$(title)</title>
<style>
 body{margin:0;overflow:hidden;background:#ffffff;font-family:Helvetica,Arial,sans-serif}
 #ui{position:absolute;top:12px;left:12px;background:rgba(255,255,255,0.88);
     padding:10px 14px;border-radius:8px;font-size:15px;line-height:1.6}
 #ui h1{font-size:17px;margin:0 0 6px 0}
 #info{color:#444}
</style></head><body>
<div id="ui"><h1>$(title)</h1>
 <label>$(L.level) s = <b id="sval"></b></label><br>
 <input type="range" id="slider" min="0" max="$(length(levels)-1)" step="1" value="$(length(levels)-1)" style="width:220px"><br>
 <label><input type="checkbox" id="ccomp"> $(L.showc)</label><br>
 <label><input type="checkbox" id="cedge" checked> $(L.edges)</label><br>
 <span id="info"></span><br><span style="color:#888;font-size:13px">$(L.help)</span>
</div>
$(three_tags)
<script>
if(typeof THREE==='undefined'||typeof THREE.OrbitControls==='undefined'){
  document.getElementById('info').innerHTML='<b style="color:#b00">$(L.nothree)</b>';
  throw new Error('three.js not loaded');}
const LEVELS = $(js_levels), NK = [$(join(nK, ","))], NCOMP = [$(join(ncomp, ","))];
const REFINE = $(refine_to);
const BASIN = [$(join(_rgb_js.(basin), ","))], COMP = [$(join(_rgb_js.(comp), ","))];
const JCOL = [0.13,0.13,0.16];
const LEAVES_B64 = "$(_cells_b64(leaves))";
const K_B64 = $(js_K);
function dec(b64){const s=atob(b64),u=new Uint8Array(s.length);
  for(let i=0;i<s.length;i++)u[i]=s.charCodeAt(i);return new Uint16Array(u.buffer);}
function fp(f,u,v){switch(f){case 1:return[u,v,1];case 2:return[u,v,-1];case 3:return[1,u,v];
  case 4:return[-1,u,v];case 5:return[u,1,v];default:return[u,-1,v];}}
function P(f,u,v){const p=fp(f,u,v),r=Math.hypot(p[0],p[1],p[2]);return[p[0]/r,p[1]/r,p[2]/r];}
// geometry of a list of cells; returns mesh data, edge data and, for each level,
// the number of indices / edge vertices up to that level (for prefix drawing)
function build(cells, colour){
  const n=cells.length/5; let nq=0;
  for(let c=0;c<n;c++){const q=1<<Math.max(0,REFINE-cells[5*c+1]);nq+=q*q;}
  const pos=new Float32Array(12*nq),col=new Float32Array(12*nq),idx=new Uint32Array(6*nq);
  let ne=0; for(let c=0;c<n;c++){ne+=4*(1<<Math.max(0,REFINE-cells[5*c+1]));}
  const epos=new Float32Array(6*ne);
  let vq=0,ve=0; const upto={}, eupto={};
  for(let c=0;c<n;c++){
    const f=cells[5*c],lv=cells[5*c+1],i=cells[5*c+2],j=cells[5*c+3],lab=cells[5*c+4];
    const q=1<<Math.max(0,REFINE-lv),st=2/(1<<lv),h=st/q,u0=-1+i*st,v0=-1+j*st;
    const rgb=colour(lab);
    for(let a=0;a<q;a++)for(let b=0;b<q;b++){
      const u=u0+a*h,v=v0+b*h,cs=[P(f,u,v),P(f,u+h,v),P(f,u+h,v+h),P(f,u,v+h)];
      for(let k=0;k<4;k++){pos.set(cs[k],12*vq+3*k);col.set(rgb,12*vq+3*k);}
      const o=4*vq,A=cs[0],B=cs[1],C=cs[2];
      const nx=(B[1]-A[1])*(C[2]-A[2])-(B[2]-A[2])*(C[1]-A[1]),ny=(B[2]-A[2])*(C[0]-A[0])-(B[0]-A[0])*(C[2]-A[2]),
            nz=(B[0]-A[0])*(C[1]-A[1])-(B[1]-A[1])*(C[0]-A[0]);
      idx.set(nx*A[0]+ny*A[1]+nz*A[2]>0?[o,o+1,o+2,o,o+2,o+3]:[o,o+2,o+1,o,o+3,o+2],6*vq); vq++;}
    for(let side=0;side<4;side++)for(let a=0;a<q;a++){
      let A,B; const t0=a*h,t1=(a+1)*h;
      if(side==0){A=[u0+t0,v0];B=[u0+t1,v0];} else if(side==1){A=[u0+st,v0+t0];B=[u0+st,v0+t1];}
      else if(side==2){A=[u0+t0,v0+st];B=[u0+t1,v0+st];} else {A=[u0,v0+t0];B=[u0,v0+t1];}
      const pa=P(f,A[0],A[1]),pb=P(f,B[0],B[1]);
      epos.set([1.002*pa[0],1.002*pa[1],1.002*pa[2],1.002*pb[0],1.002*pb[1],1.002*pb[2]],6*ve); ve++;}
    upto[lv]=6*vq; eupto[lv]=2*ve;}
  return {pos,col,idx,epos,upto,eupto};}
function meshOf(d){const g=new THREE.BufferGeometry();
  g.setAttribute('position',new THREE.BufferAttribute(d.pos,3));
  g.setAttribute('normal',new THREE.BufferAttribute(d.pos,3));
  g.setAttribute('color',new THREE.BufferAttribute(d.col,3));
  g.setIndex(new THREE.BufferAttribute(d.idx,1));
  return new THREE.Mesh(g,new THREE.MeshLambertMaterial({vertexColors:true}));}
function edgesOf(d){const g=new THREE.BufferGeometry();
  g.setAttribute('position',new THREE.BufferAttribute(d.epos,3));
  return new THREE.LineSegments(g,new THREE.LineBasicMaterial({color:0x000000,transparent:true,opacity:0.3}));}

const scene=new THREE.Scene(); scene.background=new THREE.Color(0xffffff);
const camera=new THREE.PerspectiveCamera(30,innerWidth/innerHeight,0.1,100);
camera.up.set(0,0,1); camera.position.set(3.2,2.4,1.6);
const renderer=new THREE.WebGLRenderer({antialias:true});
renderer.setPixelRatio(devicePixelRatio); renderer.setSize(innerWidth,innerHeight);
document.body.appendChild(renderer.domElement);
const controls=new THREE.OrbitControls(camera,renderer.domElement); controls.enableDamping=true;
scene.add(new THREE.AmbientLight(0xffffff,0.78));
const light=new THREE.DirectionalLight(0xffffff,0.3); camera.add(light); scene.add(camera);

const leavesD=build(dec(LEAVES_B64),lab=>BASIN[(lab-1)%BASIN.length]);
const leafMesh=meshOf(leavesD), leafEdges=edgesOf(leavesD);
scene.add(leafMesh); scene.add(leafEdges);
const K=[]; // per level: {dark, comp, edges}
for(let l=0;l<LEVELS.length;l++){
  const cells=dec(K_B64[l]);
  const dd=build(cells,lab=>JCOL), dc=build(cells,lab=>COMP[(lab-1)%COMP.length]);
  const o={dark:meshOf(dd),comp:meshOf(dc),edges:edgesOf(dd)};
  scene.add(o.dark); scene.add(o.comp); scene.add(o.edges); K.push(o);}
function prefix(map,s){let v=0;for(const k in map){if(+k<=s)v=Math.max(v,map[k]);}return v;}
const slider=document.getElementById('slider'),ccomp=document.getElementById('ccomp'),
      cedge=document.getElementById('cedge');
function update(){const l=+slider.value,s=LEVELS[l];
  document.getElementById('sval').textContent=s;
  leafMesh.geometry.setDrawRange(0,prefix(leavesD.upto,s));
  leafEdges.geometry.setDrawRange(0,prefix(leavesD.eupto,s));
  leafEdges.visible=cedge.checked;
  K.forEach((o,m)=>{o.dark.visible=(m==l)&&!ccomp.checked;o.comp.visible=(m==l)&&ccomp.checked;
                    o.edges.visible=(m==l)&&cedge.checked;});
  document.getElementById('info').textContent=
    NK[l]+' $(L.cells)_'+s+' · '+NCOMP[l]+' $(L.comps)';}
slider.oninput=update; ccomp.onchange=update; cedge.onchange=update; update();
addEventListener('resize',()=>{camera.aspect=innerWidth/innerHeight;camera.updateProjectionMatrix();
  renderer.setSize(innerWidth,innerHeight);});
(function anim(){requestAnimationFrame(anim);controls.update();renderer.render(scene,camera);})();
</script></body></html>
"""
    open(path, "w") do io
        write(io, html)
    end
    return path
end

export tower_sphere_html
