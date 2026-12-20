"""
Rigorous certificate for `cubical_tower(...; certificate = :rigorous)`, loaded
with `using IntervalArithmetic`.

A set is enclosed by a disc (chart, centre, radius) in one of the two charts
of the sphere: chart 0, u = z/t; chart 1, w = t/z.  The image of a disc B(c, r)
under f, read from chart a to chart b as N/D, is enclosed by
B(f(c), err + Q̄ / (|D(c)| · D̲)), where Q = N·D(c) − N(c)·D (so f(u) − f(c) =
Q(u)/(D(u)D(c))), Q̄ is an upper bound of |Q| and D̲ a lower bound of |D| on the
disc, both from Taylor coefficients at c computed with interval arithmetic
(centred form: Σ |b_j| r^j).  An iterate g = f^p is followed by applying f p
times.  A trap T around an attracting fixed point of g is verified by
g(T) ⊂ int T; by the Schwarz–Pick lemma every orbit that enters T converges to
the fixed point in T.  A cell (the radial projection of a square of a face of
the cube) is split into k×k subsquares, each enclosed exactly with interval
arithmetic; the cell is certified for an attractor when all subsquares are
mapped into its trap.  Hence every certified cell lies in the basin of its
attractor, and J ⊂ K_s holds rigorously (assuming the correctness of the
directed rounding of IntervalArithmetic.jl).
"""
module RiemannBasinsIntervalExt

using RiemannBasins, IntervalArithmetic
const RB = RiemannBasins
const CI = Complex{Interval{Float64}}
const CPoly = Vector{CI}

ci(z::Number) = complex(interval(real(z)), interval(imag(z)))
absup(z::CI) = sup(sqrt(real(z)^2 + imag(z)^2))
abslow(z::CI) = inf(sqrt(interval(mig(real(z)))^2 + interval(mig(imag(z)))^2))
cmid(z::CI) = complex(mid(real(z)), mid(imag(z)))
# complex division without comparisons
function cdiv(a::CI, b::CI)
    den = real(b)^2 + imag(b)^2
    return complex((real(a) * real(b) + imag(a) * imag(b)) / den,
                   (imag(a) * real(b) - real(a) * imag(b)) / den)
end
cdist(c1::ComplexF64, c2::ComplexF64) =
    sqrt((interval(real(c1)) - interval(real(c2)))^2 + (interval(imag(c1)) - interval(imag(c2)))^2)

function polymul(p::CPoly, q::CPoly)
    r = [ci(0.0) for _ in 1:(length(p) + length(q) - 1)]
    for i in eachindex(p), j in eachindex(q)
        r[i + j - 1] += p[i] * q[j]
    end
    return r
end
# Taylor coefficients of p at c (synthetic division with intervals)
function taylor_shift(p::CPoly, c::CI)
    a = copy(p); n = length(a)
    for i in 1:n-1, j in n-1:-1:i
        a[j] = a[j] + c * a[j+1]
    end
    return a
end
# upper and lower bounds of |p| on the closed disc B(c, r) from its Taylor
# coefficients b at c
function disc_bounds(b::CPoly, r::Float64)
    R = interval(r); tail = interval(0.0); Rj = interval(1.0)
    for j in 2:length(b)
        Rj = Rj * R
        tail = tail + interval(absup(b[j])) * Rj
    end
    return sup(interval(absup(b[1])) + tail), inf(interval(abslow(b[1])) - tail)
end
hornerf(a::Vector{ComplexF64}, x::ComplexF64) = foldr((ak, acc) -> acc * x + ak, a)

# f = [F : G] read from input chart a to output chart b as N/D
struct ChartMap
    N::Matrix{CPoly}
    D::Matrix{CPoly}
    Ff::NTuple{2,Vector{ComplexF64}}
    Gf::NTuple{2,Vector{ComplexF64}}
end
function ChartMap(cn::Vector{ComplexF64}, cd::Vector{ComplexF64})
    F = (copy(cn), reverse(cn)); G = (copy(cd), reverse(cd))
    N = Matrix{CPoly}(undef, 2, 2); D = similar(N)
    for a in 0:1, b in 0:1
        Fi = ci.(F[a+1]); Gi = ci.(G[a+1])
        N[a+1, b+1], D[a+1, b+1] = b == 0 ? (Fi, Gi) : (Gi, Fi)
    end
    return ChartMap(N, D, F, G)
end

const SWITCH = 2.0      # hysteresis of the chart choice

# Image of the disc (a, c, r) under f; returns (b, c′, r′) or nothing.
function image_disc(m::ChartMap, a::Int, c::ComplexF64, r::Float64)
    Ff = hornerf(m.Ff[a+1], c); Gf = hornerf(m.Gf[a+1], c)
    b = abs(Ff) <= abs(Gf) ? 0 : 1
    a == 1 && b == 0 && abs(Ff) > abs(Gf) / SWITCH && (b = 1)
    a == 0 && b == 1 && abs(Gf) > abs(Ff) / SWITCH && (b = 0)
    cc = ci(c)
    bN = taylor_shift(m.N[a+1, b+1], cc)
    bD = taylor_shift(m.D[a+1, b+1], cc)
    _, Dlow = disc_bounds(bD, r)
    Dlow > 0 || return nothing                      # possible pole in the disc
    Nc = bN[1]; Dc = bD[1]
    abslow(Dc) > 0 || return nothing
    bQ = [bN[j] * Dc - Nc * bD[j] for j in eachindex(bN)]
    Qup, _ = disc_bounds(bQ, r)
    Vc = cdiv(Nc, Dc)
    c2 = cmid(Vc)
    r2 = sup(interval(absup(Vc - ci(c2))) + interval(Qup) / (interval(abslow(Dc)) * interval(Dlow)))
    (isfinite(r2) && isfinite(c2)) || return nothing
    return (b, c2, r2)
end
# image under g = f^p
function image_disc_g(m::ChartMap, p::Int, a::Int, c::ComplexF64, r::Float64)
    for _ in 1:p
        im = image_disc(m, a, c, r)
        im === nothing && return nothing
        a, c, r = im
    end
    return (a, c, r)
end

# Disc of one chart enclosed in the other: w = 1/u maps B(c, r), |c| > r, into
# B(1/c, r/(|c|(|c| − r))).
function other_chart(c::ComplexF64, r::Float64)
    ac = sqrt(interval(real(c))^2 + interval(imag(c))^2)
    inf(ac) > r || return nothing
    inv = cdiv(ci(1.0), ci(c))
    c2 = cmid(inv)
    return (c2, sup(interval(r) / (ac * (ac - interval(r))) + interval(absup(inv - ci(c2)))))
end
# closed disc (a, c, r) contained in the open disc T
function inside(T::RB.TrapDisc, a::Int, c::ComplexF64, r::Float64)
    ta = T.first_chart ? 0 : 1
    if ta != a
        oc = other_chart(c, r)
        oc === nothing && return false
        c, r = oc
    end
    return sup(cdist(c, T.centre) + interval(r)) < T.radius
end

struct RigorousData
    m::ChartMap
    period::Int
    traps::Vector{RB.TrapDisc}
end

# Verified traps around the attracting fixed points `atts` of g = f^period.
function RB._rigorous_setup(cn0::Vector{ComplexF64}, cd0::Vector{ComplexF64}, period::Int,
                            atts::Vector{Tuple{ComplexF64,ComplexF64}})
    m = ChartMap(cn0, cd0)
    keep = falses(length(atts)); traps = RB.TrapDisc[]
    for (q, (z, t)) in enumerate(atts)
        a = abs(t) >= abs(z) ? 0 : 1
        c = a == 0 ? z / t : t / z
        for ρ in (0.5, 0.35, 0.25, 0.18, 0.125, 0.09, 0.0625, 0.044, 0.03, 0.022, 0.015, 0.011, 0.008,
                  0.0055, 0.004, 0.0028, 0.002)
            T = RB.TrapDisc(a == 0, c, ρ)
            im = image_disc_g(m, period, a, c, ρ)
            if im !== nothing && inside(T, im...)
                keep[q] = true; push!(traps, T)
                break
            end
        end
    end
    any(keep) || error("no trap could be verified for the attracting fixed points of g = f^$period")
    all(keep) || @warn "$(count(!, keep)) attracting fixed point(s) of g without a verified trap: their basins are not certified"
    return (data = RigorousData(m, period, traps), keep = keep, traps = traps)
end

# Exact enclosure of a subsquare of a cell (package convention
# p = (2 Re z, 2 Im z, |z|² − 1)/(|z|² + 1)): chart 0 if p₃ ≤ 0.6, i.e. |z| ≤ 2.
function subsquare_disc(cell, s::Int, k::Int, α::Int, β::Int)
    f, i, j = Int(cell[1]), Int(cell[2]), Int(cell[3])
    w = interval(2) / interval(2^s * k)
    uI = interval(-1) + interval(i * k + α, i * k + α + 1) * w
    vI = interval(-1) + interval(j * k + β, j * k + β + 1) * w
    one_ = interval(1.0)
    q = f == 1 ? (uI, vI, one_) : f == 2 ? (uI, vI, -one_) : f == 3 ? (one_, uI, vI) :
        f == 4 ? (-one_, uI, vI) : f == 5 ? (uI, one_, vI) : (uI, -one_, vI)
    n = sqrt(q[1]^2 + q[2]^2 + q[3]^2)
    p1, p2, p3 = q[1] / n, q[2] / n, q[3] / n
    a = sup(p3) <= 0.6 ? 0 : 1
    Z = a == 0 ? cdiv(complex(p1, p2), ci(interval(1.0) - p3)) :
                 cdiv(complex(p1, -p2), ci(interval(1.0) + p3))
    cc = cmid(Z)
    return (a, cc, absup(Z - ci(cc)))
end

# k > 0 if every subsquare is mapped into trap k (stops at the first failure)
function RB._rigorous_classify(R::RigorousData, cell, s::Int;
                               subcells::Int = 4, maxiter::Int = 200, rcap::Float64 = 0.5)
    kcell = 0
    for α in 0:subcells-1, β in 0:subcells-1
        a, c, r = subsquare_disc(cell, s, subcells, α, β)
        kt = 0
        for _ in 0:maxiter
            for (q, T) in enumerate(R.traps)
                inside(T, a, c, r) && (kt = q; break)
            end
            kt > 0 && break
            im = image_disc_g(R.m, R.period, a, c, r)
            im === nothing && break
            a, c, r = im
            r > rcap && break
        end
        (kt == 0 || (kcell != 0 && kt != kcell)) && return 0
        kcell = kt
    end
    return kcell
end

# Lower bound of the area (solid angle) of a cell: the corners of the face
# square are exact binary fractions, the solid-angle formula is evaluated with
# intervals.
function RB._rigorous_cell_area(cell, s::Int)
    step = 2.0 / 2^s                      # exact
    u1 = -1.0 + Int(cell[2]) * step; v1 = -1.0 + Int(cell[3]) * step
    F(x, y) = atan(x * y / sqrt(interval(1) + x * x + y * y))
    x1, x2, y1, y2 = interval(u1), interval(u1 + step), interval(v1), interval(v1 + step)
    return inf(F(x2, y2) - F(x1, y2) - F(x2, y1) + F(x1, y1))
end

end
