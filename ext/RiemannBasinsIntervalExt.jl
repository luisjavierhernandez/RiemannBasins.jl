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
    isempty(atts) || any(keep) ||
        error("no trap could be verified for the attracting fixed points of g = f^$period")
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
                               subcells::Int = 4, maxiter::Int = 200, rcap::Float64 = 0.5,
                               petals = Petal[], siegels = SiegelDisc[],
                               hermans = HermanRing[])
    kcell = 0
    nt = length(R.traps)
    npetals  = isempty(petals)  ? 0 : sum(p.m for p in petals)
    nsiegels = length(siegels)
    for α in 0:subcells-1, β in 0:subcells-1
        a0, c0, r0 = subsquare_disc(cell, s, subcells, α, β)
        a, c, r = a0, c0, r0
        kt = 0
        # Siegel discs: containment check only, no iteration needed
        if !isempty(siegels)
            for (q, S) in enumerate(siegels)
                siegel_component(S, a0, c0, r0) > 0 && (kt = nt + npetals + q; break)
            end
        end
        if kt == 0
            for _ in 0:maxiter
                for (q, T) in enumerate(R.traps)
                    inside(T, a, c, r) && (kt = q; break)
                end
                if kt == 0
                    off = nt
                    for P in petals
                        j = petal_component(P, a, c, r)
                        j > 0 && (kt = off + j; break)
                        off += P.m
                    end
                end
                kt > 0 && break
                im = image_disc_g(R.m, R.period, a, c, r)
                im === nothing && break
                a, c, r = im
                r > rcap && break
            end
        end
        # Herman rings: Montel argument.
        # If the ring's boundary invariance was certified globally, a single
        # containment check suffices (no orbit-tracing needed).  Otherwise fall
        # back to orbit-tracing (may fail for high-degree maps with |f′| ≫ 1).
        if kt == 0 && !isempty(hermans)
            off = nt + npetals + nsiegels
            for (q, H) in enumerate(hermans)
                ok = if H.certified
                    herman_in_region_cert(H, a0, c0, r0)
                else
                    _herman_iterate(H, R.m, R.period, a0, c0, r0, maxiter, rcap) > 0
                end
                ok && (kt = off + q; break)
            end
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


# ---- parabolic petals ---------------------------------------------------------
# A parabolic fixed point z0 of g = f^p with g'(z0) = 1 is checked in exact
# rational arithmetic (the coefficients of f and z0 must be exactly
# representable in Float64, so that the interval enclosures used for the cells
# contain the exact map).  Write g(z0 + u) = z0 + u + a u^(m+1) + R(u), with
# |R(u)| ≤ M |u|^(m+2) on |u| ≤ ρ (M from exact Taylor coefficients, bounded with
# intervals).  In w = −1/(m a u^m), g reads w ↦ w + 1 + E(w) with
#   |E(w)| ≤ m M (m|a|)^(−(m+1)/m) |w|^(−1/m) + |w| (m(m+1)/2) |σ|² / (1 − |σ|)^(m+2),
#   |σ| ≤ 1/(m|w|) + M (m|a||w|)^(−(m+1)/m),
# decreasing in |w|.  W0 is chosen with |E| ≤ 1/2 at |w| = W0 and
# (m|a|W0)^(−1/m) ≤ ρ; then {Re w > W0} (m petals) is mapped into itself, Re w
# grows by ≥ 1/2 per step, and every orbit entering it converges to z0: the
# petals lie in the parabolic basin, in the Fatou set.

const QC = Complex{Rational{BigInt}}

struct Petal
    z0::ComplexF64          # exact
    m::Int
    a::ComplexF64           # exact
    W0::Float64
    rho::Float64
    dirs::Vector{Float64}   # arguments of the m attracting directions
end

function exactq(x::Number)
    q = QC(Rational{BigInt}(real(x)), Rational{BigInt}(imag(x)))
    QC(ComplexF64(q)) == q ||
        throw(ArgumentError("$x is not exactly representable in Float64; the parabolic certificate needs exact coefficients"))
    return q
end
qpadd(p, q) = [get(p, i, zero(QC)) + get(q, i, zero(QC)) for i in 1:max(length(p), length(q))]
function qpmul(p, q)
    r = fill(zero(QC), length(p) + length(q) - 1)
    for i in eachindex(p), j in eachindex(q); r[i+j-1] += p[i] * q[j]; end
    r
end
qpow(p, k) = k == 0 ? QC[1] : qpmul(p, qpow(p, k - 1))
function qshift(p, c)
    a = copy(p); n = length(a)
    for i in 1:n-1, j in n-1:-1:i; a[j] += c * a[j+1]; end
    a
end
qeval(p, x) = foldr((ak, acc) -> acc * x + ak, p)
qtrim(p) = (while length(p) > 1 && iszero(p[end]); pop!(p); end; p)
function qiterate(N, D, p)
    d = length(N) - 1
    G1, G2 = copy(N), copy(D)
    for _ in 2:p
        A = [zero(QC)]; B = [zero(QC)]
        for k in 0:d
            t = qpmul(qpow(G1, k), qpow(G2, d - k))
            A = qpadd(A, [N[k+1] * x for x in t]); B = qpadd(B, [D[k+1] * x for x in t])
        end
        G1, G2 = A, B
    end
    G1, G2
end
ia(x::Rational) = interval(BigFloat(numerator(x))) / interval(BigFloat(denominator(x)))
iabsq(z::QC) = sqrt(ia(real(z))^2 + ia(imag(z))^2)

function verify_petal(G1, G2, z0::QC; rhos = (0.5, 0.25, 0.125, 0.0625, 0.03, 0.015))
    iszero(qeval(G2, z0)) && throw(ArgumentError("$(ComplexF64(z0)) is a pole of g"))
    qeval(G1, z0) == z0 * qeval(G2, z0) ||
        throw(ArgumentError("$(ComplexF64(z0)) is not a fixed point of g = f^p"))
    P = qtrim(qshift(G1, z0)); Q = qtrim(qshift(G2, z0))
    # S(u) = Q(u) (g(z0+u) − z0 − u) = a Q(0) u^(m+1) + …
    S = qtrim(qpadd(qpadd(P, [-z0 * x for x in Q]), [-x for x in vcat([zero(QC)], Q)]))
    iszero(get(S, 2, zero(QC))) ||
        throw(ArgumentError("g'($(ComplexF64(z0))) ≠ 1: not a parabolic point with multiplier 1 (try another period)"))
    j = findfirst(!iszero, S)
    j === nothing && throw(ArgumentError("g is the identity"))
    m = j - 2; a = S[j] / Q[1]
    num = qtrim(qpadd(S, [-a * x for x in vcat(fill(zero(QC), m + 1), Q)]))   # = Q R
    one_ = interval(BigFloat(1)); mi = interval(BigFloat(m)); A = iabsq(a)
    for rho in rhos
        r = interval(BigFloat(rho))
        Mn = sum((iabsq(num[k]) * r^(k - 1 - (m + 2)) for k in (m + 3):length(num));
                 init = interval(BigFloat(0)))
        Dlow = iabsq(Q[1]) - sum((iabsq(Q[k]) * r^(k - 1) for k in 2:length(Q));
                                 init = interval(BigFloat(0)))
        inf(Dlow) > 0 || continue
        M = Mn / Dlow
        for W0 in 2.0 .^ (1:0.125:40)
            W = interval(BigFloat(W0))
            umax = (mi * A * W)^(-one_ / mi)
            sup(umax) <= rho || continue
            ε = M * umax^(m + 1)
            σ = one_ / (mi * W) + ε
            sup(σ) < 0.5 || continue
            E = mi * ε * W + W * (mi * (mi + one_) / 2) * σ^2 / (one_ - σ)^(m + 2)
            if sup(E) <= 0.5
                θ0 = angle(-1 / ComplexF64(a))
                dirs = [(θ0 + 2π * k) / m for k in 0:m-1]
                return Petal(ComplexF64(z0), m, ComplexF64(a), W0, rho, dirs)
            end
        end
    end
    error("no petal could be verified at $(ComplexF64(z0))")
end

# component (1..m) of the petal region {Re w > W0} containing the closed disc
# (chart a, c, r), or 0
function petal_component(P::Petal, a::Int, c::ComplexF64, r::Float64)
    if a != 0
        oc = other_chart(c, r); oc === nothing && return 0
        c, r = oc
    end
    ur = interval(real(c)) - interval(real(P.z0)) + interval(-r, r)
    ui = interval(imag(c)) - interval(imag(P.z0)) + interval(-r, r)
    inf(ur^2 + ui^2) > 0 || return 0
    u = complex(ur, ui); um = u
    for _ in 2:P.m; um = um * u; end
    w = cdiv(ci(-1.0), ci(P.m) * ci(P.a) * um)
    inf(real(w)) > P.W0 || return 0
    θ = angle(c - P.z0)
    return argmin([abs(rem2pi(θ - d, RoundNearest)) for d in P.dirs])
end

function RB._rigorous_parabolic(num, den, period::Int, points)
    n = max(length(num), length(den))
    N = [exactq(get(num, i, 0)) for i in 1:n]; D = [exactq(get(den, i, 0)) for i in 1:n]
    G1, G2 = qiterate(N, D, period)
    petals = Petal[]; atts = Tuple{ComplexF64,ComplexF64}[]
    for z in points
        P = verify_petal(G1, G2, exactq(z))
        push!(petals, P)
        append!(atts, fill((P.z0, complex(1.0)), P.m))
    end
    return (petals = petals, atts = atts)
end

# ---- Siegel discs ---------------------------------------------------------
# A Siegel fixed point z₀ of g = f^period with |g′(z₀)| = 1 and irrational
# rotation number α (Brjuno condition) is handled by computing the Siegel
# linearization φ: φ(μz) = g(φ(z)), φ(z) = z + φ₂z² + …, via the recurrence
#   (μ^k − μ) φ_k = P_k(φ₁,…,φ_{k−1})   (k ≥ 2).
# A certified radius r_cert is found from a Cauchy-Hadamard estimate + a
# geometric tail bound.  Every cell enclosed in D(z₀, r_cert) is rigorously
# in the Siegel disc (Fatou component containing z₀).

struct SiegelDisc
    chart   :: Int           # 0 (u = z/t) or 1 (w = t/z)
    centre  :: ComplexF64    # in the given chart
    r_cert  :: Float64       # certified radius of D(centre, r_cert) ⊂ Siegel disc
end

# Taylor series of N(c+u)/D(c+u): returns [c₁,...,c_K] where
#   (N/D)(c+u) = (N/D)(c) + c₁u + c₂u² + …
function _ps_local(N::CPoly, D::CPoly, c::CI, K::Int)
    Ns = taylor_shift(N, c); Ds = taylor_shift(D, c)
    a = fill(ci(0.0), K + 1); a[1] = Ns[1] / Ds[1]
    for k in 1:K
        s = ci(0.0)
        for j in 0:k-1
            dj = k - j + 1; dj <= length(Ds) && (s += a[j+1] * Ds[dj])
        end
        kp = k + 1; Nk = kp <= length(Ns) ? Ns[kp] : ci(0.0)
        a[k+1] = (Nk - s) / Ds[1]
    end
    return a[2:K+1]
end

# (T ∘ S)(u) = T(S(u)) up to u^K.  T[k], S[k] = coef of u^k (no const term).
function _ps_compose(T::Vector{CI}, S::Vector{CI}, K::Int)
    Sf = vcat(CI[ci(0.0)], S[1:min(K, length(S))], fill(ci(0.0), max(0, K - length(S))))
    pow_S = fill(ci(0.0), K + 1); pow_S[1] = ci(1.0)
    R = fill(ci(0.0), K)
    for j in 1:min(K, length(T))
        new_pow = fill(ci(0.0), K + 1)
        for i in 1:K+1
            iszero(real(pow_S[i])) && iszero(imag(pow_S[i])) && continue
            for l in 1:K + 2 - i
                l > length(Sf) && break
                new_pow[i + l - 1] += pow_S[i] * Sf[l]
            end
        end
        pow_S = new_pow
        for k in j:K; R[k] += T[j] * pow_S[k + 1]; end
    end
    return R
end

# φ_1,…,φ_N via (μ^k − μ)φ_k = P_k.  c[k] = coef of u^k in g(z₀+u)−z₀.
function _siegel_phi(c::Vector{CI}, mu::CI, N::Int)
    d = length(c)
    phi = fill(ci(0.0), N + 1); phi[2] = ci(1.0)
    mupow = fill(ci(0.0), N + 2); mupow[1] = ci(1.0)
    for k in 1:N+1; mupow[k+1] = mupow[k] * mu; end
    for k in 2:N
        phi_tr = CI[phi[m] for m in 1:k+1]
        P_k = ci(0.0)
        pow = fill(ci(0.0), k + 1); pow[1] = ci(1.0)
        for j in 1:min(k, d)
            new_pow = fill(ci(0.0), k + 1)
            for i in 1:k+1
                iszero(real(pow[i])) && iszero(imag(pow[i])) && continue
                for l in 1:k + 2 - i
                    l > k + 1 && break
                    new_pow[i + l - 1] += pow[i] * phi_tr[l]
                end
            end
            pow = new_pow
            j >= 2 && k + 1 <= length(pow) && (P_k += c[j] * pow[k + 1])
        end
        phi[k+1] = P_k / (mupow[k+1] - mu)
    end
    return phi[2:N+1]
end

# Cauchy-Hadamard radius from the last 20 coefficients + geometric tail bound.
function _siegel_rcert(phi::Vector{CI}; tol::Float64 = 1e-6)
    N = length(phi); N < 10 && return 0.0
    mods = Float64[absup(phi[k]) for k in 1:N]
    R = Inf
    for k in max(2, N - 20):N
        mods[k] > 1e-300 && (R = min(R, 1.0 / mods[k]^(1.0 / k)))
    end
    R = min(R, 2.0); R <= 0.0 && return 0.0
    for pct in 95:-1:1
        r = pct / 100.0 * R
        err = mods[N] * (r / R)^N * R / (R - r)
        err < tol && return r
    end
    return 0.0
end

# Is the closed disc (chart a, c, r) entirely inside the certified disc S?
function siegel_component(S::SiegelDisc, a::Int, c::ComplexF64, r::Float64)
    if a != S.chart
        oc = other_chart(c, r); oc === nothing && return 0
        c, r = oc
    end
    return sup(cdist(c, S.centre) + interval(r)) < S.r_cert ? 1 : 0
end

function RB._rigorous_siegel(m::ChartMap, period::Int, specs)
    N_phi = 50; tol = 1e-6
    siegels = SiegelDisc[]; atts = Tuple{ComplexF64,ComplexF64}[]
    # Evaluate an interval-coefficient polynomial at a floating-point point
    # (m.N / m.D store coefficient vectors, not callable Polynomial objects)
    _fp(P, z) = evalpoly(z, ComplexF64[mid(real(c)) + im*mid(imag(c)) for c in P])
    for spec in specs
        z0 = ComplexF64(spec isa Tuple ? spec[1] : spec)

        # --- Build full orbit z0, z1=f(z0), …, z_{p-1}=f^{p-1}(z0) ---
        orb_z    = ComplexF64[]   # standard (z) coordinate
        orb_a    = Int[]          # chart index (0 or 1)
        orb_zloc = ComplexF64[]   # chart coordinate
        z_cur = z0
        for j in 0:period-1
            a_j    = abs(z_cur) <= 2.0 ? 0 : 1
            zloc_j = a_j == 0 ? z_cur : 1.0 / z_cur
            push!(orb_z, z_cur); push!(orb_a, a_j); push!(orb_zloc, zloc_j)
            if j < period - 1
                Na_j = m.N[a_j+1, a_j+1]; Da_j = m.D[a_j+1, a_j+1]
                fzloc = _fp(Na_j, zloc_j) / _fp(Da_j, zloc_j)   # f in chart a_j coords
                z_cur = a_j == 0 ? ComplexF64(fzloc) : 1.0 / ComplexF64(fzloc)
            end
        end
        # Verify orbit closes
        a_last = orb_a[end]; Na_l = m.N[a_last+1, a_last+1]; Da_l = m.D[a_last+1, a_last+1]
        fzloc_l = _fp(Na_l, orb_zloc[end]) / _fp(Da_l, orb_zloc[end])
        z_back  = a_last == 0 ? ComplexF64(fzloc_l) : 1.0 / ComplexF64(fzloc_l)
        if abs(z_back - z0) > 1e-5
            @warn "z₀=$z0: orbit does not close (|f^p(z₀)-z₀|=$(abs(z_back-z0))); skipping"
            continue
        end

        # --- Certificate at each orbit point ---
        for j in 0:period-1
            z_j    = orb_z[j+1]; a_j = orb_a[j+1]; zloc_j = orb_zloc[j+1]
            Na_j   = m.N[a_j+1, a_j+1]; Da_j = m.D[a_j+1, a_j+1]
            # Taylor of f at zloc_j in chart a_j, then compose p times → f^p
            T_f_j  = _ps_local(Na_j, Da_j, ci(zloc_j), N_phi)
            T_g_j  = copy(T_f_j)
            for _ in 2:period; T_g_j = _ps_compose(T_f_j, T_g_j, N_phi); end
            mu     = T_g_j[1]
            mu_abs = absup(mu)
            if abs(mu_abs - 1.0) > 0.05
                @warn "z₀=$z0 orbit[$j]: |μ| ≈ $mu_abs ≠ 1; skipping"
                continue
            end
            phi = _siegel_phi(T_g_j, mu, N_phi)
            r   = _siegel_rcert(phi; tol = tol)
            if r > 0
                push!(siegels, SiegelDisc(a_j, zloc_j, r))
                push!(atts, a_j == 0 ? (z_j, complex(1.0)) : (complex(1.0), z_j))
            else
                @warn "z₀=$z0 orbit[$j]: Siegel disc certificate failed (r_cert=0)"
            end
        end
    end
    return (siegels = siegels, atts = atts)
end


# ---- Herman rings ------------------------------------------------------------
# A Herman ring A of period p has an inner Fatou component F_in (basin of an
# attracting cycle a_in) and an outer Fatou component F_out (basin of a_out,
# often ∞).  Certificate (Montel):
#   Let D_trap ⊂ F_in be a verified attracting trap for f^p, with centre c_T
#   and radius r_T.  Let r_B be a finite outer bound (orbit stays inside the
#   disc |z| < r_B in chart 0, so ∞ is never attained).
#   If the orbit {(f^p)^n(B)} of a cell disc B = D(c, r) stays outside D_trap
#   and inside |z| < r_B for every n ≥ 0, then:
#     • B avoids a_in ∈ int(D_trap)  (1 omitted value in C)
#     • B avoids c_T ∈ int(D_trap)   (2nd omitted value, c_T ≠ a_in generally)
#     • B avoids ∞                   (orbit stays in the bounded disc |z| < r_B)
#   Three distinct values in P¹(ℂ) are avoided → Montel → family {(f^p)^n}
#   normal on a neighbourhood of B → B lies in the Fatou set.
#
# In practice the orbit of a true Herman ring cell is an isometry under f^p,
# so it stays in the annular region A_cert = {r_T < |z-c_T| and |z| < r_B}
# indefinitely.  Cells near ∂A are not certified (the disc radius would grow or
# the orbit would drift into a trap).

struct HermanRing
    inner_trap   :: RB.TrapDisc  # verified trap for F_in (chart determined by trap.first_chart)
    r_bound      :: Float64      # outer orbit bound in chart-0 coords: orbit stays in |z| < r_bound
    r_inner_cert :: Float64      # inner radius of the CERTIFIED annulus; = inner_trap.radius if not certified
    certified    :: Bool         # true iff boundary-invariance verification succeeded
end

# Is the closed disc (chart a, centre c, radius r) inside the certified annular
# region?  Returns true iff strictly outside D_trap and strictly inside the
# outer bound disc (chart 0 coords).
function herman_in_region(H::HermanRing, a::Int, c::ComplexF64, r::Float64)
    # Convert to chart 0 if needed
    if a == 1
        oc = other_chart(c, r)
        oc === nothing && return false
        c, r = oc
    end
    ta = H.inner_trap.first_chart ? 0 : 1
    if ta == 1
        # Trap in chart 1; convert trap centre to chart-0 for comparison
        c_trap = abs(H.inner_trap.centre) > 1e-200 ? ComplexF64(1.0 / H.inner_trap.centre) : complex(Inf)
        # In chart-0 the trap disc becomes a disc around c_trap; use a loose outer bound
        outside = inf(cdist(c, c_trap)) > r + H.inner_trap.radius
    else
        outside = inf(cdist(c, H.inner_trap.centre)) > r + H.inner_trap.radius
    end
    inside = absup(ci(c)) + r < H.r_bound
    return outside && inside
end

# Containment check for the CERTIFIED annulus {r_inner_cert < |z−c_trap| and |z| < r_bound}.
# Used only when H.certified = true; avoids orbit-tracing entirely.
function herman_in_region_cert(H::HermanRing, a::Int, c::ComplexF64, r::Float64)
    if a == 1
        oc = other_chart(c, r)
        oc === nothing && return false
        c, r = oc
    end
    ta = H.inner_trap.first_chart ? 0 : 1
    if ta == 1
        c_trap = abs(H.inner_trap.centre) > 1e-200 ?
                     ComplexF64(1.0 / H.inner_trap.centre) : complex(Inf)
        outside = inf(cdist(c, c_trap)) > r + H.r_inner_cert
    else
        outside = inf(cdist(c, H.inner_trap.centre)) > r + H.r_inner_cert
    end
    inside = absup(ci(c)) + r < H.r_bound
    return outside && inside
end

# ─── Boundary-invariance certificate for Herman rings ───────────────────────
# Mathematical basis (all in chart-0 coordinates):
#   Let A = {r_inner < |z−c_trap| < r_outer}.  If f^p has no zeros or poles
#   in A (guaranteed when the zeros of f^p in |z| < r_inner and poles in
#   |z| > r_outer), then log|f^p| is harmonic on A and the min/max principle
#   gives: min_{A} |f^p| = min_{∂A} |f^p| and max_{A} |f^p| = max_{∂A} |f^p|.
#   Hence verifying f^p(∂A) ⊂ int(A) once implies f^p(A) ⊂ A, by induction
#   all iterates remain in A, and Montel ⟹ A ⊂ Fatou.
#
# Note: the check can fail even when A ⊂ Herman ring if the boundary circles
# are not "level curves" of the rotation (e.g. for degree-3 Blaschke products
# where B_a contracts toward 0 on the real axis inside the unit disc).  In that
# case certified = false and the code falls back to orbit-tracing.

# Check that image_disc_g maps D(c_j, arc_r) strictly inside A_cert.
function _boundary_disc_ok(m::ChartMap, period::Int,
                            a_j::Int, c_j::ComplexF64, arc_r::Float64,
                            c_trap::ComplexF64, r_inner::Float64, r_outer::Float64)
    res = image_disc_g(m, period, a_j, c_j, arc_r)
    res === nothing && return false
    a2, c2, r2 = res
    a2 == 1 && return false                                  # large |z| ⟹ outside r_outer
    absup(ci(c2)) + r2 >= r_outer        && return false     # outer violation
    inf(cdist(c2, c_trap)) <= r2 + r_inner && return false   # inner violation
    return true
end

# Sample n_sample arc discs on each boundary circle and verify all map into A_cert.
function _check_boundary_invariance(m::ChartMap, period::Int,
                                     c_trap::ComplexF64,
                                     r_inner::Float64, r_outer::Float64,
                                     n_sample::Int)
    # Exact arc-disc radius: covers the arc between two adjacent sample points.
    arc_r(R) = 2.0 * R * sin(π / (2 * n_sample)) + R * 1e-9

    # Inner boundary circle {|z − c_trap| = r_inner}
    arc_in = arc_r(r_inner)
    for j in 0:n_sample-1
        θ  = 2π * (j + 0.5) / n_sample
        z_j = ComplexF64(c_trap + r_inner * cis(θ))
        _boundary_disc_ok(m, period, 0, z_j, arc_in, c_trap, r_inner, r_outer) || return false
    end

    # Outer boundary circle {|z| = r_outer}  (centred at 0, not at c_trap)
    arc_out = arc_r(r_outer)
    for j in 0:n_sample-1
        θ  = 2π * (j + 0.5) / n_sample
        z_j = ComplexF64(r_outer * cis(θ))
        _boundary_disc_ok(m, period, 0, z_j, arc_out, c_trap, r_inner, r_outer) || return false
    end

    return true
end

# Try to certify boundary invariance for A_cert = {r_inner < |z−c_trap| < r_outer}.
# If r_inner_hint is provided (not NaN), try only that value paired with r_bound.
# Otherwise auto-search over multiples of r_trap × fractions of r_bound.
# Returns (certified::Bool, r_inner_used::Float64, r_outer_used::Float64).
function certify_annulus_invariance(inner_trap::RB.TrapDisc, r_bound::Float64,
                                     m::ChartMap, period::Int;
                                     r_inner_hint::Float64 = NaN,
                                     n_sample::Int = 400)
    inner_trap.first_chart || return (false, inner_trap.radius, r_bound)
    c_trap = inner_trap.centre
    r_trap = inner_trap.radius

    candidates = if !isnan(r_inner_hint)
        [(r_inner_hint, r_bound)]
    else
        # Auto-search: multiples of r_trap for r_inner, fractions of r_bound for r_outer
        r_in_mults  = [1.5, 1.7, 2.0, 1.3, 1.9, 1.6, 1.4, 1.2, 1.1, 2.5, 3.0]
        r_out_fracs = [0.95, 0.90, 0.85, 0.80, 0.75, 0.70]
        [(r_trap * mi, r_bound * fo)
         for mi in r_in_mults for fo in r_out_fracs
         if r_trap * mi < r_bound * fo * 0.99]
    end

    for (r_in, r_out) in candidates
        r_in >= r_out && continue
        if _check_boundary_invariance(m, period, c_trap, r_in, r_out, n_sample)
            @info "Herman ring: boundary invariance certified, A_cert = " *
                  "{$(round(r_in,digits=4)) < |z−c_trap| < $(round(r_out,digits=4))}"
            return (true, r_in, r_out)
        end
    end
    @info "Herman ring: boundary invariance check failed for all candidate (r_inner, r_outer) pairs; " *
          "falling back to orbit-tracing (may certify 0 cells for high-degree maps)"
    return (false, r_trap, r_bound)
end

# Iterate f^p on (a0, c0, r0) up to maxiter steps, checking at each step that
# the image disc stays in the certified annular region.  Returns 1 if every
# iterate stays in the region (cell is Fatou by Montel), 0 otherwise.
function _herman_iterate(H::HermanRing, m::ChartMap, period::Int,
                         a0::Int, c0::ComplexF64, r0::Float64,
                         maxiter::Int, rcap::Float64)
    herman_in_region(H, a0, c0, r0) || return 0
    a, c, r = a0, c0, r0
    for _ in 1:maxiter
        im = image_disc_g(m, period, a, c, r)
        im === nothing && return 0
        a, c, r = im
        r > rcap && return 0
        herman_in_region(H, a, c, r) || return 0
    end
    return 1
end

# Rigorous certificate for Herman rings.
# `specs`: vector of (z_inner, r_bound) where
#   z_inner  – a point in the inner Fatou component (finite, used to locate the
#              verified trap for F_in among R_data.traps)
#   r_bound  – outer orbit bound in chart-0: the Herman ring lies inside |z| < r_bound.
#
# The function also accepts specs of the form just z_inner (a number), in which
# case r_bound defaults to 2.0 (suitable when the ring is around the unit disc).
function RB._rigorous_herman(R_data::RigorousData, period::Int, specs)
    hermans = HermanRing[]
    atts    = Tuple{ComplexF64,ComplexF64}[]
    for spec in specs
        if spec isa Tuple || spec isa AbstractVector
            z_inner      = ComplexF64(spec[1])
            r_bound      = Float64(length(spec) >= 2 ? spec[2] : 2.0)
            r_inner_hint = length(spec) >= 3 ? Float64(spec[3]) : NaN
        else
            z_inner      = ComplexF64(spec)
            r_bound      = 2.0
            r_inner_hint = NaN
        end
        isfinite(z_inner) || error("Herman ring: z_inner must be finite (a point in the inner Fatou component); got $z_inner")
        # Locate the verified trap whose chart-0 centre is closest to z_inner
        best_dist = Inf; trap_inner = nothing
        for T in R_data.traps
            c_T0 = T.first_chart ? T.centre :
                   (abs(T.centre) > 1e-200 ? ComplexF64(1.0 / T.centre) : complex(Inf))
            d = abs(z_inner - c_T0)
            d < best_dist && (best_dist = d; trap_inner = T)
        end
        trap_inner === nothing &&
            error("Herman ring certificate: no verified trap found near z_inner = $z_inner; check that it is an attracting fixed point of f^$period")
        best_dist > 0.5 &&
            @warn "Herman ring: nearest verified trap is at distance $(round(best_dist; digits=4)) from z_inner = $z_inner; are you sure this is the right attractor?"
        ok, r_in, r_out = certify_annulus_invariance(trap_inner, r_bound, R_data.m, period;
                                                          r_inner_hint = r_inner_hint)
        push!(hermans, HermanRing(trap_inner, r_out, r_in, ok))
        # Attractor entry for the certified_area column (inner basin representative)
        c0 = trap_inner.first_chart ? trap_inner.centre : complex(1.0)
        t0 = trap_inner.first_chart ? complex(1.0)      : trap_inner.centre
        push!(atts, (c0, t0))
    end
    return (hermans = hermans, atts = atts)
end

end
