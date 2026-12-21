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
                               petals = Petal[], siegels = SiegelDisc[])
    kcell = 0
    nt = length(R.traps)
    npetals = isempty(petals) ? 0 : sum(p.m for p in petals)
    for α in 0:subcells-1, β in 0:subcells-1
        a, c, r = subsquare_disc(cell, s, subcells, α, β)
        kt = 0
        # Siegel discs: containment check only, no iteration needed
        if !isempty(siegels)
            for (q, S) in enumerate(siegels)
                siegel_component(S, a, c, r) > 0 && (kt = nt + npetals + q; break)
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


end
