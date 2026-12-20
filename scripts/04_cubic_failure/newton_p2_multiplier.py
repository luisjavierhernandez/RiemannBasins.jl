"""Multiplier polynomial of the period-2 cycles of the cubic Newton family
(article 04, Proposition 3.2(d)).

N_lambda(z) = (2z^3 + lambda) / (3z^2 + lambda - 1),  p_lambda = (z-1)(z^2+z+lambda).
Computes F(lambda, rho) whose roots are the multipliers of the three 2-cycles,
and the limits of its roots at lambda -> -2, 1/4, infinity.

Usage (from the repository root):  python3 scripts/04_cubic_failure/newton_p2_multiplier.py
Needs SymPy.  Runs in about a second.
"""
import sympy as sp

z, w, l, r = sp.symbols("z w lambda rho")
N = lambda u: (2 * u**3 + l) / (3 * u**2 + l - 1)

# period-2 points: N(N(z)) = z, without the fixed points
n2 = sp.numer(sp.together(N(N(z)) - z))
fix = sp.numer(sp.together(N(z) - z))
P2 = sp.factor(sp.cancel(n2 / fix))
assert sp.degree(P2, z) == 6

# multiplier rho = N'(z) N'(w), w = N(z), with N' = p p'' / p'^2
p = lambda u: u**3 + (l - 1) * u - l
Nm = lambda u: 6 * u * p(u)
D = lambda u: (3 * u**2 + l - 1) ** 2
E1 = sp.expand(w * (3 * z**2 + l - 1) - (2 * z**3 + l))
E2 = sp.expand(r * D(z) * D(w) - Nm(z) * Nm(w))
R = sp.resultant(sp.expand(sp.resultant(E2, E1, w)), P2, z)
F = [f for f, _ in sp.factor_list(sp.expand(R))[1] if sp.degree(f, r) == 3][0]
print("F(lambda, rho) =", sp.collect(sp.expand(F), r))
print("coefficients:", [sp.factor(c) for c in sp.Poly(F, r).all_coeffs()])
print("rho = 0 at the centres:", sp.factor(F.subs(r, 0)))

for l0 in (-2, sp.Rational(1, 4)):
    G = sp.factor(F.subs(l, l0))
    print(f"lambda -> {l0}: F(lambda0, rho) = {G}")
lead = sp.Poly(sp.expand(F), l).coeff_monomial(l**3)
print("lambda -> infinity: coefficient of lambda^3 =", sp.factor(lead))

# numerical check at a sample parameter
lv = sp.Rational(3, 10) + sp.I / 7
dN = lambda u: 6 * u * (u**3 + (lv - 1) * u - lv) / (3 * u**2 + lv - 1) ** 2
Nv = lambda u: (2 * u**3 + lv) / (3 * u**2 + lv - 1)
direct = sorted({complex(sp.N(dN(u) * dN(Nv(u)), 12))
                 for u in sp.Poly(P2.subs(l, lv), z).nroots(n=30)}, key=abs)
fromF = sorted((complex(x) for x in sp.Poly(F.subs(l, lv), r).nroots()), key=abs)
print("check at lambda = 3/10 + i/7:", max(abs(a - b) for a, b in zip(direct, fromF)) < 1e-9)
