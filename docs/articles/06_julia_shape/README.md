# 06 — Shape of Julia sets from certified cubical towers

Working title: *Certified cubical towers and the shape of Julia sets on the
Riemann sphere* (provisional).

## Aim

Approximate the Julia set J(f) of a rational map by a decreasing sequence of
cubical subcomplexes K_0 ⊃ K_1 ⊃ … of the cubic subdivision of S²
(K_s = union of the level-s cells not certified to lie in the Fatou set) and
read off shape-theoretic invariants of J from the tower.

## Mathematical frame

- Hypothesis: the Fatou set is the union of the basins of attracting cycles
  (no parabolic basins, Siegel discs or Herman rings). Then ∩ K_s = J.
  Parabolic basins may later be handled with attracting petals as traps.
- An inverse sequence of compact polyhedra with limit J is an
  HPol-expansion of J (Mardešić–Segal). Hence:
  - components of J = inverse limit of π_0(K_s) (pro-set π_0);
  - Čech cohomology Ȟ^k(J) = colim H^k(K_s);
  - Čech homology with field coefficients = lim H_k(K_s).
- Raw counts per level are misleading (spurious components appear and
  vanish): use ranks of images H(K_m) → H(K_n), m ≫ n, i.e. persistent
  homology of the tower.
- Classical sanity checks: rank Ȟ^1(J) = #Fatou components − 1 ∈ {0, 1, ∞}
  (Alexander duality); J is connected or has infinitely many components;
  connected planar compacta are shape-classified by the number of
  complementary components (Borsuk).

## Where the content is

1. Computer-assisted proofs of topological type: Sierpiński carpet, Cantor
   set of circles (McMullen maps z^Q + p/z^Q), Cantor set of points.
2. Growth exponents at scale ε: number of Fatou components of diameter ≥ ε,
   growth of β_0(K_s) and β_1(K_s); relation with dim J (article 05).
3. Local shape: π_0(J ∩ B(x, r)) as r → 0 as a computational indicator of
   local connectivity.

## Implementation

Shared engine with article 05 (algorithm A1): a certified cubical tower in
RiemannBasins.jl (§21), with the combinatorial structure of the cubic
subdivision (adjacency across cube faces; S² as a closed cubical complex).
Certification of whole cells (f^k(C) inside a trapping disc) by interval
arithmetic in homogeneous coordinates or by spherical-derivative bounds with
distortion estimates. Persistence of the tower (e.g. Ripserer.jl, cubical).

See the project note `claude/06_julia_shape_estado.md` for status.
