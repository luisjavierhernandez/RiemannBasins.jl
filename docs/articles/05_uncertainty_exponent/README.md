# 05 — Uncertainty exponent of basins on the Riemann sphere

Working title: *Uncertainty exponents of rational maps on the Riemann sphere
and the accuracy of basin measures* (provisional).

## Aim

Define and compute the uncertainty exponent α = 2 − dim_B J(f) of a rational
map on P¹(ℂ) with the chordal metric and the cubic subdivision of S², and use
it to explain the convergence rate of basin measures (RiemannBasins §15) and
of the failure probabilities P_fail of article 04.

## Plan

1. Theory
   - Chart-free box dimension on S²; Möbius invariance (bi-Lipschitz for the
     chordal metric).
   - Cubic-mesh lemma: the cells of level n are comparable to chordal balls of
     radius 2⁻ⁿ (uniform constants) ⇒ cell counting gives dim_B.
   - Uncertainty fraction on S² (ε-neighbourhood area of J) ~ ε^α; error of a
     level-n basin measure ≤ area of the cells meeting J ~ 2^(−nα).
   - Hyperbolic case: escape-rate/pressure picture (area not yet captured after
     n iterations ~ e^{n P(2)}; dim_H J = zero of P(t)).
2. Algorithms (package §21)
   - Adaptive quadtree on the six cube faces refining only boundary cells;
     certified "does not meet J" via trapping discs (§7b).
   - Uncertainty fraction from random ε-pairs on S² (Haar), for comparison
     with planar literature.
   - Pressure/Bowen estimator from preimage trees (hyperbolic validation).
3. Experiments
   - Newton z³ − 1 (planar values in the literature ≈ 1.42–1.44), z² + c
     examples, CGS cubic family (Newton and Halley), parameter planes.

See the project note `claude/05_uncertainty_estado.md` for status.
