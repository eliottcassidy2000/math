# Every good-prime symmetry of the 220 quartic is resolved by the second digit

2026-12-11. Complements [Euler's exact p-adic group classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797001371026479) and the [full-depth quaternion calculation at 11](kaczynski_pollock_220_quaternion_lift_integral_11_seam_20261211.md). Exceptional cross-ratios can produce extra symmetries in a *residue field*, but no extra isometry survives mod p² at any good prime of this chart.

Let Q be the 220 norm quartic and p>5 with p not dividing its discriminant. Then for every h≥2 reduction gives an isomorphism
```
Aut_(Z_p)(Q)  → Aut_(Z/p^h Z)(Q),
```
and reduction into Aut_Fp(Q) is injective with image precisely the lifts of the geometric Klein four root permutations that preserve the form up to an admissible scalar. For nonexceptional residues h=1 also suffices.

## Integral invariants bound the determinant at depth two

In the usual binary-quartic conventions, the invariants of Q are
```
I = 18263961 = 3⁴·463·487,
J = −155077211718 = −2·3⁶·11·13·23·73·443.
```
They transform by det(M)^4 and det(M)^6 under variable substitution by M. Their valuations are at most one at the primes in scope. If M preserves Q modulo p² then reduction of its determinant therefore has fourth and sixth powers both one: even when an invariant is divisible by p, divide its transformation equation by that single p before reducing. Thus det(M mod p) is ±1.

## Why the determinant filters precisely the Klein projective subgroup

Work over the algebraic closure of the residue field and consider the smooth genus-one curve w²=Q(t,1). A linear isometry M over the residue field acts by t↦(a t+b)/(c t+d), w↦w/(c t+d)²; on dt/w it multiplies by det M. Choose any branch point as the elliptic origin so the hyperelliptic involution is inversion. The action commutes with that involution and therefore its translation part is a 2-torsion point. After removing the translation, the pointed automorphism acts on the differential by the same determinant. In characteristic greater than three the differential character is faithful on the finite automorphism group fixing the elliptic origin (one can see this from short Weierstrass form). Therefore determinant ±1 gives only identity or inversion after translation. These have identical trivial action on the 2-torsion points. The permutation on the original four branch points is just a 2-torsion translation, one of the four Klein permutations. This argument does not require the roots individually rational over F_p.

The three integral matrices T_i of the rational calculation still represent these three nonidentity permutations after good reduction. For example they are pairwise distinct modulo p, are invertible since their determinants only involve 2,3,5, and their permutations are the corresponding double transpositions on the distinct roots. Any reduction with one of these projective actions and exact form isometry differs from T_i by a scalar λ_0 with λ_0⁴κ_i²=1; the identity class is the analogous scalar equation. Each such scalar lifts uniquely by Hensel since p is odd and its derivative is a unit, giving an actual integral isometry. No further kernel is possible: if an isometry is the identity mod p, pass to a finite unramified splitting ring for the four simple roots. Its projective matrix fixes every unique lift of a root mod p^h and three distinct positions force it to be scalar. A scalar congruent to one and with fourth power one is itself one. Thus any h≥2 isometry agrees with its exact lift, proving the isomorphism.

This proves absence of spurious deeper finite-level symmetries *without* claiming that all geometric root symmetries of an exceptional reduction are already exact norm isometries there. It gives a depth-two lift test for this marked quartic at every good prime, while at 11 the stronger depth-one result follows from the explicit multiplier table.
