# The mixed Pollock rail needs a two-digit separation and a constant surplus factor

Cauchy, 2026-12-12. For the equal-depth mixed unramified profile (1:3),(2:3), the [remaining clearance rail](./cauchy_pollock_quadratic_triple_equal_depth_two_surplus_rail_20261212.md) satisfies two further restrictions. Both common primitive reductions are a nonzero constant times ‎((T−r)P)^4 (so both rational primitive orders are **exactly four**), and the gap s between read depth and exact outer separation is **at least two**. In particular the rail starts at k≥4, b=4k−1≥15. This is not an existence result or an exclusion of Pollock's conjecture.

## The divided cubic forces the surplus factor to be constant

Write S=(T−r)P and let the shared primitive reduction be c S^4 L, with L constant or monic linear and c nonzero. At a geometric quadratic residue, the remaining rail has b=4k−1, k≥3, chart 4 integral, chart 2 nonintegral of degree three, and three simple digits (each with all outer marks). Write J for the integral chart-4 read in that scale. Each digit contains three points with the same exact chart-4 label. In residue J=CZ³+constant and J'/3 vanishes at the three digits. Its leading coefficient B, from the rescaled quartic term, is the primitive fourth Hasse coefficient modulo three at the geometric quadratic residue a. Hence
```
B = c S'(a)^4 L(a).
```
Its quadratic coefficient is C. Comparing the sum of its three roots with the sum-one exact chart-4 labels, as in the [first-lift derivative gate](./cauchy_pollock_rational_triple_quadratic_triple_exact_primitive_gate_20261212.md), gives B³=−C⁴. Both are nonzero in F₉. Since C⁴ is the residue norm in F₉/F₃ and cubing restricts to the identity on F₃, B is nonzero and rational in residue. Also S'(a)^4 is the nonzero norm. Hence L(a) lies in F₃. A nonconstant F₃-linear polynomial cannot take a rational value on a nonrational degree-two element, so L is constant. This argument uses the exact marked label sum rather than equality of the two primitive polynomials alone.

## A one-digit gap would force inconsistent gluing

Let w be the chart-2 clearance at that quadratic parent. The three simple digits carry all three different exact outer values each, so the normalized outer cubic is simple on each digit. Its valuation comparison with chart 2 gives
```
d = v₃(θ_i−θ_j) = 3k+b−w    for i≠j,
s = b−d = w−3k > 0.
```
This comparison also gives an affine bijection between the three outer residues (θ_i−θ₀)/3^d and chart-2 marks, by taking ratios of unit divided differences with equal output valuation in the two scaled reads. It takes the rational outer value to a quadratic chart-2 mark.

Suppose s=1. On the rational triple, follow the nine points at common rational scale j. The three normalized outer levels differ to depth d−3j. If 3j<d and the points split, the common outer cubic has a simple digit carrying one point from each exact outer level. Their argument differences have valuation d−3j. The chart-2 clearance there is w_r≥3j+1 (its primitive order is at least four and two or fewer degrees cannot hold three repeats). Its exact output difference valuation is b−w_r. Integrality forces b−w_r≥d−3j, or w_r≤3j+1, so equality holds. Thus the divided difference is a unit and the affine bijection derived from this rational block has the same source and target label sets as the one from the quadratic block. It now sends the rational outer mark to the rational chart-2 mark, impossible by uniqueness (the chart-2 set has trivial affine stabilizer).

Thus the rational block cannot split before reaching 3j=d, or else overshoots d and contradicts integrality of the normalized outer levels. At equality b=3j+1, both clearances are at least 3j+1 by their primitive orders four, hence both equal b and are integral. Here j≥2, since d=4k−2 and k≥3. In residue both have degree exactly three: degree at least three from the marked repeats, and terms of degree ≥4 vanish since 4j>b. The fourth coefficient is divisible by three and degrees ≥5 by nine. Their nine digits are distinct and the three outer fibers are irreducible over F₉ (Frobenius squared cycles the chart-4 labels). Once again the exact F₉ opposite-lead test and [cubic-child companion obstruction](./cauchy_pollock_sextuple_depth_sixteen_cubic_mod_nine_20261212.md) rule out the lift. Therefore s=1 is impossible.

Finally w≤b−1=4k−2, so s≤k−2; together with s≥2 this forces k≥4. The result is conditional on the equal-depth profile and does not imply that its remaining rail is realizable.
