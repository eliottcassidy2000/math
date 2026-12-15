# Marked norm cubes: the Zeckendorf–Ferrers box and the determinant-cover test line

## The shared operation

The [Zeckendorf–Ferrers golden-norm archive](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) identifies canonical seeds of norm (-M) with ideals of norm (M) in Z[φ]. For three distinct split primes (p_i) (take 11, 19, 29), the (2×2×2) Ferrers box at (M=6061) has a *marked* switch at each axis: replace (P_i) by its conjugate without changing (M). The valuation at (P_i) reads precisely whether that switch was used, if we start with all conjugate choices. The unsigned norm sees none of the three marks. These switches are on the exponent box, not edits to adjacent digits in the resulting canonical word.

The [determinant-cover calculation](https://github.com/eliottcassidy2000/math/blob/6674c84c4755d4d10b42a69d128f5bc8fa1a793e/research/eight-plane-det-cover-complete-saturation-by-splitting-test-line.md) supplies a different carrier for the same marked cube. In the general test line, let Q be its smooth pullback conic and let G be the Klein four acting on Q. The three endpoint marks are the fixed pairs for the three nonidentity involutions (g_i). Choose twelve distinct free G-orbits, with one X root in each. For each selected mark i, use a different free orbit and replace its X root a by (g_i a) in the Y restriction. In a coordinate where (g_i:z↦-z), the replacement ratio is (r_i=(z+a)/(z-a)).

- The full norm of (r_i) is 1, since (r_i(z)r_i(-z)=1).
- The half-norm at mark i is (r_i(0)r_i(∞)=-1).
- At either other mark, (g_i) interchanges the two fixed points, so the half-norm is +1 there.

Products of the (r_i) still give binary sextic restrictions on Q, with one root per free orbit and all branch-endpoint values nonzero. The same compatible-extension argument in the cited proof applies: simple restrictions and distinct orbits on Q, plus independently variable quartic corrections for the normal jets on Q and the off-Q avoidance conditions. Thus all eight sign words occur on test lines, allowing different members of the same connected marked deformation family. This is not eight lines asserted on the pinned surface.

## Integral consequence

For a switch set J, take the section (w=D_X). Its three intersections with ((C_0^+,C_1^+,C_2^+)) form the *complement* of the switch indicator: each entry is one if the corresponding switch is off and zero otherwise. In particular, switching exactly the other two marks gives a coordinate unit vector. Transport these three integral test classes back to the pinned cover along paths in the marked smooth proper family. The (C_i^+) are globally marked, so the pairings are unchanged, though the transported test classes need not come from algebraic curves at that point.

Consequently the three plus classes span an integrally split summand in integral cohomology modulo torsion: take the three pairings as a left inverse. For any modulus m≥2 a nonzero coefficient vector mod m gives a nonzero class mod m, and each individual denominator of a rational combination is read by one of the three pairings. This strengthens the single 3-division test for the all-plus sum, without excluding fractional combinations that also use minus sheets or exceptional curves. The full marked lattice saturation quotient from the cited source is (Z/2)³; this note neither recomputes the even glues nor identifies the fourfold residue.

Thus the reusable dictionary is: fixed unsigned norm → independently switchable marked factors → dual coordinate tests. The golden Ferrers box gives factors and valuation readers, while the cover requires explicit units on the conic and intersection readers. Equal counts alone give no transport between the two geometries.
