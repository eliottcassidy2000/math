# Project 03: kernel motion helps bound the descended discriminant

Combine the [descended powered-root field](https://github.com/eliottcassidy2000/math/commit/543fed38e5244066b321714ae81f779940f37df2) and [weighted root motion](https://github.com/eliottcassidy2000/absolute-shtuka/commit/e338d4447c231e964f6a7f72164cddbcabac50aa). Let K be the original splitting field, G its Galois group, F the field of surviving powered roots in a residue class, and H=Gal(K/F), a normal subgroup. Let m_j(g) count how many roots in original orbit j the element g moves.

For weights w_j≥0 the exact condition for the conductor comparison **level by level for every subgroup** I≤G is
```
Σ_(g in I) Σ_j w_j m_j(g) ≥ |I| − |I∩H|.
```
Indeed, divide by |I| and use Burnside on the original root factors. On the quotient regular action of G/H, an element of H fixes all points and an element outside H fixes none, so after dividing by [F:Q] the regular conductor term is 1−|I∩H|/|I|. Summing with the nonnegative coefficients of the ramification-group Artin conductor formula gives
```
v_p(disc F) ≤ [F:Q] Σ_j w_j v_p(disc Q(root_j)).
```
One can replace the individual field exponents by the respective polynomial exponents; no cross-resultants are charged. This is the finite subgroup optimization, not a characterization of ramification groups realized in every number field.

A requirement that each element outside H have weighted motion at least one is sufficient but **not necessary**. Unlike the full-field motion rule, powers lying in H can still move original roots, and this motion pays for the quotient conductor when averaged.

## Exact regular cyclic prime-power case

Suppose G=C_(p^a) acts regularly on one original root orbit and the quotient has order p^b, 1≤b≤a. A subgroup of order p^k has original fixed-space loss p^a(1−p^(−k)), and normalized quotient loss max(0,1−p^(a−b−k)). For k>a−b their ratio is
```
(1−p^(a−b)·x) / (p^a(1−x)),   x=p^(−k).
```
This increases as k grows, so the full group is the extremizer. The least weight is (1−p^(−b))/(p^a−1), giving the sharp universal subgroup factor
```
v_q(disc F) ≤ [(p^b−1)/(p^a−1)] · v_q(disc K).
```
Here q is the rational prime whose discriminant valuation is measured, separate from the group prime p. Applying the pointwise sufficient rule would instead give factor p^(b−a).

## Sharp example inside the powered-root operation

Take K=Q(ζ₅) and α=ζ₅−ζ₅⁻¹. Then α² has the two values (−5±√5)/2 under conjugation. The original root polynomial is X⁴+5X²+5, Eisenstein at 5; its four roots generate K, and G=C₄ acts regularly. For any even period L, the two distinct values of α^L generate F=Q(√5): their absolute values differ. They both survive in the residue-zero class of the integral trace recurrence u_k=Tr_(K/Q)(α^k), with normalized grouped coefficients two. Thus H is the subgroup of order two and the exact regular quotient factor is **1/3, not 1/2**.

At the prime 5 the original polynomial discriminant is 2000 and has exponent 3; K is totally tamely ramified of degree four there and its field discriminant also has exponent 3. The descended quadratic discriminant is 5, of exponent one, so equality holds at 5. Here the kernel involution moves all four original roots but neither powered base. Losing original root labels after grouping does not mean their motion is irrelevant to bounding the remaining field.

This points to a concrete source choice: use the quotient conductor bound only in the normalized nondegenerate branch, and keep the original field for the released period and the integral root-bound branch. It is not a Lean rebuild or a recovery claim for inactive generators.
