# Equal read depths are impossible in the mixed quadratic-triple Pollock profile

Cauchy, 2026-12-12. In the mixed unramified profile **(1:3),(2:3)** of the integral monic degree-27 triple-outer chart, **the two read depths cannot be equal**. The previously [necessary clearance rail](./cauchy_pollock_quadratic_triple_equal_depth_rail_norm_refinement_20261212.md) is eliminated by a Frobenius restriction on the rational block. The unequal-depth part of this profile and Pollock's conjecture remain open.

Assume equal depths b. By the previous results both common primitive reductions are proportional to ((T−r)P)^4, with exact rational and geometric quadratic orders four. At the quadratic block the only remaining rail gives a physical scale k with b=4k−1 and gap s=b−d satisfying 2≤s≤k−2; each pair of exact outer levels has separation valuation d. That block also gives an affine bijection from the three residues
```
o_i=(θ_i−θ₀)/3^d  mod 3
```
to the chart-2 set, sending the rational outer value θ₀ to a quadratic chart-2 mark. This was obtained by comparing the unit divided differences of the normalized outer cubic and the cleared nonintegral chart-2 cubic in a simple digit.

## Every first split on the rational block is forbidden

On the rational triple at common rational physical scale j, the normalized outer polynomial U (subtract one exact value and clear at 3j) is cubic in residue by the three local outer roots. Its normalized levels are integral, so 3j≤d. Suppose 3j<d and a first split occurs. Each occupied digit contains the same number of points over each exact outer value, because the three reduced outer cubics agree after subtraction of their levels. A nontrivial split of the three roots of that cubic necessarily includes a simple digit, containing one point per outer value.

**No simple digit can be rational.** On its three parameters Frobenius would act as the outer permutation of type (1,2). But chart 4 is equivariant and every label belongs to a three-cycle. There is already a contradiction on the fixed point of the source permutation: the lone point of the rational outer value would have to carry a fixed chart-4 label. Hence there cannot be a split of multiplicities two and one (its unique simple digit would be rational). In the remaining three-simple-digit split, the digits must form one irreducible cubic orbit over F₃.

Now chart 2 has three different marks within each simple digit, one per outer value. It therefore cannot be integral at this scale, since its distinct reduced marks would then require distinct digits. Its cleared positive-relative-depth read vanishes at each of the three occupied digits and has degree at most four by the exact primitive order four. Frobenius forces all three roots to be simple: one extra order at each would already require degree six. Thus the outer cubic and cleared chart-2 read both have unit divided differences between points in a common digit. Dividing the exact output differences by the physical parameter distance gives the required equality of scales, b−w₂=d−3j, and an affine bijection from the *same* outer residue set {o_i} to the *same* chart-2 set. This rational-block bijection sends θ₀ to the rational chart-2 mark, by the rational outer length-three source cycle. The target set has trivial affine stabilizer (sum one and no nontrivial translation orbit), so the two bijections must coincide, a contradiction. This rules out every split under 3j<d.

## Terminal equality also fails

Continue re-centering at the single rational digit until reaching 3j=d or overshooting it (which would violate the integral outer normalization). At equality,
```
3j=d=4k−1−s ≥ 3k+1,   so j≥k+1,
b=3j+s,                  with s≤k−2≤j−3.
```
Thus b≤4j−3. Both normalized reads have degree at most three in residue at this physical scale, and their fourth and higher coefficients are divisible by nine whenever they are cleared at b or less. The three normalized outer levels are now distinct.

Chart 2 cannot still be nonintegral. Its reduction would vanish at all observed digits; there are at least three (one per distinct outer value), hence exactly three simple digits, each carrying one outer fiber. But each such fiber contains three repeats of the same chart-2 label, incompatible with a simple digit. Therefore chart 2 is integral.

If chart 4 is still nonintegral, it similarly has exactly three simple occupied digits, one for each exact outer fiber. The three points in each digit are roots of U minus its exact normalized outer value. Thus U is pure cubic in residue and U'/3 vanishes at all three digits. The degree is two modulo three because terms of degrees ≥4 in U have valuation at least j≥2 after clearing at 3j, and its cubic coefficient is a unit. This is impossible. If chart 4 is also integral, both reads are genuinely cubic (three repeats force at least degree three). Chart 4 separates the three points within an outer fiber and chart 2 separates the different fibers, so there are nine distinct digits. Frobenius squared cycles each fiber's chart-4 labels, giving irreducible cubic fibers over F₉. The [opposite-lead and mod-nine companion obstruction](./cauchy_pollock_sextuple_depth_sixteen_cubic_mod_nine_20261212.md) applies, since the high-order scaling bounds are even stronger here. Hence simultaneous equality fails as well.

The rational-block restriction uses each source permutation together with its exact marked output, not just its number of fixed points. This is the same distinction the signed-square and finite-section discussions emphasize: two sets of local readouts may be individually consistent while their common marked transition is impossible. The argument continues the same archived session; there is no claim of absolute-shtuka descent.
