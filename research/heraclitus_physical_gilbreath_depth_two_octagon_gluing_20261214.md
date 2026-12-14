# Physical depth-two Gilbreath gluing: two rational linear modes and a quadratic mode

This computes compatible tuples on the actual depth-two adjacency graph, the separate question left by [Cauchy's common-input coincidence theorem](https://github.com/eliottcassidy2000/math/blob/6f501370eab7a0a7dd729ce054c219d4b0b33ec5/research/gilbreath_all_chamber_common_coincidence_integral_basis_20261214.md). It is not the three-comparison order hexagon. Use adjacent increments x=B−A, y=C−B, z=x+y, w=x−y; keep the common translation A separately. The apex is ||x|−|y||. The four wall lines x=0,y=0,z=0,w=0 form eight sectors, and all sectors occur on positive triples by adding a common sufficiently large constant. Each label occurs twice around the cycle. On its own facet the change of apex formula is ±2 times that wall's marked linear form.

**Use the actual divided repair on each wall.** For x,y,z the ideals are I_d=(2d,d²), since each is a difference of two named heights. On w=0, the outer comparison is an arithmetic-progression test: w=2B−A−C. By the [depth-two repair](https://github.com/eliottcassidy2000/math/blob/a924ab4b8f6fd68f1ec9b352b41ade694c60d8ea/research/rule90_fold_minimal_lambda_seam_and_order_generator_20261214.md), or the [integral multiset formula](https://github.com/eliottcassidy2000/math/blob/16f44f7a8105bae15ecd1733988075a3006ffb59/research/rule90_integral_virtual_multiset_lambda_overlap_20261214.md), its ideal is J=(2w,F,x²y²) with F=x²+y². In particular J is not (2w,w²). It becomes (w,x²) after inverting 2. The multiset in this case compares two copies each of A,C against four copies of B; shifting both alphabets by −B produces the stated ideal. Work in R=Z[x,y]; keeping A just tensors the underlying calculation with Z[A]. Coordinate-power lifts, where relevant, are still in the original heights.

Let E be edgewise compatible chart tuples and H the algebra generated over R by the repaired one-wall positive hinges h·1_(d>0). This is a generous generating algebra: it has a separate marked generator bank for every wall, not just the native two inner outputs and the apex. Neither E/H nor the restriction statements below assume those two generation problems are identical.

## Presentation by opposite jump sums

As in the [hexagon computation](https://github.com/eliottcassidy2000/math/blob/c6a8d43d05b387b601ffd17b150bfe47fa64cdd0/research/heraclitus_dependent_three_fold_hexagon_glue_torsion_20261214.md), add the two oriented jumps on opposite walls of each label. This maps E onto
M = {s_d ∈ I_d : sum s_d=0}, with I_w=J, by integration around the octagon. The kernel is constants plus single hinges. Every product of two distinct positive hinges gives a pair boundary in I_d I_e(e_d−e_e). For any product on more walls, the intersection of the chosen open positive semicircles is empty or one arc with two distinct boundary labels. Its weight belongs to the product of those boundary ideals, so it gives no new relation. Thus E/H = M/N as modules, where N=sum_(d<e) I_d I_e(e_d−e_e).

## Rational degrees

First replace all four ideals by their principal wall ideals (d). The resulting kernel modulo pair boundaries is first Koszul homology of (x,y,z,w). Integral elementary operations change this sequence to (x,y,0,0), so it is two copies of R/(x,y) in degree one, with no higher-degree part.

Over Q let q be the extra component s_w modulo w. The map M→x² Q[x] is onto: the vector H₀=(−x²,−y²,0,F), ordered x,y,z,w, maps to 2x² and its multiples supply the whole target. Pair products with w project onto x³ Q[x], because d mod w is x,x,2x for the other three walls. If a class lies in the kernel of the resulting map to x² Q[x]/(x³), subtract suitable pair boundaries to get an element of the principal kernel. The additional relations have degree at least three (they use the quadratic part of J and another wall), so they do not kill either degree-one class. Thus the rational defect has dimension two in degree one, one in degree two and zero in all other degrees.

## Integral degree two

Write K for the degree-two principal kernel, with all four ideals (d). It has rank five: the direct sum of four copies d·R₁ has rank eight and the sum onto R₂ has rank three. Its pair boundaries form the whole K by the same Koszul calculation. In degree two N=4K because every product of ideals in that degree uses the generators 2d.

The even-coefficient part of M₂ is 2(K⊕ZH₀): divide by 2; on the last component wR₁+ZF is a direct sum (evaluate at x=y to see uniqueness of the F coefficient), and subtract the matching multiple of H₀ to land in K. Modulo 2 the first three entries are multiples of x²,y²,z² and the last is a multiple of F≡z². The sum relation leaves exactly two binary coordinates, realized by H₀ and H₁=(x²+2xy,y²,−z²,0). Thus
M₂=2K + ZH₀ + ZH₁.
Here H₁ is primitive in K (its coefficient at x² in the first entry is one). Consequently
(E/H)₂ ≅ Z ⊕ Z/4 ⊕ (Z/2)^4.
The free summand is represented by H₀; the order-four generator may be H₁. The calculation is transverse to the common translation.

In the formal four-switch cube (with the same wall ideals), the degree-one supported coefficients on two or more labels vanish, because they would have to be multiples of two distinct linear walls. Thus restriction from the formal cube cannot supply either of the two physical degree-one classes. This statement does not identify the cube's degree-two image. In particular, one must not infer integral intersection membership just from the congruence F≡z² modulo 2. The latter polynomial z² is not in J in degree two: if z²=2wL+bF, substitution at x=y forces b=2, while reduction mod 2 forces b odd.

[Cauchy’s independent degree-one result for the **actual three-output algebra**](https://github.com/eliottcassidy2000/math/blob/db625087a014746f8efd5ec39414ed6b093d80f3/research/gilbreath_physical_eight_sector_linear_gluing_defect_20261214.md) has rank three, not two: its denominator is smaller. The actual outputs and all their divided reads lie in the hinge-generated algebra (the repaired ideals are stable, and the hinges give the individual wall jumps), so the degree-two defect computed here is a quotient of the corresponding actual-output defect. It need not equal it.

The defect measures failed simultaneous generation even after each true adjacent wall is repaired. It does not make the common-input scheme wrong, force the prime tape to occupy a particular sector, or construct a global shtuka.
