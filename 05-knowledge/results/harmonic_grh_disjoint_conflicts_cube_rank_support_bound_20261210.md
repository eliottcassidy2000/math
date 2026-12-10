# Disjoint conductor conflicts bound both cube rank and support

December 10, 2026. [Gauss's second-layer obstruction](https://github.com/eliottcassidy2000/math/commit/0d32ea22f5c03954b44aac34348859788906fed0) and his 28-tap reduction isolate what a sparse array has left to repair. The 28 boundary, and in fact every support below 32 for the four-axis example, can be ruled out without checking its individual seven-mark tables. The key is that independent nonnegative multiplicity choices can kill *different summands on different disjoint conflicts*.

Work with a real primitive probe which is complete against every nonnegative integer multiplicity vector, and a conflict graph on its k final cyclic kernels as in the [translated two-axis theorem](https://github.com/eliottcassidy2000/math/commit/563165874c3a70c8f90c5034c2eacdf379d918d0). The tensor difference on one axis is a translate of δ_a−δ_b within a final-kernel fiber; a product of such words across all axes is a pure difference cube. If the conflict graph has a matching of size r, then no sum of at most r pure cubes can be complete.

Indeed assign a distinct conflicting pair to each summand. On that pair, the two-axis translated rectangle has a nonzero nonnegative integer combination of primitive restrictions that kills it (or an individual primitive restriction already gives zero). Take the product of those independent multiplicity choices across the disjoint pairs and choose any primitive restrictions on remaining axes. The full sum over characters factorizes term by term. For each summand its assigned pair contributes zero, so the same positive multiplicity vector kills every summand simultaneously. This uses independent choices of character restrictions, not independence of the associated cyclotomic fields. Scalars on the cubes are immaterial.

## Two conflicts force at least 2^(k+1) taps

Suppose there are two disjoint conflict edges and support <2^(k+1). Since every nonzero final coset block has at least 2^k entries, only one such block is present, and it must be the identity block: the identity coefficient of a complete probe is nonzero by averaging all primitive multipliers. Choose an axis which uses more than two addresses; one exists because a minimum cube cannot be complete.

The identity slice on this axis is complete on the remaining axes by Gauss's group-averaging argument and still has at least one conflict. Its support is thus at least 3·2^(k−2). Each other nonzero slice has at least 2^(k−1) entries. With four nonzero slices the budget is already exceeded, so there are exactly three. If either nonidentity slice exceeds the minimum, the next allowed size is 3·2^(k−2); summing these sizes with the identity slice gives at least 2^(k+1), again excluded. Thus both nonidentity slices are pure minimum cubes. Zero sum in the chosen axis writes the full table as
    (δ_a−δ_0)⊗C_1 + (δ_b−δ_0)⊗C_2.
This contradicts the two-cube cancellation lemma. In particular the previous 28-tap boundary at q=11305 is impossible, and the remaining range for that conductor is 32–36 from this argument.

## A higher matching-size lower bound

Let L_r denote the following universal lower factor relative to 2^k for a graph with a matching of size r:
    L_0=1,  L_1=3/2,  L_2=2,
    L_r=(L_(r−1)+11/4)/2   for r≥3.
For example a matching of size three needs at least (19/8)2^k, and a matching of size four at least (41/16)2^k. The factors tend to 11/4. These are not claimed sharp.

To prove the induction, in a candidate below the new bound choose an enlarged axis as before. Its identity slice still has a matching of size ≥r−1, so it costs at least L_(r−1)·2^(k−1). Four or more slices already exceed the budget. With three, the two remaining slices have combined size <(11/4)2^(k−1). Gauss's support gap implies they are both minimum or one is minimum and the other is second-layer (a slice above that layer costs at least (7/4)2^(k−1)). The second-layer classification expresses that slice as a sum of at most two pure cubes: a three-tap word splits into two differences, and a signed six-cycle splits into two rectangles sharing one canceled contact. Thus the full table is a sum of at most three cubes, impossible for r≥3. Multiple nonzero coset blocks cannot invalidate the induction: there are at most two below these factors, while the identity coset alone is complete. Restricting to it preserves completeness by summing extensions, so one may run the argument there with no increase in support.

This matching bound is complementary to conflict-star results based on trace signs. It constrains the additive decomposition of the probe, rather than requiring each individual Fourier multiplier to lie in a prescribed half-plane. It does not assert that actual zeros ever realize the obstructing multiplicity patterns.
