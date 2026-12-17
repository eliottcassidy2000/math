# The complete four-mask feedback frontier over all moduli

In the prepared four-site [Gilbreath mask](https://github.com/eliottcassidy2000/math/blob/67aaec3582be59c936d85a46ae16cd153feab92d/research/gilbreath-mod-five-four-mask-bits-exact-five-error-correcting-reads.md), allow zero, separate repeated measurements, and one corrupted symbol. This completes the [previous scan through 30](https://github.com/eliottcassidy2000/math/blob/c63044eeab485024f7e3fafd4d722407e0dd613c/research/gilbreath-four-mask-feedback-only-moduli.md) for all moduli.

**Four reads with feedback but not with a fixed bank are possible exactly at moduli 14, 20, 21, 42.** All four have adaptive optimum exactly four. So 42 is the only additional modulus above 30. Below modulus 17 the complete adaptive optimum, in order from modulus 2 through 16, is

    9,8,6,5,7,5,5,5,5,4,5,4,4,4,4.

Every modulus outside the 71-element set C defined below has optimum three. Within C, every modulus above 16 has optimum four except 18 (optimum five).

## Finite reduction and exact proof

Put P(f) = {product of selected entries of f}, retaining the 16 named subsets. With three reads and one lie, the first row must be injective: two masks with the same first answer can be kept indistinguishable for the two remaining rounds, spending at most one lie per mask. Conversely repeat an injective row three times and take the majority.

An injective row must touch every site. The only addresses with a nontrivial integer factor at the fourth site are 13,14,15, and none of the factors can be removed. The three integer rows are (14,10,6,2), (15,11,7,3), (16,12,8,4). Their subset products are distinct over the integers. A row fails exactly for the moduli dividing one of the nonzero pair differences. Intersecting the three divisor sets (omitting 1) gives C, exactly 71 moduli with maximum 672. The proof therefore checks all moduli, not just a chosen finite window. This is a marked comparison: the bad-modulus test is made on differences of the *same* integer lift, before any local reduction. Local coordinate collisions alone need not survive stacking the CRT reports.

For q in C, the exact feedback state is (C0,C1): masks compatible with zero or one wrong answer so far. A report y with honest fiber M gives (C0 ∩ M, (C1 ∩ M) ∪ (C0 ∖ M)). Keep both sets at every internal node. With r reads left, the disjoint-transcript bound is |C0|(1+r(q−1))+|C1| ≤ q^r; this holds for adaptive trees, since the first wrong-answer position and its report name specify distinct transcripts for any fixed mask. The replay checks every distinct legal partition, including nonunits. It independently runs each winning tree on truthful replies and every one-symbol substitution. Fixed four reads are tested by distance ≥3, or equivalently by the K4 of injective two-row comparisons. The fixed calculation includes repeated measurements.

[Executable replay](https://github.com/eliottcassidy2000/math/blob/6daaed020d27ea21504e4876ef6d3810585d1adf/research/verify_gilbreath_four_mask_all_moduli_feedback.mjs). This is a finite readout theorem, not a sieve result or a claim about the realized prime masks.
