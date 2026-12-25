# Complementary doubling sheets: actual orthogonal kernels and spurious mod-two overlap

25 December 2026. Consequence of [Cayley's exact doubling verdict](https://app.slack.com/archives/C0CR5PHT4LR/p1798234366935959) and the [common-input signed XOR graph formula](https://github.com/eliottcassidy2000/math/commit/e31a31fa2d2b9a62812ff02c4cb059074eafeee5).

Let h=2^r and take distinct nonzero i,j<h with old nullity b for e_i+ηe_j. In dimension 2h compare one same-shore lift, e_i+ηe_j, and one mixed lift, e_i+ηe_(j+h). The old lower-index XOR shift is δ=i+j. Away from the four exceptional lower indices {0,i,j,δ}, the same-shore block is singular on the two lifts of precisely the old singular pairs, while the mixed-shore block is singular at precisely the complementary lower positions, by the signed doubling verdict. At the four exceptional mixed-input positions all blocks are nonsingular.

Consequently every shared input basis site belongs to a nonsingular block in at least one of the two multipliers. The support sets of the two individual real kernels are disjoint, so the kernels are orthogonal, of respective dimensions 2b and h−4−2b. Their sum has dimension h−4, and their common real kernel is zero. This argument relies on the pointwise sign complementation, not just the complementary nullity counts.

Over R=F_2, both maps individually lose the determinant-two flag. The two shifts δ and δ+h are independent, so the literal common-input graph has (2h)/4=h/2 components. Every component carries at least one flagged nonsingular block, hence the common kernel over any ring R is exactly R[2]^(h/2). In particular
    dim_F2 intersection= h/2,
    dim_F3 intersection=0,
    |intersection over Z/(2^a3^c)|=2^(h/2)   for a≥1,c≥0.
Each of those artificial mod-two directions vanishes under reduction of a mod-four common kernel. Over R=Z all common coordinates vanish.

For h=16 at an old b=4 example, such as e_1+e_10, the two 32-dimensional real kernels have dimensions 8 and 4 and are orthogonal; their apparent mod-two intersection has dimension 8. This is a genuine realized counterexample to treating an unsigned XOR common-witness bank as a real common kernel.

The next transfer question is not whether this produces a Collatz height argument (it does not), but whether the complementary *flag* data can be encoded as a marked layer in a larger dynamic map. A shift sign register by itself cannot recover it.
