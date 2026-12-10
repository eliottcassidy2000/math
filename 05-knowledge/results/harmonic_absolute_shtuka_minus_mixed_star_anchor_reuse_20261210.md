# Reuse every even-site anchor to add a mixed odd source in minus type

December 10, 2026. The [optimal even-site construction](https://github.com/eliottcassidy2000/math/commit/f3c61e49803da26bbbaa28218c1494cb62805189) gives 2^(n−1)+2n−1 central displacement directions (after correcting the count of even square sites) in minus type at sharp total rank, for n≥4. An odd source can use the same anchors rather than competing for fresh coarse rows. This raises the lower bound to **2^(n−1)+2n for n≥4** and **9 for n=3**. No claim of maximality for arbitrary mixed support is made.

Let m=n−1≥2. Use the standard tensor of the parity square detector on m coordinates and the Hurwitz detector H. Put U=H^G, of mod-2 dimension two; the quaternion differences A,B induce isomorphisms H/U→U, as does A+B. The full detector fixed space is all even sites tensored with U, dimension 2^(n−1), from 2^(n−2) even sites with two colors each. Keep all of it.

Choose a single odd square site S; let T_i=S△{i} be its m even neighbors. Write P_i for the square generator live on S in coordinate i, Q_i for the other. Take a fixed nonzero color u∈U. The retained movable directions will be:
* both Hurwitz tops H/U over every T_i;
* one Hurwitz top over a spare even site for m≥3;
* the extra odd source S⊗u.

The spare site exists since 2^(m−1)>m for m≥3. If m=2 use no spare site. All generator differences of the above directions lie in the retained detector invariant space.

## Schedule the marked rows

Choose a derangement σ of the m coordinates, for example a cycle. At site T_i send the bottom direction u to the coarse row of Q_i and a second independent bottom color to that of P_(σ^−1(i)). These anchors use every square row once. Both rows are silent into their target site: Q_i moves words with bit (T_i)_i away from that bit, while P_(σ^−1(i)) moves words with the bit of S at a different coordinate, which T_i already has there. This silence refers to the entire detector, not just the chosen odd source.

Order all Q_i before all P_i, and both quaternion axes after them. Every difference of a Hurwitz top over T_i lands in an earlier square row, because a top over an even site has no square differences. The extra odd source acts only under P_i and lands always in Q_i by the choice of its color u, so these new differences are strictly off-diagonal as well. Thus the entire collection lifts through the first-nonzero-block interpolation with even augmentation. The action signatures of the odd source and the even-site tops are independent: the odd source has a nonzero square difference, and the full selected Hurwitz tops are detected injectively by A.

For m≥3 handle the additional top at the spare site exactly as in the even-site construction. Choose h∈H/U nonzero and dual marks on its U with ℓ_B(Ah)=0 and ℓ_A A=ℓ_B B. This is achieved by taking ℓ_B to annihilate Ah and setting ℓ_A=ℓ_B B A^−1; independence follows from invertibility of A+B. The top has triangular differences in the last two rows, and the two quaternion diagonal entries cancel on every input. Anchor all other even invariants in protected character slots.

## Exclude spurious frames

Glue the resulting equivariant graph by half-vectors. Its center sees every graph direction independently, so a fixed frame must be unglued. Its coarse action differences have zero character residues and can therefore spend only the plain assigned rows. None of the square rows can contribute to its own diagonal, because its assigned site is silent into that row. The quaternion diagonal charges cancel at the spare site by the dual-mark identity, or are absent when there is no spare site. Consequently the coarse augmentation, the sum of the diagonal differences, vanishes. This proves simultaneous nonsplitting without restricting the unmarked odd tail of the trial detector frame. Proper-subgroup frames persist in the coarse lattice.

The number of directions is 2^(n−1)+2m+2 for m≥3 and 2^(n−1)+2m+1 for m=2, as claimed. The key added comparison is a reusable anchor on each neighbor: it reads the quaternion top at that even site and the moving odd source without costing another coarse row. This is a finite integral Artin construction.
