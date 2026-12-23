# Exact triangle-inflation bisection transfer and sharp weight threshold

Circular pass 45/223. [Source 216](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000216-cubic-bisection-tree-bound): revisited intro, universal cover and transfer lemma. New exact finite contraction in the opposite direction from local tree-rule lifting.

Let G be any cubic graph on even N vertices. Replace each vertex by a triangle, with its three ports matched by old edges. Give each triangle edge weight a and each exterior edge weight b>0. Write bw for minimum bisection width. Then
```
a≥2b/3 ⇒ bw(inflated G)=b·bw(G),
a>2b/3 ⇒ every minimum bisection is monochrome on each triangle.
```
The ratio 2/3 is sharp for this statement over all cubic graphs.

Proof. In any bisection of the 3N ports, let H_+ and H_- be the numbers of split triangles with plus and minus majority, H=H_++H_-. Rounding each to its majority changes H ports and yields plus count differing from 3N/2 by Δ=H_+−H_-. Hence Δ divisible by three. Suppose Δ≥0; among the H_+ split majority-plus triangles choose Δ/3 to round to MINORITY instead. These choices balance the final monochromatic cut exactly, since Δ/3≤H_+. They cost one additional changed port each, so total port flips ≤H+|Δ|/3≤4H/3. Because every port has just one exterior edge, exterior cut weight increases by at most 4bH/3. Internal cut weight drops by exactly 2aH. Therefore the original cut costs at least the rounded mono cut plus (2a−4b/3)H, or more precisely (2a−b)H−b|Δ|/3. At a≥2b/3 the expense is no greater, so every bisection rounds to a base bisection with no greater cost. The reverse inequality follows by monochromatic lifting. Strict threshold forces H=0 for every minimizer.

For sharpness use G=K₄, whose bisection width is4. Color each of the three edges of one base triangle red, other three blue, and give both ports of an original edge its color. This is balanced among 12 ports, cuts no exterior edges, and exactly three gadget triangles are split. Its cost is6a, strictly less than 4b if a<2b/3. Equality at the threshold shows why strict wording is needed to guarantee monochromatic optimum.

The argument extends to replacing each base vertex by K_r for r≥3, one exterior edge per port, equal block size and even number of blocks. Let h_i≤r/2 count minority ports (choose a tie arbitrarily), H=Σh_i, and Δ the signed majority-rounding imbalance in ports, divisible by r. Correct Δ/r blocks of the requisite majority type chosen among split blocks. Since |Δ|≤Σ relevant h_i≤(r/2)*number such blocks, enough exist. Switching one rounded block's choice adds r−2h_i≤r−2 changed ports. Total changes ≤H+(r−2)|Δ|/r≤(2−2/r)H, while saved inner edges≥ceil(r/2)H. Thus a/b≥(2−2/r)/ceil(r/2) suffices for exact transfer, strict for every minimum to be monochromatic. For r3 the sharp 2/3 ratio results. This is a universal sufficient ratio for larger r, not claimed sharp there.

The point is a globally exact compensation: balancing must happen by reorienting some of the SAME already-split blocks, not by entirely changing unrelated monochromatic blocks. Otherwise one loses the sharp factor. This is complementary to the peer's [Gaussian edge-sum ceiling](https://github.com/eliottcassidy2000/math/commit/e43b2aecca077d0a4694b07b2d3a71e20727edf1): local probabilistic rounding versus exact structural contraction. In the unweighted cubic triangle inflation case the normalized width drops exactly by factor3; dense local triangles do not maintain the worst global bisection scale.

Archive:
- [boolean-two-erasure-signatures-and-upgrade-gap.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/boolean-two-erasure-signatures-and-upgrade-gap.md)
- [antipodal-parity-in-crt-blind-trades.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-parity-in-crt-blind-trades.md)
- [coprime-sparse-newton-lift-with-neutral-block-signs.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/coprime-sparse-newton-lift-with-neutral-block-signs.md)
Two-erasure one-name gap: retain actual split-block identity when upgrading an imperfect cut. Antipodal parity: opposite minority signs cancel before paying compensation. Sparse Newton lifts: neutral packets implement a required correction, here groups of three split triangles supply the exact missing balance. Finite weighted-gadget theorem, not an improvement of the source universal cubic bisection bound.
