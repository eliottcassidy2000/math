# Two clocks in the Collatz tree: first hit and next split

2026-12-02. Exact support, recurrences, and split frequencies, with elementary layer lower bounds. No assumption that all positive integers reach 1. This continues the [adaptive descent work](../collatz_sharp_suffix_envelope_20261202/README.md) and the [inverse inheritance work](../collatz_hereditary_inverse_signatures_20261202/README.md). The use of inverse trees and the study of their growth are classical; see [Applegate–Lagarias, Density Bounds for the 3x+1 Problem I: Tree-Search Method](https://websites.umich.edu/lagarias/doc/3x%2B1trees.pdf). The local three-exit scheme below is an elementary lower bound, not claimed to be strongest.

Cut the outgoing arc from 1 so the component that reaches it is a rooted tree. Use either the usual map (3n+1 on odds, half on evens) or the shortcut map (combine the odd step and its first halving). A split is a node with two inverse children **after the cut**. For split distance count forward moves, including zero if already at a split; assign infinity if 1 is reached first. The formula below also works on integers not known to reach 1.

## Clock 1: first hit of 1

There are no missing finite times: 2^k takes exactly k steps in either convention; 1 takes zero. Whether anyone has infinite first-hit time is the conjecture. Every fixed finite time is realized by finitely many integers, hence has natural density zero; this is why the useful frequency here is the number of vertices at that depth, not its density in all integers.

A single weighted inverse recursion gives both histograms. In the shortcut tree every x has inverse child 2x, and x≡2 mod 3 has the additional child y=(2x−1)/3 unless x=2 (then y=1 has been cut). Let F_x(z,w) count descendants by the number of even and odd shortcut transitions, with respective weights z and w. Then
\[
F_x=1+zF_{2x}+\mathbf1_{x\equiv2\ (3),\ x\ne2}\,wF_{(2x-1)/3}.
\]
The root series F_1(z,z) counts shortcut time, and F_1(z,z²) counts usual time. An odd shortcut takes two usual steps; the weighted depth of each starting integer counts both without introducing any extra starting integers. In both cases F_1=1+z+z²+z³F_8 with the appropriate second variable. The time histogram through 12 is:

| time | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| shortcut | 1 | 1 | 1 | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 12 | 18 | 24 |
| usual | 1 | 1 | 1 | 1 | 1 | 2 | 2 | 4 | 4 | 6 | 6 | 8 | 10 |

Doubling injects every level into the next. The following gives an elementary exponential lower bound at *every* sufficiently large level, not just along a subsequence.

## The split skeleton and three disjoint exits

In the shortcut tree, from a split x, the even inverse arm reaches the next split 4x in two steps. The odd arm at y=(2x−1)/3 has three types:
- x≡2 mod 9: y≡1 mod 3 and the next split is 2y, after two shortcut steps from x.
- x≡8 mod 9: y≡2 mod 3 and is itself the next split, after one shortcut step.
- x≡5 mod 9: y≡0 mod 3 and its descendants are an infinite doubling ray with no other split.

All three occur already in the basin: 128, 8, and 5, respectively. Thus consecutive splits on a downward inverse path in the shortcut tree are **only one or two steps apart**, even though a seed can be arbitrarily far from a split. The dead ray does not contain a pair of consecutive splits.

Starting at a split, follow the even spine through the three split sites x,4x,16x, then onto 64x. Multiplication by 4 cycles the residues 2→8→5→2 mod 9, so among those first three sites exactly two have a live odd exit. Take the next split on each of those odd exits together with 64x. These three subtrees are disjoint. Their depth offsets are:

| x mod 9 | shortcut weights | usual-time weights on the same shortcut tree |
| ---: | --- | --- |
| 2 | 2, 3, 6 | 3, 4, 6 |
| 8 | 1, 6, 6 | 2, 7, 6 |
| 5 | 4, 5, 6 | 5, 6, 6 |

For 0<z<1, the third row minimizes the sum of z to those offsets in either convention. The only non-coordinate comparison is the second row: z−z⁴≥z⁵−z⁶ for shortcut weights, and z²−z⁵≥z⁶−z⁷ for usual weights. Let λ and μ solve
\[
\lambda^{-4}+\lambda^{-5}+\lambda^{-6}=1,\qquad
\mu^{-5}+2\mu^{-6}=1.
\]
They are approximately 1.24985 and 1.21486. For a split subtree there is at least one node at every depth (doubling). Induct on depth k, using the three exits for k≥6 in the shortcut case and k≥7 in the usual-weight case. The sums at z=1/λ and z=1/μ are at least one, giving lower bounds λ^(k−5) and μ^(k−6) in those respective subtrees. Attach the three-step root stem to 8 to obtain lower bounds λ^(k−8) and μ^(k−9) for the whole tree (for k≥3). The usual-time column counts depths in a weighted shortcut tree, not gaps between actual splits of the usual graph.

## Clock 2: next split towards 1

Write v₂(n) for the exponent of 2 in n. The exceptional root stem is {1,2,4} for shortcut and {1,2,4,8} for usual steps, with no split before 1. Outside the respective stem:
- Shortcut: if n≡2 mod 3, distance is zero. If 3 divides n it is v₂(n)+1, because every halving stays divisible by 3, and the next odd move lands at a split. Otherwise the distance is one: both an odd move and the halving of an even number congruent to 1 mod 3 land at 2 mod 3.
- Usual map: actual splits are n≡4 mod 6, excluding 4. Nonmultiples of 3 that are not split have distance two exactly for n≡2 mod 4 and distance one otherwise. Indeed all odd n outside the stem go straight to a split, and an even nonmultiple of 3 not already split halves either to an odd number or to an even split. For multiples of 3 the distance is again v₂(n)+1.

All nonnegative integer distances occur. Their natural densities among positive starting integers are exact:

| distance | 0 | 1 | 2 | k≥3 |
| --- | ---: | ---: | ---: | ---: |
| shortcut | 1/3 | 1/2 | 1/12 | 1/(3·2^k) |
| usual | 1/6 | 7/12 | 1/6 | 1/(3·2^k) |

For shortcut k≥2 the whole density is the multiples of 3 with valuation k−1. For usual k=2, add the n≡2 mod 4 with n≡2 mod 3, doubling the contribution. For usual k=1, the odd starts give 1/2 and the nonsplit even nonmultiples with v₂≥2 give 1/12. The finite excluded stems have density zero. The same formulas would hold in the limit after conditioning on a cofinite set, but are not asserted to be the densities conditional on membership in the basin.

If "nearest" means either direction on the shortcut tree rather than forward, the finite distance outside the stem is unchanged: a multiple of 3 has no split anywhere below it, and elsewhere the forward distance is already zero or one. The three stem vertices have respective undirected distances 3,2,1. In particular learning the next split is strictly less information than learning the total stopping time. Even the entire finite clock-2 statistic is a local arithmetic test, not a termination criterion.

Replay: node replay.js prints both layer histograms through 26, verifies disjoint inverse generation on that truncation, and cross-checks both split-distance formulas against forward iteration on the first 100,000 starts.
