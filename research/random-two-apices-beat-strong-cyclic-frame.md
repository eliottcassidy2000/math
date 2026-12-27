# A cyclic two-apex frame is never globally optimal from founder order eight

Let B be any strong n-tournament, n≥8. Keeping B and its labels unchanged, there is a strong extension on the same n+2 vertices with strictly more Hamilton paths than its cyclic frame B→x→y→B. Thus at these orders **any** strict local maximum obtained by cyclic framing is automatically a nonglobal trap; no comparison founder is needed. This does not prove local maximality for infinitely many founders or give a low-cost path to the improved completion.

## Balanced completion and exact mean

For each of x,y choose its out-neighbors in B independently and uniformly among subsets of size floor(n/2) or ceil(n/2), mixing those two sizes equally when n is odd. Choose x–y fairly and independently. Every completion is strong because both new vertices have in- and out-neighbors in the strong founder.

Let Q_j count ordered nonempty j-path covers of B, with Q_1=H. A single prescribed arc between a new vertex and B has probability 1/2. A prescribed incoming/outgoing pair on distinct old vertices has probability β/4, where β=n/(n−1) for even n and β=(n+1)/n for odd n. This follows by sampling the two membership bits without replacement.

Delete x,y from a candidate Hamilton path and keep the B-runs, in their original order. The exact contributions are:

| position of the new vertices | expected contribution |
|---|---:|
| consecutive at an end | H |
| consecutive in the interior | Q_2/4 |
| separated, both at the ends | H/2 |
| separated, exactly one at an end | β Q_2/2 |
| separated, both in the interior | β² Q_3/8 |

For the last row, both new vertices each require an incoming and outgoing old contact. Independence is between the chosen contact sets, not between arcs sharing the same new vertex. The two orders of x,y supply the numerator factor 2. The five rows yield the exact expectation.

## Split bound and strict comparison

Cutting an old Hamilton path at any of its n−1 edges injects into ordered two-path covers. Cutting a path in an ordered two-path cover gives n−2 choices, and the result has at most two parents, recovered by merging adjacent runs. Thus Q_2≥(n−1)H and Q_3≥(n−2)Q_2/2. The cyclic frame has 3H+Q_2 by the literal run split.

At β=1 the mean divided by the frame value is at least (n+7)/16: substitute the Q_3 bound and then minimize the ratio for Q_2/H≥n−1. For n≥9 this is at least one, and β>1 gives strictness even at n=9. At n=8, β=8/7 improves the lower ratio to 299/280. In all cases a completion attains at least the mean. This also gives a ratio growing at least linearly with n, regardless of the founder.

The expectation was replayed over 17,984 literal balanced completions of 88 founders (all labeled orders three and four, eight each at orders five and six) by an independent subset/terminal DP. Those smaller tests check the identity, not the threshold for the strict comparison.

The [two-apex trap check](https://github.com/eliottcassidy2000/math/blob/fc92dadec7efd8eb6ed3ec6804b13a4e5084a610/research/two-apex-strong-hamilton-traps-and-transitive-block-escape.md) gave some small witnesses using a different comparison founder. Here the founder is fixed. The archived [endpoint-typed cover algebra](https://github.com/eliottcassidy2000/math/blob/ee07a5aac9cdfd8d3834fa834df4fb357fcaf769/session195/pathcover-algebra/PROOF.md#L7-L28) retains the old path fragments, [ordered two-cover injection](https://github.com/eliottcassidy2000/math/blob/ee07a5aac9cdfd8d3834fa834df4fb357fcaf769/session195/combined-growth/PROOF.md#L21-L31) gives a deterministic one-apex analogue, and the [planted-path endpoint model](https://github.com/eliottcassidy2000/math/blob/cc546c80f5365e651d347cfeb59ae551a97ae378/05-knowledge/results/metagraph_parity_views_20261203/ENDPOINTS.md#L15-L23) helps distinguish prescribed arcs from the remaining randomness.
