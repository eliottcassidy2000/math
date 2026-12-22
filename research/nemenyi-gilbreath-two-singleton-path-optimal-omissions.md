# All optimal maximum-erasure banks on the matching path with two singleton ends

In the mixed reversed-matching phase model, take a path with two unmatched endpoint vertices and M consecutive matched-edge components, numbered 1 through M from left to right. The protection level is M−1 erased pairs. The optimum size and the prescribed matched-component core are as in [the general matching proof](https://github.com/eliottcassidy2000/math/blob/de1b12ac6c2d8e92179346adb9c7706e03e8c01b/research/nemenyi-gilbreath-matching-reversal-maximal-erasure-bank.md). The equality constraints force each singleton's diagonal and all but one of each of its M possible distal contacts in each chart direction. Write ℓ₁,ℓ₂ and r₁,r₂ for the targets of the two omissions at the left and right singleton.

**Classification.** The bank is optimal if and only if

    max(r₁,r₂)−min(ℓ₁,ℓ₂) ≤ 1.

Its labeled equality count is

    (M⁴+6M³+14M²−9M−6)/6.

This gives 1, 16, 56 for M=1,2,3, agreeing with [Hadamard's two-versus-three analysis](https://github.com/eliottcassidy2000/math/blob/bc9bf7c0e7e2aaaebb1fee1f7c765391e6f42559/research/hadamard-gilbreath-matching-erasure-omission-rigidity-two-versus-three.md). Exhaustive orientation/omission checks agreed through M=8. This is a residue-phase statement, not an actual consecutive-prime realization.

## Path allocation

The oriented quotient path has k matched sources and s singleton sources. Its interior matched sinks (of indegree two) are exactly the empty matched components, because the two common arrows kill the two distinct endpoints. Their number is k+s−1. Every nonsource nonsink matched component has one surviving distal endpoint, and its unique incoming chain leads to one quotient source. Credit a source match's local swap or a nonsource match's contact with that upstream source in the opposite chart. Add all singleton source diagonals. Before missing singleton contacts this gives M−k+1 pairs.

If a singleton's two directional omissions both spoil such credits, they must occur on two different downstream matches in opposite charts. They lie on one side with the same physical direction of distal endpoint. Their mutual pair is present in the matched core (the more distant endpoint is distal relative to the nearer component). That pair was not credited elsewhere and repairs one of the misses. Thus each singleton can cause at most one residual loss.

## At least one matched source

Let t be the number of singleton sources causing a residual loss. Each such singleton has used at least one of its two distinct directional omissions on downstream credits, so it still has at least k−1 retained contacts to matched sources. Each pair of matched sources supplies at least one further eligible core pair. For k≥2, t(k−1)+binom(k,2)≥k−1+t, which pays the entire discrepancy.

For k=1 a losing singleton either has a retained contact to the sole matched source, or uses one omission on that source and the other on a missed downstream match. The two omissions are in opposite directions, so the missed downstream endpoint and the matched source's distal endpoint lie in opposite charts. The downstream match lies strictly between the singleton and the matched source, since its incoming chain starts at the singleton and cannot pass another source. Hence the source endpoint is distal also relative to the downstream match. Their core pair is retained and was not credited: the missed match was assigned to the singleton, not to the matched source. The two endpoints of the path, if both cause losses, have disjoint downstream regions, so their replacement pairs are distinct. This proves adequacy in this case without any restriction on the omissions.

## No matched source

With one singleton source, its diagonal pays the at-most-one residual loss. With both singleton endpoints sources, there is exactly one sink, a matched component j. Every surviving match to its left is reachable from the left singleton and its survivor faces right; every match to its right is reachable from the right singleton and its survivor faces left. Consequently cross-side pairs between surviving matched components are mutually proximal and are absent from the core. Singleton contacts to the other side are not eligible. Each side can lose one net pair only if an omitted target lies strictly on that side of j; such a loss can be realized by assigning all survivors on that side to the chart targeted by that omission, in which case no same-side core pair is eligible. The baseline is M+1, so the bank fails exactly if a sink j lies strictly between some left omitted target and some right omitted target. This is the stated inequality.

For the count, if i=min(ℓ₁,ℓ₂), there are 2(M−i)+1 ordered left choices and min(M,i+1)² right choices. Summing over i=1,...,M yields the displayed polynomial.
