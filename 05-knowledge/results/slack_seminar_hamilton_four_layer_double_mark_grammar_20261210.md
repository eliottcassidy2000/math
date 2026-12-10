# A four-layer double-mark grammar and the fully saturated coefficient

December 10, 2026. Extends [Gauss's time-split chord criterion](gauss_hamilton_time_split_domino_transfer_20261210.md) and [Euler's three-layer local elimination](https://app.slack.com/archives/C0CR5PHT4LR/p1796939758315799) for unit wrap +1. This is a marked Hamilton layer model, not a theorem for all Cayley digraphs.

## A four-layer language with only empty and double marks

Use exactly four ordered matching layers and restrict each physical edge start to no mark or exactly two marks. Adjacent nonempty starts must carry complementary pairs of labels from {1,2,3,4}. If there is an empty start, split the circle into linear runs of double marks. A configuration is Hamilton **iff no run contains the oriented neighboring pair {1,3} followed by {2,4}**. The reverse ordered pair alone is allowed. If there are no empty starts, the labels alternate complementary pairs, q is even, and every such configuration is Hamilton.

For an open run, the time-split interlacement adjacency over F₂ is block tridiagonal. Every diagonal block is the exchange matrix J=[[0,1],[1,0]] from two repeated occurrences. The coupling M between consecutive double marks has entries 1_(i<j) for left layer i and right layer j. The only invertible M for complementary pairs is the indicated {1,3}→{2,4} triangular matrix. All other possible couplings have rank at most one. Since M^t J M=det(M) J, eliminating an invertible diagonal block leaves the next exchange block unchanged across a rank-at-most-one bond. At the first invertible bond it instead turns the next diagonal block into zero. Its other remaining bond, if present, has rank at most one, because the interleaved pairs alternate and the reverse coupling has rank one. The zero diagonal block then contributes a nonzero radical vector supported in that site (take a kernel vector of the one remaining coupling). Thus a run fails exactly when it has an invertible forward coupling. Empty starts completely disconnect runs in the time-split graph, so the rule is exact for the circle with at least one empty site.

## Fully saturated configurations at every number of layers

Let q=2m≥4 and take any B distinguishable flexible layers. The coefficient at the maximum possible number Bm of dominoes is exactly 2^B for B even and zero for B odd. In the multivariate polynomial this is the coefficient of the monomial having exponent m on every layer.

Every maximum matching on the even physical cycle is one of its two alternating perfect matchings E or O. They both switch vertex parity, and their product translates the two parity classes by one unit in opposite directions (in rescaled height along that parity class). Thus a product of an even number of E and O, after canceling equal neighbors, translates the two parity classes by opposite integers. Composing it with the +1 wrap exchanges the classes, with two-step return a one-unit translation on each m-cycle (the opposing translations cancel). It is Hamilton. For odd B the product already switches parity, so the wrap preserves both parity classes and cannot be Hamilton. This proves the top coefficient and the empty-free four-layer statement at once.

The term at maximum budget for a permutation product is therefore controlled by a parity obstruction in the number of layers, even when each individual layer is a perfect matching; the open-run grammar shows that sparse defects can have directional effects below that budget.

## Exact double-only transfer and a guardless count-vector construction

The four-layer double-only grammar has the following seven-state transfer. The states are empty and the six unordered pairs. An empty state may precede or follow any state; from an occupied pair, the only occupied transition is to its complementary pair, and delete the single directed transition {1,3}→{2,4}. Weight arrival at a pair by w and at empty by 1. Take the qth power trace and add 2w^q when q is even, to restore the two all-occupied interleaved alternations. This counts the full double-only sublanguage including the empty repair. In particular at w=1 its growth rate is the largest root of
```
λ^4−2λ³−5λ²+λ+1=0.
```
Indeed the occupied submatrix has two bidirectional complement pairs and a single directed complement pair. Its resolvent sum is 4/(λ−1)+2/λ+1/λ². Eliminating the occupied states at the empty state gives λ−1 equal to that sum. The independent direct replay matched the grammar on all 335,936 permitted double-only masks through q=10.

