# Most square-sum path edges need logarithmically long signed Collatz joins

The [one-step cap census](https://github.com/eliottcassidy2000/math/blob/127db08eebb8f35ea43b02ed39850b813028b037/research/first-25-chord-cap-square-sum-signed-collatz-density.md) shows that a spanning square-sum path cannot mostly consist of single signed Collatz steps. Even allowing two arms to meet does not make short trajectories sufficient: for every c<0.08172178, all but o(N) edges of **any** spanning square-sum path on 1,…,N need more than c log₂ N total odd steps on the two arms, or have no join at all. One may use either sign independently on each arm and strip initial even factors at no cost. In particular the result holds in the one-eighth octant, or after keeping only the chord cap. This is a barrier to a class of short-certificate constructions, not a Collatz bound or a Hamilton-path existence statement.

## What is counted

For an edge {x,y}, each arm first divides out the initial power of two, then applies a fixed sign s=±1 at each odd-to-odd step `u→(3u+s)/2^a` with its exact a≥1. The paths join when their positive integer labels agree at the chosen end. Allow one arm of length zero. Give a join cost r₁+r₂, the total number of odd steps. Choose a minimum witness if any is available below the proposed cutoff. Within each arm there is no repeated odd integer before its end: if there were, the positive deterministic map on that sign permits deleting the loop. This removal preserves the same meeting vertex even if the second arm uses another sign.

On each odd arm of r steps, telescoping with end z gives
```
2^H=(u_start/z) 3^r product_{j=0}^{r−1}(1+s/(3u_j)),
```
where H is the sum of halving exponents. The intermediate u_j are distinct positive odd integers, so Σ 1/u_j ≤ Σ_{j=1}^r 1/j ≤ 1+log(max(1,r)). Since u_start≤N and z≥1,
```
H ≤ log₂ N + r log₂ 3 + O(log(r+2)).
```
It is unnecessary to assume the intervening values stay in the chart. Thus if r₁+r₂≤L, both arms together use at most M=2log₂ N+L log₂ 3+O(log(L+2)) halvings, apart from the two initial even strings.

## A square sum collapses each named receipt

Fix the two initial even lengths, the two signs and the two exponent words (including the split between the arms). Each map to the end is positive-slope affine in its starting label. Matching them and imposing x+y=k² is a nonsingular two-equation linear system, since the two slopes are positive. For each k it yields at most one candidate edge. There are at most sqrt(2N) possibilities for k. We do not assume that a rational candidate is integral, has the indicated valuations, or lies in the cap; those requirements only remove candidates.

For r=r₁+r₂, the number of ordered positive exponent lists with total at most M is binom(floor(M),r) by compositions; there are r+1 ways to split the list. The two initial even lengths cost only O(log² N) choices, the two signs at most four. For L=floor(c log₂ N), entropy bounds the total number of eligible square-sum edges by
```
N^{1/2 + (2+c log₂ 3) h₂(c/(2+c log₂ 3)) + o(1)}.
```
Here h₂ is binary entropy; the estimate uses the largest term up to L, since L<M/2 for these values of c. The increasing function (2+c log₂3)h₂(c/(2+c log₂3)) reaches 1/2 at c=0.0817217844… . In particular at c=0.08 the exponent in the displayed bound is 0.99182026… (rounded up). The threshold is the exact boundary of this counting estimate, not claimed to be the optimal barrier. A Hamilton path uses N−1 distinct edges. Therefore a sublinear supply of cheap edges leaves all but o(N) of its edges needing longer joins. The same statement holds for a spanning cycle.

For a simple safe bound without decimal entropy, take L=floor(log₂ N/13), use H≤log₂ N+2r directly (each odd numerator is at most 4u), and apply binom(M,L)≤(eM/L)^L. Since M≤28(L+1) and e<3, the cheap-edge count is O(N^{1/2+log₂(84)/13} polylog N); 84²<2^13 confirms strict sublinearity. Fixed length in particular allows only O_L(sqrt(N) log^(L+2)(2N)) edges.

The key is the [same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md), the [physical square-sum endpoint mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md), and the distinction between a [single-event mark and a global orbit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md). In contrast to a residue match, the calculation uses actual shared labels; it does not supply such a label for any unresolved edge. The next test is to price integrality on the resulting two-slope equation, which should cut away word pairs long before either orbit is tested.
