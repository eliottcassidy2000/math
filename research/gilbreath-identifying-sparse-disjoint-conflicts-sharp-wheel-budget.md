# Recovering which disjoint conflicts occurred, not just whether one occurred

Use the [two-pair large-wheel compiler](https://github.com/eliottcassidy2000/math/blob/cb58b2cd7c07717e353a2c5dcc525ffcea6bf5e0/research/ramanujan-gilbreath-robust-disjoint-pair-witness-quotas.md) on a pure matching complex. A selected branch set activates some of the J disjoint forbidden pairs. A wheel can report the OR of one or two designated activations. The earlier quota budget only separates the empty activation set from all others. Here recover the **entire named activation set**, assumed to have size at most k, with t wrong wheel reports and e marked erasures. Let D=2t+e+1.

**Exact large-wheel budget.** If D≥2 and J≥k+D, the minimum number of wheels is
```
min(J·D, ceil(J·(k−1+D)/2)).
```
The same JD optimum holds for arbitrary J≥k when D≤k−1. If k=1 and D=1 the exact answer is ceil(2J/3). If every activation set is possible, each pair needs D singleton wheels and JD is exact, with no possible saving from shared tests. Here large-wheel means the single- or two-pair reports of the construction; no use of the exceptional small primes supporting higher arity is claimed.

For example, 12 disjoint pairs, at most two active, and one wrong report give D=3. Recovery needs 24 wheels, while yes/no detection needs only 18. If all 12 can be active, recovery needs 36.

## Necessity from activation sets differing at one named pair

Regard a singleton wheel as a mark at one vertex, and a two-pair wheel as an edge joining the two vertices. Repeated tests use distinct primes and are allowed. The distance threshold is D by the standard Hamming error-and-erasure argument.

At a vertex v let s_v be its singleton multiplicity and r_v its edge multiplicity. Compare the activation set S with S∪{v}, where S has at most k−1 other vertices. The distinguished reports are exactly the singleton tests at v and the edges from v to vertices outside S. If s_v<D, there must be at least k distinct neighbors, since otherwise S could mask all edges. Pick k−1 of these neighbors. At least k−1 edge reports are lost even before counting their multiplicities, so s_v+r_v≥D+k−1. It follows that each vertex costs at least
```
s_v + r_v/2 ≥ min(D, (D+k−1)/2).
```
Summing gives the bound, valid for multigraphs as well as simple graphs. When unrestricted S may contain every other vertex, it masks all shared reports, so s_v≥D directly.

## Sufficiency from simple graphs

The singleton-only construction costs JD. Otherwise put r=D+k−1. For J≥r+1 choose a simple graph on J vertices of minimum degree r with ceil(Jr/2) edges. A cyclic construction suffices: use neighbor shifts ±1,…,±floor(r/2). If r is odd and J even, add the antipodal matching. If r and J are both odd, r≤J−2; add alternate edges of the cycle of step (J−1)/2, taking one extra edge to cover the odd number of vertices. This adds exactly ceil(J/2) edges, disjoint from the earlier shifts. The step generates the whole cycle since it is coprime to J.

For distinct activation sets A,B with each size at most k, if one has size ≤k−1 and the other has a vertex outside it, use a vertex v of that difference. At most k−1 distinct neighbors lie in the smaller set; the other edges of v distinguish the reports, giving at least D. This covers every comparison except two different k-sets. For those, choose v∈A\B and w∈B\A. Each has at least r−k=D−1 edges that distinguish in its own direction. These two classes of edges are disjoint, since one is positive only on A, the other positive only on B. The total is at least 2(D−1)≥D. This proves sufficiency with no decoder assumptions beyond exhaustive comparison of the allowed activation sets.

For k=1 and D=1, a connected component of v≥3 vertices needs at least v−1≥2v/3 edges. A two-vertex component needs at least two reports to separate its endpoint activations; an isolated vertex needs a singleton. This proves ceil(2J/3). Disjoint paths on three vertices attain two reports per triple, and remaining vertices use singletons.

## Realize each test as a physical wheel

For each singleton or two-vertex edge assign a distinct large prime. Reuse the protected-hole construction and straight-run CRT stem from the [unequal quota source](https://github.com/eliottcassidy2000/math/blob/cb58b2cd7c07717e353a2c5dcc525ffcea6bf5e0/research/ramanujan-gilbreath-robust-disjoint-pair-witness-quotas.md). Each chosen prime fails iff the selected branches contain at least one of its associated complete pairs. All non-designated wheels are silent. Thus these are exact report budgets within that compiler, not abstract graph tests without a wheel implementation. If B is the budget and B→∞, the same prime-index bounds give shortest stem B(log B+log log B−1)+o(B) among large-wheel-only systems: a lone pair must trigger each useful wheel, so its prime is at most stem length plus 17. The upper bound uses the first B eligible primes and the shared straight-run stem.

The [marked parity guard](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fault-tolerant-parity-guards-paired-pascal-fold.md) suggests checking actual Hamming disagreements. The [common-wheel union](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-wheel-switch-cubes-and-three-way-sieve-coupling.md) warns that shared reports are ORs, not independent per-pair measurements. The [robust crown budgets](https://github.com/eliottcassidy2000/math/blob/d3c43c945254f29991e34b6533b7d18a3b3c9b01/research/gilbreath-crown-five-six-robust-fano-and-hemi-icosahedron.md) use overlapping pair conflicts, unlike the present sparse inference problem for disjoint pairs. This result is for synthetic tapes and does not supply actual consecutive-prime comparisons.
