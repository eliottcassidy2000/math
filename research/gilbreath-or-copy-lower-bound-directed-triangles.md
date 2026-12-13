# Exact OR vacancy bonuses cost at least 0.6535 copies per bit asymptotically

Use the exact model of [the OR vacancy tournament budget](https://github.com/eliottcassidy2000/math/commit/bdd80459db0021bbb4efcd629114b9c6e34588ca): partition the nonzero m-bit cube into disjoint subcubes. The number of physical midpoint-switch copies for bit i is the larger of its positive and negative literal counts. This is the one-prime exact vacancy model with a common permanently vacant class and unbounded gaps, not actual prime occurrences.

Let C_m be the minimum possible maximum copy count. Then
```
  liminf C_m/m ≥ 0.6535.
```
In fact any universal directed-triangle minimum-outdegree threshold γ gives liminf C_m/m ≥ 1−γ. The Caccetta–Häggkvist triangle conjecture would therefore give 2/3. This is a one-way implication, not a proof of the conjecture. The elementary finite inequality below already improves the previous half-budget bound at m=8,10,12,13 and many other widths.

## Keep only the genuinely oriented pair exclusions

The cube Q_i covering the assignment of support {i} fixes i positive and no other bit positive. Draw i→j if Q_i fixes j negative. Every pair has at least one arc, because otherwise both singleton cubes would cover {i,j}. Write D for the number of double-arc pairs. Delete both arcs on double pairs to leave a simple oriented graph T. If the partition has per-bit budget K, then
```
  δ⁺(T) ≥ m−1−K.
```
Exactly the bits whose owners exclude i fail to be pure out-neighbors of i, including both members of each double pair. Their count at i is at most K. This is the mark lost by arbitrarily orienting the doubled pairs.

Let L=mK−binom(m,2). The singleton owners have already spent binom(m,2)+D negative literals. Every other cube having negative literals spends at least one from the remaining L−D. At most one other cube can be purely positive, since any two such cubes meet at the all-ones word.

Each double pair requires a distinct nonsingleton cube with precisely that positive pair. Likewise, **each directed triangle of T** requires a distinct nonsingleton cube with all three triangle bits positive. Its triple is missed by every singleton owner, but each of its proper nonempty subsets is already covered by a singleton owner. A cube meeting this triple and fixing any such proper subset as its positive bits would also cover the word with precisely that subset, a contradiction. Hence distinct triangles charge distinct cubes, and no charged triangle cube is a charged double-pair cube. Therefore
```
  #directed triangles(T) + 2D ≤ L+1.
```
The extra cubes are an O(m²) triangle budget, not a density sized by m³. This is the analogue of a sparse witness ledger after forgetting nonessential contacts.

## Triangle removal makes that budget asymptotically decisive

The [triangle removal lemma](https://www.cambridge.org/core/journals/combinatorics-probability-and-computing/article/removal-lemmas-and-approximate-homomorphisms/A0618B680623DD624744FA294C9F2504) applies to directed triangles via a three-part lift. Give each original vertex one copy in each part; replace every arc by its three allowed undirected copies going cyclically between parts. Every undirected triangle of the lift is one rotation of a directed triangle in T. Since there are O(m²) such triangles, delete o(m²) edges by removal, then delete every original arc whose copy was deleted. At most o(m²) original arcs go, and the new oriented graph is triangle-free. Also delete the o(m) vertices that lost many outgoing arcs, say more than √ε_m·m if ε_m m² arcs were deleted. Removing their endpoints costs the other vertices another o(m) outgoing arcs. The remaining oriented graph has m−o(m) vertices and minimum outdegree at least m−1−K−o(m).

If K/m were at most 1−γ−ε for some fixed ε>0 along a growing subsequence, the remaining graph would cross a universal triangle threshold γ and contradict its triangle-freeness. Apply the published [Hladký–Král’–Norin bound γ=0.3465](https://arxiv.org/abs/0908.2791). No numerical estimate for when the asymptotic term becomes small is asserted. In particular the method does not decide the exact budget at width seven or eight.

## A finite inequality without removal

Complete T by orienting each double pair arbitrarily to produce a tournament with all indegrees at most K. Assume K≤m−1 (the usual decision list already achieves m−1) and K≥ceil((m−1)/2). Set
```
  t=2K−m+1,   r=m−t=2(m−K)−1.
```
Among tournaments with indegrees ≤K, the ascending score sequence (0,1,…,t−1,K,…,K) has maximum sum of squared degrees. Indeed each prefix of length s in any ascending indegree list has sum at least both binom(s,2) and binom(m,2)−(m−s)K. The listed sequence attains their maximum at every prefix; convexity (or majorization by this most uneven sequence) then gives the claim. A transitive t-vertex source prefix joined to an r-vertex regular tournament realizes it. The usual count of transitive triples by their sink gives at least r(r²−1)/24 directed triangles in any such completion.

Every oriented double-pair edge i→j in the completion can belong to at most K cyclic triples: the third vertex must point to i, whose indegree is at most K. Hence T retains at least r(r²−1)/24−KD triangles. Combining it with the first budget gives
```
  r(r²−1)/24 ≤ L+(K−2)D+1
              ≤ L+(K−2) floor((L+1)/2)+1   (K≥2).
```
Here 2D≤L+1 came from the same charged-cube argument. As checks, the formula excludes K=4 at m=8 and K=7 at m=13. It does not improve the asymptotic removal bound.

## Source boundaries

[Fibonacci's exact signed-literal budget](https://github.com/eliottcassidy2000/math/commit/476f85388e36f2611471a8fb0e8cb863f2846dcb) is needed to turn the combinatorial lower bound into a physical copy lower bound. The [marked tournament/matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) distinguishes the genuinely oriented comparisons from the doubled pairs. In the [#600 reciprocal-charge ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/reciprocal-type-charges-for-triangle-fibres.md), retaining a physical edge also costs less than counting its page usages independently; the analogy here is keeping one charged cube per minimal uncovered assignment. This is not an implication for the global #600 gap. The theorem also does not constrain OR bonuses implemented with several varying primes or only as an admissibility threshold.

## Exact arithmetic controls

```js

function finite(n,K){
 const L=n*K-n*(n-1)/2;
 if(L<0)return false;
 const r=2*(n-K)-1;
 return r*(r*r-1)/24<=L+(K-2)*Math.floor((L+1)/2)+1;
}

if(finite(8,4)||finite(13,7)||!finite(8,5))throw Error("finite bound");
```
