# A sharp-order grid of actual gap registers in one strong tournament score fiber

**Proved.** Fix k≥3 and odd t≥1. On 3kt named vertices there is one named score fiber with k equally spaced levels that realizes at least (t²+1)^(k−2) distinct signed score-gap registers, using only strong tournaments. This has the optimal exponent of t at fixed k. The witness is an embedded commuting bank of (k−2)t² triangle reversals; no approximation of fractional edge variables is needed.

## Construction

Use macro-blocks 0,…,k−1, each initially a directed triple labeled 0,1,2. Between macro-blocks i<j, direct the unequal-label arcs forward and equal-label arcs backward. A vertex in block i has score 2k−1−i. Replace each vertex by the same regular tournament on t sites (for example the cyclic interval tournament, with t=1 interpreted as a singleton). Keep cross-fiber directions constant. The named scores on macro-block i are
```
s_i=t(2k−1−i)+(t−1)/2 .
```
For every i=1,…,k−2 choose the directed triangle with base vertices (0,0),(i,1),(i+1,0). The triangles for different i have no common arc: at any middle macro-block the root-to-block edge uses label 1 and the block-to-root edge uses label 0. The remaining edges are between different consecutive macro-block pairs.

Lift the i-th triangle to t² triangles using site triples (x,y,x+y mod t) with x,y in Z/t. Any two named sites in two different lifted fibers determine the third, so no arc recurs. All reversals are therefore independent and preserve every named score, regardless of the ones already chosen. Every macro-block remains internally strong. Between any two macro-blocks at most two original base arcs have any lifted reversals, while the base has six arcs in one direction and three in the other. Unchanged contacts in both directions preserve strength, even when t=1.

## Register and sharp exponent

Let F_j be the sum of +1 for arcs from the higher to the lower score across gap jt and −1 for the reverse. A lifted triangle reversal of type i changes F by −2(e_i+e_1−e_(i+1)); for i=1 the e_1 coefficient is 2. These k−2 vectors are independent by their successive last nonzero coordinates. Choosing any number 0,…,t² of flips at each i gives the claimed grid. On the Boolean subcube of labeled orientations, the multiplicity of a point with counts c_i is exactly the product of binomial(t²,c_i); this is not its multiplicity in the whole score fiber.

For the upper bound, sum over the vertex weights s(v)/t (or subtract their common fractional part first). The sum of signed arc increments weighted by score difference satisfies
```
sum_j j F_j = (1/t) sum_v s(v) (2s(v)−(n−1)).
```
This follows by grouping the terms s(tail)−s(head) over all arcs, and is fixed by the named scores. Hence F_2,…,F_(k−1) determine F_1. Each |F_j|≤9(k−j)t², so there are at most the product over 2≤j≤k−1 of (18(k−j)t²+1) possibilities in the full fiber. The number in strong tournaments is consequently Θ_k(t^(2k−4)). This proves the exponent, not full lattice saturation. A deterministic exact register read with binary outputs requires at least (k−2)log₂(t²+1) bits on some board if given only the fixed scores to start.

Literal replay for k in {3,4,5,8} and t in {1,3,5} checked 420 triangle reversals for consistent orientation and unique arcs, then compared all named scores and the entire gap-vector change against the formula. The graph of the Boolean bank uses triangle reversals, not single-arc reversals. The [score-polytope adjacency theorem](https://github.com/eliottcassidy2000/each-problem/commit/614a8d7dbc992d1843ff979a7629b7e5dc9bdb8a) explains why these are also edges of the fixed-score polytope.

## Archive connections

- [Tetrahedral marked transversals](https://github.com/eliottcassidy2000/math/blob/a1fe4fe79afb39085df50097435cb423cd7c53ab/research/magic-square-five-six-and-tetrahedral-transversal-torus.md): an integral image can differ from its real span. Here the proof constructs a finite subgrid of actual integral points, without declaring the full lattice saturated.
- [Metagraph move conventions](https://github.com/eliottcassidy2000/math/blob/a1fe4fe79afb39085df50097435cb423cd7c53ab/03-artifacts/explainers/09-metagraph.md): distinguish the named three-arc moves from single-arc class adjacency.
- [Heraclitus's rank-weighted box edits](https://github.com/eliottcassidy2000/math/blob/a1fe4fe79afb39085df50097435cb423cd7c53ab/research/heraclitus_gilbreath_box_edits_rank_fiber_floor_20261214.md): a named fiber can carry more information than its aggregate size. The use here is the upper bound from the retained k−2 coordinates, paired with a physical construction attaining its exponent.
