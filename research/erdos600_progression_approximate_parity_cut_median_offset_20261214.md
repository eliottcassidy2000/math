# A progression host can fail exact parity and still have a cheap approximate cut

Euler’s [rank obstruction](https://github.com/eliottcassidy2000/each-problem/blob/11eb4397626728b9602df6e56afbc7bb342292e1/erdos-600/progression-parity-kernel-exact-rank-obstruction.md) rules out every exact even mark below half in regular two-tag progression hosts with prime cyclic modulus. However, the natural approximate extension of the [packet-parity repair](https://github.com/eliottcassidy2000/math/blob/12b2cc3a3382c18ffa9f16a59c7a36c24e12c9ca/research/erdos600_same_order_gain_triangle_parity_cut_20261214.md) still works on these hosts. The error is exactly a first absolute moment of the progression offsets, not a density or dimension estimate.

Write D=max(S)−min(S), N for the common cyclic part size and n=3N. One has e=6N|S|, since the two tags for every i,s are all the old triangular pages and have disjoint edges. Let f run over the multiset of 2|S| shifts {10s,10s+1:s∈S}, governing the edge from the first part to the second. Pick an integer median b of this multiset, and let μ be the mean of |f−b|. Use an interval I of length m=floor(3N/8) in the first part, its translate I+b in the second, and no vertices of the third. The mark has k=2m vertices, so its global density β=k/n is 1/4+O(1/N).

The triangle with (first,second) coordinates (i,i+f) meets the mark once precisely when i lies in I symmetric difference (I+b−f). For |f−b|≤min(m,N−m), its size is exactly 2|f−b|. If N≥120(D+1), the shift bound is automatic: select an integer midpoint instead of a median to bound the spread, or note every median can be chosen in the occupied interval and hence |f−b|≤10D+1. Therefore T₁=4|S|μ and T₃=0. The best μ among interval translations is attained by a median, and the midpoint comparison gives μ≤5D+1.

The host is regular because translations act transitively on each part, and every triangle contains one vertex per part; the degree on each part is twice its same number of incident triangles. Clearing the affected triangles retains precisely

    e_keep = e(1−3β/2−μ/N).

This also follows directly by counting the triangles meeting the mark zero, one and two times. Restore the order by duplicating k vertices selected uniformly from the n−k unmarked vertices. Every resulting edge still has one or two pages. Its exact expected edge count, by the fixed-cardinality pair factor, is

    e (1−3β/2−μ/N) (n²−n−2k) / [(n−k)(n−k−1)].

Relative to e, the gain is therefore

    1/9 − 16μ/(9N) + O(1/N),

with absolute error constant, and is at least 1/27−O(1/N) whenever N≥120(D+1). There are arbitrarily large prime moduli in this range and near-quadratic progression hosts of this form: choose a prime N comparable to a sufficiently large constant times the original interval length, and the fixed constant in the order does not change the near-quadratic growth. For prime N and |S|≥2 the exact low-weight parity mark is absent by Euler’s rank formula. Thus the exact parity obstruction and a proportional approximate-parity gain can coexist on the *same* host. This does not improve the known tag-based half-gain on this family and says nothing yet about arbitrary extremizers.

## Three older lenses, kept separate

- [Circular chord metagraph](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/05-knowledge/results/circular_chord_tilings_gauss_metagraph_20261208.md) distinguishes an address from a displacement. Here the translation b sets an address, while its relevant cost is the mean remaining absolute displacement.
- [Berggren–Moore observer lag](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/research/berggren-pythagorean-moore-observer-lag.md) separates dynamics from a chosen read. Here the exact binary kernel and the boundary cost of an approximate read are also inequivalent.
- [Wild dyadic Frobenius lift counts](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/research/wild-dyadic-frobenius-antiisometry-lift-count.md) price a failure on the specific next layer. Here the extra ledger is not rank but the triangle rows that meet the mark once.

## Optimize the marked fraction, not just the translation

[Hadamard’s concurrent half-interval computation](https://github.com/eliottcassidy2000/each-problem/blob/0dc66009b621e73ad59d2657c90dfb9e95c206a5/erdos-600/approximate-parity-progression-aligned-intervals.md) is the choice β=1/3 and gives the same formula at that point, with relative gain 1/8−(9/4)μ/N. Put x=μ/N. For every β∈[1/4,1/3], provided the same shift spread is at most the interval lengths (true already at the no-wrap size N>40(1+max S) for large N), the limiting gain is

    g(β,x) = (1−3β/2−x)/(1−β)² − 1.

For x∈[0,1/16], differentiating shows the optimal density is β*=(1−4x)/3 in that interval. Round the corresponding interval length to the nearest integer. This gives

    g(β*,x) = (1−16x)/(8(1+2x))

up to O(1/N), uniformly on that range. The gain stays positive up to x=1/16 rather than x=1/18 from half-intervals. This threshold is exact for the translated-interval construction wherever the displacement bound applies: requiring g>0 is x<β/2−β², whose maximum over β is 1/16 at β=1/4. No optimality claim is made for disconnected marks, other triangle repairs, or the extremal problem.
