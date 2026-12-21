# Fixed-rank inverse spectrum with odd functional basins

This is the odd-cycle counterpart to [Euler's exact even-only spectrum](https://github.com/eliottcassidy2000/math/blob/c78b7d33046ab79d5abb936e4a46d6789e41d10d/research/euler-gilbreath-functional-slab-fixed-rank-torsion-spectrum.md), using the [functional-slab Smith law](https://github.com/eliottcassidy2000/math/blob/f66c981a8948288ba4b3d018e1e0fe088173f6b9/research/gauss-gilbreath-crown-functional-slab-smith-law.md). The spare colors have three distinct jobs: changing odd-basin parity, building even-basin imbalance, and paying for a sink shift. There is a complete inverse test using only the budget and its parity.

Fix m colors, odd K≥3, E even cycles and O≥1 odd cycles. Let s=m−2E−3O and D=mK(K+1)/2−K². Negative s is impossible. Every board in this class has rank mK−E. The following recipe gives exactly its possible finite torsion groups.

1. Choose t in [0,O], the number of odd cycles whose **basin** has odd size. Pay a=O−t vertices.
2. Choose a signed sink shift k, and pay b(k)=−k if k≤0, k+2 if k>0. Put h=s−a−b(k). Discard h<0.
3. Choose u≥0, the gcd of all even-basin imbalances, with u=0 meaning all zero (mandatory when E=0). If u=0, pay c=0. If u>0 and h≡u mod 2, pay c=u. In the remaining case, a realization is possible only if u is odd and E≥2; then pay c=2u. Keep this choice iff c≤h and h−c is even.
4. Put g=gcd(2D−m−k,u). The group is (Z/2)^(O−1) × Z/g when t≤1, and (Z/2)^(O−2) × Z/(2g) when t≥2.

## Necessity of the charges

The minimal odd basins are triangles. Each even-sized odd basin needs one additional vertex and every further addition to a prescribed odd size parity costs a pair. For even cycles, an even-basin absolute imbalance α costs at least α vertices beyond the starting transposition and the size increment has parity α. If u>0 at least one nonzero imbalance costs at least u and at least one of the α/u is odd. If u is odd but the sum of the increments must be even, then at least two of the α/u must be odd, costing at least 2u. If u is even every increment is even.

Across all trees ending at unedited sinks, let S be the number of vertices and L be the number at odd distance from a sink. The shift k=2L−S measures the difference between their odd and even levels. A nonpositive k needs at least −k vertices. A positive k needs at least k+2 because some even-level vertex is needed to be a sink. In all cases S≡k mod 2, so shrinking to a minimal sink forest only frees pairs. With N=m−S the functional-slab scalar is 2D−2L−N=2D−m−k. This proves the recipe's necessary costs and final group.

## Attainment with no long cycles

Take E transpositions and O directed triangles. On O−t triangles attach one incoming leaf. Realize k≤0 with −k isolated unedited vertices, or k>0 with a single unedited vertex and k+1 incoming leaves. Realize u>0 by attaching u leaves to one endpoint of one transposition; use two such transpositions in the c=2u case. Fill the unused even number of vertices by attaching pairs of leaves to any triangle. This preserves t and the sink and even-basin registers. Thus **transpositions, triangles and depth-one trees already realize the entire spectrum**, even though an arbitrary functional graph was allowed.

## Examples and first noncyclic group

At m=9, K=9, E=1 and O=2 the spare budget is just one. A leaf on the transposition, a leaf on one triangle, and a single unedited vertex yield respectively cyclic orders 2, 1278 and 1280. The recipe excludes every other group at these parameters and the rank stays 80.

The least number of colors at which partial functional slabs realize *any noncyclic* torsion group is **eight**, for every odd K≥3. Two directed triangles with one leaf each have t=0, E=0 and g=2D−8 even, giving Z/2 × Z/(2D−8). With at most seven colors, O≤2; O≤1 yields a cyclic group, and O=2 with t=2 also does. The only remaining case is O=2, t=1, m=7 with the unique extra color attached to a triangle. Then E=0, k=0 and g=2D−7 is odd, so this group too is cyclic. This is the threshold for this restricted support operation, not for unrestricted unread triples or a consecutive-prime constraint.
