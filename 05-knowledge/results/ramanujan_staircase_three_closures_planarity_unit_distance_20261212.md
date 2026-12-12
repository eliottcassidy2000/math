# A staircase has three graph closures, with different planar and unit-distance thresholds

This is a comparison of **support graphs of one marked matrix half**. It does not identify a graph drawn from a tournament with an arbitrary unmarked tournament, or identify planarity with the unit-distance condition.

Let U_n be the strict staircase U_(ij)=1 for i<j, and W_n the weak staircase 1[i≤j]. A zero pattern in an actual binary tiling is a subgraph of this full support. Keep the left and right ports as separate sets L,R, and put an edge L_iR_j where the matrix is one. There are three distinct operations:

1. **Open:** keep L and R disjoint.
2. **Straight close:** identify L_i with R_i.
3. **Perpendicular close:** identify L_i with R_(n+1−i).

For the closed graphs take simple support, removing loops and multiplicity. This is the same straight/reversed registration that occurs before contracting middle indices in a matrix product, but closing the two banks is now a graph quotient, not a path count.

## 1. Exact thresholds for the three support models

The largest admissible width in each model is:

| Support | Planar | Injective unit-distance realization in the plane |
|---|---:|---:|
| strict, open | 5 | 4 |
| strict, straight close | 4 | 3 |
| strict, perpendicular close | 8 | 6 |
| weak, open | 4 | 3 |
| weak, straight close | 4 | 3 |
| weak, perpendicular close | 7 | 5 |

A unit-distance realization means every edge is a unit segment; it need not be a planar drawing.

**Open.** At strict width 6 the first three rows and last three columns induce K_(3,3), which is nonplanar by the bipartite Euler bound. At width 5 the only core after removing the two degree-one sites and the two isolated sites is K_(3,3) minus one edge. It is planar: start with the square on rows 1,2 and columns 4,5, attach row 3 by a length-two path between columns 4,5 on one side, and column 3 by a path between rows 1,2 on the other side. Unit distances fail a width earlier: at width 5 rows 1,2 have the three common neighbors in columns 3,4,5, giving K_(2,3). Two distinct points in the plane have at most two common unit neighbors. At width 4 the only nontrivial core is a four-cycle, realizable as a square, and the two leaves can be attached at fresh unit positions.

**Straight.** Every pair of distinct ports now has its edge: the result is K_n. K_4 is planar, and K_5 is not, by Euler's edge bound. At most three points in the plane can be pairwise a unit apart: K_4 already fails the length test.

**Perpendicular.** An edge becomes {i,k} with i+k≤n. Write G_n for this threshold graph. At width 8, its core on 1,…,5 is K_5 minus the edge 45, drawable as a triangular bipyramid with common triangle 1,2,3. Vertex 6 sees precisely 1,2 and can go beside that edge in a face; 7 is a leaf and 8 is isolated. At width 9, vertices 1,…,5 form K_5. For unit distances the last possible width is 6: the core on 1,…,4 is K_4 minus the edge 34, two unit equilateral triangles on opposite sides of the edge 12; vertex 5 is a leaf and 6 is isolated. At width 7 the core contains K_4, which fails. All thresholds extend to smaller or larger widths by induced inclusions of the supports.

The weak open chart is the strict open chart of width n+1 with an isolated row and column discarded (use column j+1). Likewise the weak perpendicular graph uses i+k≤n+1, the strict perpendicular graph of width n+1 with its isolated final vertex removed. Straight closing just discards the additional loops. These reductions give the last three rows of the table. The thresholds are sharp also for the class of all sub-supports, since the admissible full support then works for every subgraph.

In particular at the **same** strict width five the straight closure has the K_5 obstruction while the open graph is still planar. The first open topological obstruction is K_(3,3) at six. They are two obstructions from two closure operations, **not planar duals of one another**.

## 2. Parity and the two staircase growth moves

The perpendicular graph has an exact split:
- at n=2m the first m ports are a clique, the last m independent;
- at n=2m+1 the first m+1 are a clique, the last m independent.

In both cases the tail, ordered by descending neighborhood, sees prefix lengths m−1,m−2,…,0 in the clique. Thus even→odd adds a vertex joined to the whole old clique and to no tail port; odd→even adds a tail vertex adjacent to the first m clique ports, but not to that added cap. These statements allow the obvious shift of the tail labels. The clique and chromatic numbers agree and are floor((n+1)/2): the tail is independent and misses the last clique vertex, so it can reuse its color. This is an exact alternating growth law for the closure.

The [archived two ways to grow the Young staircase](https://github.com/eliottcassidy2000/math/blob/1f5915af62a45bb088971e49bff84a6009b18877/05-knowledge/results/session222_tiling_recursions_20261107/README.md) add the same number of cells, but the corresponding tournaments need not have the same path count. The [contact-path computation](https://github.com/eliottcassidy2000/math/blob/de24642982a06107f1dd277b83b87ecee9ded248/05-knowledge/results/littlewood_staircase_attachment_and_fixed_imbalance_power_sums_20261212.md) retains the parity of the attachment to the old cells. The present statement retains a different datum: **which ports are identified at closure**. A bare size or count of the shell does not specify either datum.

At the first degree-two cores of these supports, straight closing exposes an odd C_3, while keeping the ports open exposes an even C_4 and forbids any odd cycle. For degree two, C_(2r+1) attains the diameter-r Moore bound 2r+1, and C_(2r) is short by one; this is a statement about those cycle graphs, not the entire larger staircase support. It explains why keeping the parity channel matters even before the Kuratowski obstructions appear.

## 3. The unit-step and Pythagorean side

There is another sharp distinction between the squared-distance equation and the planar graph test. Any connected unit-distance graph with rational plane coordinates is bipartite. Take a common denominator D=2^a b with b odd. Every edge displacement has numerator (u,v) with u²+v²=D²; repeated reduction modulo 4 makes both u and v divisible by 2^a. Translate one vertex to the origin; on its component all coordinates therefore have the odd denominator b. Now the sum of the two coordinate numerators changes parity at every unit edge. This is the same odd/even leg rule visible in a primitive Pythagorean triple. The rational circle parametrization supplies arbitrarily many such unit directions; odd unit cycles need something more than those rational directions.

This does not provide a coloring of the real plane of the kind studied in [de Grey's unit-distance work](https://arxiv.org/abs/1804.02385). Nor does a geometric unit step transport a Collatz valuation: the [Berggren–Collatz archive](https://github.com/eliottcassidy2000/math/blob/1f5915af62a45bb088971e49bff84a6009b18877/05-knowledge/results/collatz_mod6_20260921_berggren_edge_transport.md) already has an exact bridge only when the primitive triple's root pair carries its separate dyadic guard. In particular a Berggren child can remain a valid primitive triple but leave the chosen Collatz edge class. The coordinate, contact, and valuation data have different jobs.
