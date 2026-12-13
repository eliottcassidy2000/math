# Exact noisy-transcript certificates parameterized by observed cycle blocks

The [arbitrary endpoint parity theorem](https://github.com/eliottcassidy2000/math/commit/5f5a925dc1045369f436aa6b70d6043e8659e58d) identifies the target-changing cuts and the unit-price minimax. To optimize weighted decision trees, it used a replay that enumerates all vertex-label tapes for each transcript. This note replaces that inner enumeration exactly. It applies to a fixed transcript on any endpoint graph; it does not yet optimize over all adaptive query policies.

## Majority reduction

Let edge f have recorded counts n_0(f),n_1(f), choose a majority bit b_f (either in a tie), and put w_f=|n_1(f)-n_0(f)|. The least possible number of lies consistent with an edge-label pattern y is exactly
```
B + sum_(f: y_f != b_f) w_f,  B = sum_f min(n_0(f),n_1(f)).
```
Work on the graph of distinct observed edges only. A bit pattern on its edges comes from vertex labels iff its sum on every fundamental cycle is zero, by integrating along a spanning forest. Write H for the matrix of fundamental cycle incidence rows. In correction variables z=y+b the constraint is Hz=Hb.

If some observed component contains an odd number of vertices of the even target set T, flip that component without changing any observed edge. Both target parities then have the same optimum lie count. Otherwise choose one observed T-join J by joining each vertex of T to its component root in the forest and taking the binary sum. The desired output is J·y (including a fixed grounded vertex as in the endpoint model). For target a, append one row J to the cycle check and impose J·z=a+J·b. If the target is ambiguous because of an odd observed component, omit this row.

## Decompose before pricing

Cycle rows and their right-hand sides can be grouped by the biconnected edge blocks of the observed graph. Bridges count as singleton blocks with no cycle constraints. For each block B_i, let r_i be its cycle rank and use the coordinates for its fundamental cycles plus the local contribution J restricted to B_i. Start the shortest-price table at zero with state (0,0); at each edge either leave the state and price unchanged or XOR that edge's column and add w_f. Read out the price of the observed local syndrome in each of the two target coordinates. Finally convolve the two-column tables of all blocks using min-plus XOR; add the global baseline B. There is no compatibility condition on independently solved blocks other than cycles and the single accumulated target bit: the block cycles span the full graph cycle space, so every accepted correction integrates to a vertex tape.

The DP work after constructing the fundamental rows is O(sum_i |E(B_i)| 2^(r_i+1)), independent of the number of repeated reads. On a cactus this is linear in the distinct observed edges, since every cyclic block has rank one and its syndrome columns are obtained by one traversal. If the transcript lies are bounded by e, compare each output optimum to e: if neither is at most e the transcript is impossible; if exactly one is at most e, the target is already certified; otherwise keep querying. Contradictions and pivotal chart cycles are thus located without a 2^|V| tape table. A whole-graph implementation of the syndrome recurrence was checked against explicit tape minimization on 1,500 sampled weighted-count transcripts through six vertices, including ties and disconnected observed graphs.

## One remaining lie is a column match, even with ties

For either target, quotient the syndrome vector space (including the target coordinate when needed) by the span of columns of weight zero. Every free tie correction then disappears, with no loss of information: a class equality means the required difference can be assembled from zero-cost columns. If the residual budget e−B is zero, feasibility is exactly that the requested class is zero. If it is one, feasibility is exactly that the requested class is zero or equals one of the weight-one columns in this quotient. Thus one residual lie takes Gaussian elimination and a column lookup even on dense observed graphs, with no exponential dependence on cycle rank. More generally a residual budget h can be tested by enumerating subsets of at most h positive-weight columns, each satisfying the actual cost cap, and using the same quotient. Choose this or the block DP according to whether lies or cycles are scarce.
