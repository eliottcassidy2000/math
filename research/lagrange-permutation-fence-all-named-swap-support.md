# Exactly which named swap inventories occur in a permutation repair tree?

The [weighted six-swap law](lagrange-gilbreath-four-mark-full-joint-tree-law.md) gives probabilities on the full 24-fence chart. [Shannon's balance result](https://github.com/eliottcassidy2000/math/blob/1df6be9ce10dbde80cdbfcc5b672a9df667555a0/research/shannon-permutation-fence-balanced-shore-support-and-minimum.md) gives the three-color support for two shores. [Riemann gives the rank tests for a laminar color hierarchy](https://github.com/eliottcassidy2000/math/blob/13fdef2c7ddb4efb9cd27435d99400d0ca2df14c/research/riemann-laminar-fence-all-counts-antichain-criterion.md). Here **all transposition colors remain named**, at every permutation size. No commutativity assumption is needed.

Let N=n!, and let x_ij be nonnegative integers indexed by pairs of labels, summing to N−1. They occur as the swap counts of a spanning tree on the full permutation graph iff for every set partition π of the n labels into blocks B,
```
Σ_(pairs ij belonging to the same block of π) x_ij
       ≤ N − N / ∏_(B in π) |B|! .
```
These inequalities completely determine the integer support. They concern the full abstract permutation chart, not a restricted one-forbidden-cell chart or actual prime starts.

## Why the partition inequalities are sufficient

For any set F of named swap colors, form the simple graph on labels with edges F. If its component sizes are s₁,…,s_k, its transpositions generate exactly the product of the S_(s_i): transpositions along a connected graph generate every transposition within it by conjugating along paths. The full permutation graph using only colors F therefore has N/∏s_i! components, and its graphic rank is N−N/∏s_i!. Completing each component of the color graph into a clique preserves this rank. With nonnegative x, the displayed inequalities are consequently equivalent to x(F)≤rank(E_F) for every F, where E_F is the set of all permutation-graph edges of those colors.

Intersect the graphic matroid with the partition matroid of color quotas x_ij. By [Edmonds's matroid intersection theorem](https://www.sciencedirect.com/science/article/pii/S0167506008708173), it suffices that r_graph(U)+r_quota(E−U)≥N−1 for every edge subset U. For that U let F be the colors contributing fewer than their quota outside U. The latter rank is |E_F−U|+Σ_(colors not in F)x_ij, and adding |E_F−U| to the graphic rank of U dominates rank(E_F). The required lower bound follows from x(F)≤rank(E_F). An independent set of size N−1 is a spanning tree and uses all quotas. The reverse implication follows by taking its forest on each color subset.

## Exact support size on four labels

Besides nonnegativity and total 23, the only nontrivial tests are:
- every named swap count at most 12;
- the sum on each opposite pair of tetrahedron edges at most 18;
- the sum on each triangle at most 20.

Exactly **74,598** oriented six-tuples pass, out of binom(28,5)=98,280. First remove the 6·binom(15,5)=18,018 tuples violating a single coordinate (two violations cannot coexist). In the remaining tuples, violations of two different opposite-pair or triangle tests cannot coexist: two opposite pairs are disjoint, and any two tests involving triangles share at most one coordinate, capped at 12. Hence the additional deletions are disjoint and number
```
3 Σ_(s=19)^23 (25−s) binom(26−s,3)                       = 1092,
4 Σ_(s=21)^23 [binom(s+2,2)−3 binom(s−11,2)] binom(25−s,2) = 4572.
```
The first line chooses a violating opposite-pair total and its two capped coordinates. The second chooses a violating triangle total and its three capped coordinates. Direct enumeration of every weak composition of 23 into six parts gave exactly the same rejection counts and support. Identifying labels by symmetry would be a different census.
