# Exact induced batches in the odd carousel

2026-12-23. Circular pass 2/223, source [000183](https://github.com/anthropics/crypto-notes/tree/main/notes/000183-clique-counting-beats-matrix-product). Read README and all of batches.tex and counting.tex. The source groups dropped matrix rows into induced matchings, with every cross term falling in retained rows, using equal-midpoint/equal-length grid pairs and a parallelogram distance identity. This standalone theorem replaces the high-dimensional grid carrier with the old recursive tournament carousel; no clique-algorithm claim or Lean build is made here.

Let C_(2m+1), m>=1, be the tournament on Z/(2m+1) with arcs a->b iff 1<=b-a mod (2m+1)<=m. Two copies of the vertex set give a bipartite matrix of arcs. A batch consists of pairs (a_i,b_i) that are arcs, with all sources distinct and targets distinct, and every off-diagonal pair (a_i,b_j) a non-arc. A zero on the diagonal is allowed as a non-arc. That convention is important: the copies are separate.

**Theorem 1.** Maximum batch size is exactly 3 at every m>=1. A target triple admits a batch iff it is a directed triangle of the carousel. The number of unordered size-three batches is
(2m+1)/3 * binom(m+4,5).

**Proof.** Arrange k>=3 target vertices circularly with positive gaps g_i totaling 2m+1. Each source's forward interval of m vertices contains exactly its assigned target. For target i this interval must fit strictly between the previous and next targets; hence g_(i-1)+g_i >= m+1. Summation gives k(m+1)<=2(2m+1), strictly below 4(m+1), so k<=3.

For k=3 the inequalities are equivalent to every g_i<=m. This is precisely the cyclic orientation of the three targets. For each b the available sources a giving its unique hit have lift interval [b-g_prev,b+g_next-m-1], of cardinality g_prev+g_next-m=m+1-g_opposite. Indeed g_prev,g_next<=m puts this entire interval inside [b-m,b-1]. The three available source sets are disjoint (a single forward interval cannot hit exactly two different assigned targets). Thus for any fixed target triangle its number of batches is the product of the three positive integers t_i=m+1-g_i. Their sum is m+2. Positive compositions into three parts automatically have t_i<=m, so every such composition gives a permitted gap triple, with 2m+1 choices of initial target and three choices of which target to name first. The weighted composition sum is
[x^(m+2)] (x/(1-x)^2)^3 = binom(m+4,5).
This is positive for every m, proving sharpness.

**Theorem 2.** An individual arc of length L in 1..m belongs to exactly
binom(L+1,2) binom(m+2-L,2)
maximum batches. Translate its source to 0 and its target to L. The two other targets must be outside [1,m]. The previous and next gaps range independently over g_prev=L,...,m and g_next=m+1-L,...,m. They sum to at least m+1, so the third gap is at most m. The fixed source already selects L; the two remaining sources have respectively m+1-g_prev and m+1-g_next choices by Theorem 1. Summing the product over the rectangular gap ranges gives the two triangular factors. This also verifies 3 times the batch count by summing over every arc (Vandermonde).

The edge-degree profile of the 3-uniform hypergraph of maximum batches is reflection-symmetric, smallest at the wedge endpoints and largest at its middle. The batch size stays 3 while the number of explanations grows as Θ(m^6). In particular a full carousel adjacency matrix cannot exhibit source 183's unbounded induced-matching batches if precisely its arcs are the dropped entries.

## Exact replay
For m=1,...,10 enumerate all arc pairs with distinct sources and targets and zero off-diagonal entries, then every possible third arc with the same conditions. 935,671 candidate third arcs tested; 30,745 valid triples; individual load verified for all 825 arcs. The theoretical maximum proof applies to arbitrary m.

## Connections in the archive
[June determinant lens / tiling switching and carousel takeover](https://github.com/eliottcassidy2000/math/commit/b2e2e2126eac0fc6efdca32bd661b71a5f4f662f) supplies the cyclic tournament carrier.
[October complement-line shattering / carousel Frobenius orbit fibers](https://github.com/eliottcassidy2000/math/commit/993de01394dea261c50d4bd9c992f8bfd1325ecc) suggests comparing fixed induced batch rank across multiplicative and additive symmetry.
[March signed overlap, hidden dimension and perfect-square determinant](https://github.com/eliottcassidy2000/math/commit/e8dd935ddbefa81a18370a50444389f5292aacae) motivates preserving an arc's length rather than collapsing all batch degrees to a total.
[Moore induced matching exterior](https://github.com/eliottcassidy2000/math/commit/bc2ee5a0cc49076201a0255e5ecb86ac0cb9bcef) contrasts local graph obstructions with the double-counted circular gap obstruction here. The triangular factors give an exact arithmetic decomposition of each edge's batch count.
