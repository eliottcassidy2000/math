# Degree 16 is the second independent skew-conference permanent coefficient

Two skew conference matrices of order 24, from lines **4 and 6** (one-based) of [McKay’s order-23 doubly regular tournament catalogue](https://users.cecs.anu.edu.au/~bdm/data/drtourn23.txt), have the same signed octahedron sum **−106368**. Their coefficients of per(I+zK) agree through degree 15 by the [degree-12](SKEW-CONFERENCE-OCTAHEDRAL-COEFFICIENT.md) and [degree-14](SKEW-CONFERENCE-DEGREE-14-DEPENDENCE.md) theorems. At degree 16 they differ by **132120576**, second minus first. Thus degree 16 is exactly where a second independent invariant becomes necessary. This is about coefficient information, not a zero or nonzero assertion at the Hadamard point.

## Exact formula for boards with equal octahedron

For a simple graph G on labeled vertices use T_G(K) for its signed homomorphism sum, orienting every edge from the smaller to the larger label. Let Q be the complement of C₇ on labels 0,…,6 and define G₁,G₂,G₃ as the graphs on the first three rows of the table below. For two equal-order matrices whose octahedron sums agree,

    ΔC₁₆ = 1536 ΔT_Q + 20 ΔT_(G₁) − 192 ΔT_(G₂) + 384 ΔT_(G₃).

To prove this, reuse the [graph reductions and balanced-orientation weights](SKEW-CONFERENCE-DEGREE-14-DEPENDENCE.md). Stop at simple even graphs of minimum degree four. Below fourteen edges the only non-universal terminal term is the octahedron, which cancels in this comparison. Of the two fourteen-edge cores, the complement of C₃∪C₄ has an adjacency-preserving swap of the endpoints of one of its two isolated matching edges within the four-vertex part. Their common outside neighbors contribute a symmetric factor, while the mutual edge reverses sign. Its signed hom sum vanishes. The other core is Q. At sixteen edges, a simple seven-vertex core must have two universal vertices and complement a 5-cycle plus two isolated vertices. The universal vertices can again be swapped with a single sign change, so this sum vanishes. The eight-vertex cores are the complements of cubic graphs.

## The finite coefficients

For an eight-vertex core the Möbius blocks are all pairs. The coefficient is 256Z/|Aut| with Z the signed balanced-orientation count. Below are the **missing** edges, that is, the edges of the cubic complement.

| Missing edges | Automorphisms | Z | Coefficient |
|---|---:|---:|---:|
| 01 02 03 12 13 23 45 46 47 56 57 67 | 1152 | 90 | 20 |
| 01 02 03 12 13 24 35 46 47 56 57 67 | 16 | −12 | −192 |
| 01 02 03 12 14 25 34 36 47 56 57 67 | 4 | 6 | 384 |
| 01 02 03 12 14 25 36 37 46 47 56 57 | 12 | 0 | 0 |
| 01 02 03 14 15 24 26 35 36 47 57 67 | 48 | 0 | 0 |
| 01 02 03 14 15 24 26 35 37 47 56 67 | 16 | 0 | 0 |

There are exactly 19355 labeled cubic graphs on eight vertices by degree recursion: take the smallest unfinished label and choose all of its remaining neighbors to its right among vertices with positive remaining degree. The six orbit sizes 8!/|Aut| sum to 19355, and the six representatives are pairwise nonisomorphic by adjacency-preserving backtracking. For Z, enumerate the 2¹⁶ subsets of edges to reverse from the increasing orientation; sum their signs when every vertex is balanced.

The Q term comes only from a single inverse reduction. The lift classification from degree 14 applies to any four-regular core. Here cyclic distances 1,2,3 classify added parallel pairs, the three unordered splits of the neighbor set {2,3,4,5} at vertex 0 are distinct, and the subdivided edge has distance 2 or 3. Use the increasing orientation on Q and retain it when lifting. The same orientation enumeration and weight formula give:

| Lift of Q | Z | Automorphisms | Weight before reducing | Multiplier |
|---|---:|---:|---:|---:|
| Parallel pair, distance 1 | −2 | 2 | 2304 | 1 |
| Parallel pair, distance 2 | −2 | 2 | 768 | 1 |
| Parallel pair, distance 3 | 4 | 2 | −1536 | 1 |
| Split 23 / 45 | 6 | 2 | 384 | −1 |
| Split 24 / 35 | 6 | 2 | 384 | −1 |
| Split 25 / 34 | −12 | 2 | −768 | −1 |
| Double pendant | 0 | 2 | 0 | −(N−1) |
| Disconnected double edge | 0 | 28 | 0 | −N(N−1) |
| Twice-subdivide distance 2 | 0 | 2 | 0 | −(N−1) |
| Twice-subdivide distance 3 | 0 | 2 | 0 | −(N−1) |

Their sum after reduction is 1536. Any term that reaches twelve edges or fewer depends only on the order and O, so none alters the stated equal-O difference formula.

## Catalogue check and independent residues

Decode the upper-triangle bits in row order, complete by a last row +1 and last column −1, and verify K K^T=23I. Ordinary variable elimination in the homomorphism sums (sum out vertices in ascending order, multiplying all incident factors before summing) gives:

| One-based catalogue line | O | T_Q | T_(G₁) | T_(G₂) | T_(G₃) |
|---:|---:|---:|---:|---:|---:|
| 4 | −106368 | −1100400 | 839223096 | −22936272 | −7389552 |
| 6 | −106368 | −1215088 | 843941688 | −24115920 | −7422320 |

Inserting these into the graph formula gives 132120576. A separate polynomial subset DP at (C₁₂,C₁₄,C₁₆) mod 19 gives (9,0,10) and (9,0,1). A second subset DP mod 17 gives C₁₆=16 and 9. Both independently certify a degree-16 difference of 10 in their modulus, consistent with the graph calculation. Mod 7 alone would *not* detect this pair: polynomial Glynn enumeration gives (0,5,5) for both.

For direct replay at a small prime P, form f[∅](t)=1. For each nonempty mask M put i=|M|−1 and sum (t if i=j, otherwise K_(ij)) times f[M minus {j}](t) over j in M. Terms of degree above twelve can be dropped at each stage. In the last mask read degrees 12,10,8 in t for C₁₂,C₁₄,C₁₆. This recurrence has no divisions and does not use the graph-reduction proof. The [seminar’s exact residue-resolution observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796898487653619) suggested repeating the comparison at multiple small primes after the first modulus missed the difference.
