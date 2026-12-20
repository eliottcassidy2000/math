# Every facet of the full named-swap repair polytope

The [partition-rank support theorem](lagrange-permutation-fence-all-named-swap-support.md) gives all inequalities, and [Riemann's ordered-Cayley result](https://github.com/eliottcassidy2000/abstract-structures/blob/8aca8a70affbc44fff1430e665f378c3ad02c4c6/abstract-concepts/permutation-fence-ledger-vertices-ordered-cayley.md) gives all vertices. Here we determine the facets and their vertex counts at every full permutation size n≥3.

Let e=binom(n,2), let B_n be the number of set partitions, and give each swap its own coordinate. The polytope has dimension e−1 and **B_n−2+e facets**. Every nontrivial partition rank inequality gives a distinct facet, as does every nonnegativity inequality. In particular at four names there are 96 vertices and 19 facets; at five names there are **3,000 vertices and 60 facets**.

## Exchange proof of the facet statement

In the full chart, any two distinct swap colors lie on a common four-cycle (disjoint swaps commute) or six-cycle (two swaps sharing a label generate S3). A forest consisting of the cycle minus one edge extends to a spanning tree, and swapping the omitted edge with an edge of the other color gives an elementary difference between the two named coordinates. These differences span the sum-zero space. If one swap color is forbidden, all the remaining swaps still generate S_n for n≥3, and the same cycle exchange works for each pair of remaining colors. Hence its zero face has dimension e−2.

For a proper partition π with some internal pair, equality in its rank constraint means that a repair tree restricts to a spanning tree in each internal component, followed by a tree in the contracted graph. Conversely these choices are independent. Any two internal colors again lie on a common four- or six-cycle in one component, whether or not they share a shore.

After contraction, all cross colors between the **same** two shores occur as parallel named lifts of each quotient edge of that shore type. Indeed, that edge moves two specified values between the shores, and the source permutation can place them at any two prescribed names. Thus those colors can be exchanged. Between two disjoint shore pairs, moving one specified value per shore gives a four-cycle in the quotient. Between two shore pairs sharing a shore, moving one specified value per shore gives a six-cycle. Each corresponding exchange can pick any specified eligible named lift. Hence the outer directions span the sum-zero space on cross colors, independently of the internal directions. Their dimensions add to (number of internal colors−1)+(number of cross colors−1)=e−2. This proves that every claimed face is a facet; the known complete inequality list leaves none others.

## Vertex-facet incidence counts

For a proper partition with b blocks of sizes s₁,…,s_b, the exact number of vertices on its facet is
```
(n−b)! (b−1)! n^(b−2) ∏_i s_i^(s_i−1).
```
To see this, expose a vertex on the given facet with a large common reward on internal colors and tiny distinct perturbations. Greedy rank gains then process all internal swaps first. The vertex itself recovers the ordering of all positive-gain swaps, since the gains strictly decrease; hence being tight is equivalent to an ordered label spanning tree with the internal merges first. Choose one labeled tree within each block and order their n−b edges arbitrarily. Choose a tree on the b contracted blocks with one named pair of labels per edge and order its b−1 edges. The number in the second choice before ordering is n^(b−2)∏s_i: the weight of a contracted tree is ∏s_i^deg(i), so the Prüfer word sums its remaining factors to (Σs_i)^(b−2). Combining with the product of internal Cayley counts gives the formula.

A coordinate-zero facet has (n−2)n^(n−3)(n−1)! vertices, since a uniformly labeled tree includes any named edge with probability 2/n. These counts are by labeled facet, not up to symmetry.

| n | Shape | Vertices on each facet |
|---:|---|---:|
| 4 | zero coordinate | 48 |
| 4 | 2+1+1 | 16 |
| 4 | 2+2 | 8 |
| 4 | 3+1 | 18 |
| 5 | zero coordinate | 1,800 |
| 5 | 2+1+1+1 | 300 |
| 5 | 2+2+1 | 80 |
| 5 | 3+1+1 | 180 |
| 5 | 3+2 | 108 |
| 5 | 4+1 | 384 |

Independent enumeration of all ordered labeled trees through n=6 checked every vertex-facet incidence above and the general formulas (at six names, 155,520 vertices and 216 facets). This is the geometry of possible edit ledgers, not the probability mass of their vertices or a statement about consecutive primes.
