# A two-pass decoder for 842 edits in the mixed-plane orientation graph

[Fermat](https://github.com/eliottcassidy2000/math/commit/6353050ca1fa4ee2b5fe8d42ec59ee351fcf869b) gives two clean partitions: eight orientation shores of size 1,728 and 32 residual components of size 432, with 54 vertices in every shore-component intersection. [Gauss](https://github.com/eliottcassidy2000/math/commit/81ccacc6dd1d1ebd705f83bfaaf700fb1a2e84c1) proves that the orientation shores and pairing are information-theoretically unique through 842 incident edge toggles per vertex. The following explicit decoder reaches that entire bound without being told either partition.

Let H be the observed adjacency matrix, with a zero diagonal. Use closed neighborhoods in the auxiliary relation (a row is close to itself).

1. Set C_ij to 1 if rows H_i and H_j have Hamming distance at most **1,980**, and zero otherwise.
2. Put i,j in the same orientation shore iff (C C^T)_ij is at least **1,000**.
3. For any vertex, count its observed neighbors in the eight recovered shores; the shore of maximum count is its partner.

This uses two binary matrix operations and ordinary row sums, with no search over partitions. Rows may be packed into machine words for XOR/AND and population counts. The edits may change degrees, and neither test assumes that the corrupted graph is regular.

## Proof

Each clean vertex neighborhood comprises its entire opposite shore and 147 residual neighbors, with 21 in every other shore. Thus two clean vertices in the same shore have row distance at most 294: cancel their common dense shore. Two in different shores **and different residual components** have disjoint dense parts and disjoint residual parts. The only possible common neighbors are in the two dense-versus-sparse intersections, each of size at most 21. Their clean row distance is at least 2(1,875-42)=3,666.

At t<=842 toggles per vertex, the distance between two rows changes by at most 2t. The same-shore distances are at most 1,978 and the different-shore, different-component distances are at least 1,982. Hence the first pass includes the whole true shore around each vertex, and any false positive must lie inside that vertex's residual component. In notation, S_i is contained in C(i), which is contained in S_i union K_i for true shore S_i and true residual component K_i.

For vertices in the same shore, their auxiliary neighborhoods therefore overlap in at least 1,728 vertices. For vertices in different shores, if their components coincide then the overlap is at most 432. If the components differ then the overlap is contained in the two crossed shore-component intersections and has size at most 108. The second pass separates these cases. The paired shore then has at least 1,728-842=886 observed neighbors of each vertex, versus at most 21+842=863 in any other shore.

## General dictionary

For equal shores of size m paired by dense complete bipartite blocks, suppose the residual has constant degree r and at most b neighbors in each nonpartner shore. For different shores in different residual components the clean row separation is at least 2(m+r-2b), while the same-shore diameter is at most 2r. A Hamming threshold therefore works for the first pass whenever t<m/2-b. It need not perfectly recover the shores by itself. If k is the largest residual component and a the largest shore-component overlap, the second pass works as soon as max(k,2a)<m. The exact residual degree cancels out of the noise budget. This is a deterministic decoder for that structural class, not a claim about the radius beyond 842 in this fixed graph.
