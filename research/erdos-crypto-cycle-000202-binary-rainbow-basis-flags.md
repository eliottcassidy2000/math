# A binary rainbow basis partition is exactly a flag partition

Cycle 46/223. [Source 202](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000202-random-codes-optimal-list-decoding) splits points into affine flag layers with independent transversals. The following converse is a pure binary matroid theorem; no list-decoding or coding construction is claimed.

## Theorem
Let E span F2^r and be partitioned into r nonempty color classes A_i. Every choice of one vector from each A_i is a basis if and only if there is an ordering of the colors and a complete flag 0=V_0⊂V_1⊂...⊂V_r=F2^r, dim V_i=i, such that after reordering A_i⊂V_i\V_(i−1). This remains true for parallel copies in a binary represented matroid. The analogous converse is false over F3 already in rank two.

Fix *any* rainbow basis. Express each vector of color i in that basis and make a directed color dependency graph, putting i→j for i≠j when any vector of color i has a nonzero j-coordinate. The exact criterion in that fixed frame is that the graph is acyclic and every color-i vector has ith coordinate 1.

## Proof
If the flag exists, each choice is triangular in an adapted basis. In the other direction select a reference basis e_i∈A_i. Replacing a single e_i by any x∈A_i proves that x's ith coordinate equals 1. If the dependency graph has a directed cycle, take one of shortest length ℓ. It has no extra directed chord between cycle vertices: any such chord together with a portion of the cycle would close a shorter cycle. For every i on the cycle choose a vector in A_i witnessing its outward arc; choose the reference e_i for other colors. Restricting to the cycle's rows and columns gives I+P, where P is the cyclic permutation matrix, since the diagonal entries are 1 and no chords are allowed. This matrix kills the all-ones vector in characteristic two. The whole rainbow selection is therefore singular (columns outside the cycle are reference unit columns), contradiction. Thus the dependency graph is acyclic. Reverse a topological order so every nonzero off-diagonal coordinate in a color-i vector lies in an earlier color. The spans of the first i reference vectors give the required complete flag.

Over F3 the two color classes {e1,e2} and {e1+e2,e1−e2} have every rainbow pair independent, yet neither class fits a one-dimensional space, so no such flag exists. A cycle determinant can now have two equal nonzero contributions rather than two canceling ones.

## Exact census
For E all nonzero vectors in F2^r, each color is an entire flag layer and the sizes 1,2,4,... uniquely order them. There are |GL_r(2)|/2^binom(r,2)=∏_(i=1)^r(2^i−1) complete flags, so labeled colorings number r!∏_(i=1)^r(2^i−1). At ranks 3 and 4 the counts are 126 and 7560.

For all points of F2^d use homogenized vectors (1,x) of rank d+1. Intersecting the flag with the affine chart gives a complete affine flag of dimensions 0 through d, and conversely such a flag gives the colored layers. There are 2^d ∏_(i=1)^d(2^i−1) affine flags. The first two layers are singleton and can be swapped without affecting the unordered partition; all later layers have distinct sizes 2,4,... so the multiplicity is exactly two for d≥1. The labeled coloring count is therefore
`(d+1)! 2^(d−1) ∏_(i=1)^d(2^i−1)`.
At affine d=2,3,4 it is 36,2016,302400. Directly enumerated every coloring and every rainbow transversal for the 3-color Fano seven-vector family (2187 colorings, 126 passing) and 4-color affine cube (65536 colorings, 2016 passing). This verifies the small cases independent of the flag formula.

## Historical dictionary
- [October arithmetic matroids/divisor towers](https://github.com/eliottcassidy2000/math/commit/48277e33d0fc1617594fe29830c59fc0ef39232a): the seven prime-successor Fano matroid now has an exact rainbow-basis flag census.
- [Rainbow spanning-tree reconfiguration and disconnected color classes](https://github.com/eliottcassidy2000/math/commit/8567150fd8992a756e58a0351edc40c2b2b5814e): here universal rainbow independence, rather than existence of a reconfiguration path, actually forces a flag.
- [August opposite-parity observer matroids](https://github.com/eliottcassidy2000/math/commit/21d0050a3f5fb6863dc6e4beaa272e0381d924f8): a basis from separately named observers is enhanced here to every transversal being independent.
Peer's exact odd/even tournament switching stabilizers distinguish an actual named orientation from raw parity statistics; this converse gives a literal obstruction graph recovering all compatible flag orderings from any marked basis. No claim about general matroids over odd fields, list size, or the source's coding theorem.
